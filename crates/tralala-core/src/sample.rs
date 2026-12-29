//! Genotype resolution: config + pack → concrete haplotype structures.
//!
//! Copy number comes from `pack.chrom_class` and `sample.sex` (autosome 2; X = count of `X`;
//! Y = count of `Y`; MT = 1). Unspecified fields are sampled with streams
//! `hap/{copy}/{component}/class|len/{seg}|chain/{seg}|choice/{seg}|var/{name}`.

use std::collections::{BTreeMap, BTreeSet};

use crate::Error;
use crate::config::{FlankDeletion, HaplotypeSpec, LocusSpec, Sample, Somatic};
use crate::grammar::{ChainSampler, sample_length};
use crate::pack::{ChromClass, LengthModel, Pack, Segment};
use crate::rng::Stream;

/// One unit of a sampled repeat segment (or the single "unit" of a fixed/choice segment).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnitInstance {
    /// Unit symbol; for fixed/choice segments the segment id.
    pub symbol: String,
    /// Sequence in pack `unit_orientation`, after variant edits.
    pub sequence: String,
    /// Variant name if this unit was edited.
    pub variant: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SegmentInstance {
    pub id: String,
    /// `true` for repeat segments (units are counted).
    pub repeat: bool,
    pub units: Vec<UnitInstance>,
}

/// One haplotype component, ready for assembly.
#[derive(Debug, Clone, PartialEq)]
pub struct Haplotype {
    /// Stable name `{pack id}.c{copy}.{component}` (component 1-based).
    pub name: String,
    pub copy: u32,
    pub fraction: f64,
    /// Allele class id, `default` for base segments.
    pub class: String,
    /// Segments in pack (unit) orientation.
    pub segments: Vec<SegmentInstance>,
    /// Fraction of `CpG` sites methylated: the config value, else the allele class default.
    ///
    /// ponytail: carried in truth.json and truth.vcf only; reads get no MM/ML tags (they need
    /// BAM output from the simulators). upgrade: MM/ML on aligned reads once BAM carries them.
    pub methylation: Option<f64>,
    /// The somatic distribution this component was drawn from, if any.
    pub somatic: Option<Somatic>,
    pub flank_deletion: Option<FlankDeletion>,
}

fn config_err(msg: String) -> Error {
    Error::InvalidConfig(vec![msg])
}

fn variant_err(name: &str, reason: String) -> Error {
    Error::Variant {
        variant: name.to_owned(),
        reason,
    }
}

/// A sex-chromosome complement spelled with `X`, `Y` and `0` only (`XX`, `XY`, `X0`, `XXY`, ...).
pub(crate) fn sex_ok(sex: &str) -> bool {
    !sex.is_empty() && sex.chars().all(|c| matches!(c, 'X' | 'Y' | '0'))
}

/// Number of copies of this locus in the sample.
pub fn copy_number(pack: &Pack, sample: &Sample) -> crate::Result<u32> {
    if !sex_ok(&sample.sex) {
        return Err(config_err(format!(
            "sample.sex {:?}: use X, Y and 0 only",
            sample.sex
        )));
    }
    let count =
        |ch| u32::try_from(sample.sex.chars().filter(|&c| c == ch).count()).unwrap_or(u32::MAX);
    Ok(match pack.chrom_class {
        ChromClass::Autosome => 2,
        ChromClass::X => count('X'),
        ChromClass::Y => count('Y'),
        ChromClass::Mt => 1,
    })
}

/// Copies after the locus `copies` override (a deletion carrier): 1..=`default`, and no haplotype
/// spec may name a removed copy. Haplotypes of removed copies are dropped by the caller.
pub fn locus_copies(pack: &Pack, default: u32, spec: &LocusSpec) -> crate::Result<u32> {
    let Some(n) = spec.copies else {
        return Ok(default);
    };
    if n == 0 || n > default {
        return Err(config_err(format!(
            "{}: copies {n} outside 1..={default}",
            pack.id
        )));
    }
    if let Some(h) = spec.haplotype.iter().find(|h| h.copy > n) {
        return Err(config_err(format!(
            "{}: haplotype copy {} but copies = {n}",
            pack.id, h.copy
        )));
    }
    Ok(n)
}

/// Coverage factor of the paralog background: `paralog_copies / default` (1 when unset).
pub fn paralog_scale(pack: &Pack, default: u32, spec: &LocusSpec) -> crate::Result<f64> {
    match spec.paralog_copies {
        None => Ok(1.0),
        Some(n) if n <= default && default > 0 => Ok(f64::from(n) / f64::from(default)),
        Some(n) => Err(config_err(format!(
            "{}: paralog_copies {n} outside 0..={default}",
            pack.id
        ))),
    }
}

/// Resolve every haplotype component of one locus. Validates the specs against the pack
/// (copies, fractions per copy sum to 1 ± 1e-9, lengths feasible, variants placeable and strict).
pub fn resolve(
    pack: &Pack,
    sample: &Sample,
    specs: &[HaplotypeSpec],
    master_seed: u64,
) -> crate::Result<Vec<Haplotype>> {
    let copies = copy_number(pack, sample)?;
    let specs = expand_somatic(pack, specs, master_seed)?;
    let mut by_copy: BTreeMap<u32, Vec<&HaplotypeSpec>> = BTreeMap::new();
    for s in &specs {
        if s.copy == 0 || s.copy > copies {
            return Err(config_err(format!(
                "{}: haplotype copy {} outside 1..={copies} (chrom_class {:?}, sex {})",
                pack.id, s.copy, pack.chrom_class, sample.sex
            )));
        }
        if !(s.fraction > 0.0 && s.fraction <= 1.0) {
            return Err(config_err(format!(
                "{}: copy {} fraction {} not in (0, 1]",
                pack.id, s.copy, s.fraction
            )));
        }
        if let Some(m) = s.methylation.filter(|m| !(0.0..=1.0).contains(m)) {
            return Err(config_err(format!(
                "{}: copy {} methylation {m} not in [0, 1]",
                pack.id, s.copy
            )));
        }
        by_copy.entry(s.copy).or_default().push(s);
    }
    for (copy, comps) in &by_copy {
        let sum: f64 = comps.iter().map(|s| s.fraction).sum();
        if (sum - 1.0).abs() > 1e-9 {
            return Err(config_err(format!(
                "{}: fractions of copy {copy} sum to {sum}, not 1",
                pack.id
            )));
        }
    }

    let mut out = Vec::new();
    for copy in 1..=copies {
        if let Some(comps) = by_copy.get(&copy) {
            for (k, spec) in comps.iter().enumerate() {
                out.push(resolve_one(pack, spec, master_seed, copy, k + 1)?);
            }
        } else {
            // A copy the config leaves out gets one fully sampled component.
            let spec = HaplotypeSpec {
                copy,
                class: None,
                lengths: BTreeMap::new(),
                chain: BTreeMap::new(),
                variants: Vec::new(),
                fraction: 1.0,
                methylation: None,
                somatic: None,
                flank_deletion: None,
            };
            out.push(resolve_one(pack, &spec, master_seed, copy, 1)?);
        }
    }
    Ok(out)
}

/// Upper bound on `somatic.components`.
const MAX_SOMATIC: u32 = 1000;

/// Expand each `somatic` spec into `components` equal-fraction components of its copy, with
/// lengths drawn from the stream `somatic/{copy}/{spec index}`; other specs pass through.
fn expand_somatic(
    pack: &Pack,
    specs: &[HaplotypeSpec],
    master: u64,
) -> crate::Result<Vec<HaplotypeSpec>> {
    let mut out = Vec::with_capacity(specs.len());
    for (i, spec) in specs.iter().enumerate() {
        let Some(so) = &spec.somatic else {
            out.push(spec.clone());
            continue;
        };
        let bad = |m: String| config_err(format!("{}: copy {} somatic: {m}", pack.id, spec.copy));
        // Each component is a full simulated haplotype, so the count is capped.
        let ok = (1..=MAX_SOMATIC).contains(&so.components)
            && so.sd.is_finite()
            && so.sd >= 0.0
            && so.shift.is_finite();
        if !ok {
            return Err(bad(format!(
                "need 1..={MAX_SOMATIC} components, finite sd >= 0 and finite shift, got {so:?}"
            )));
        }
        if spec.chain.contains_key(&so.segment) {
            return Err(bad(format!("chain.{} fixes the length", so.segment)));
        }
        let base = *spec.lengths.get(&so.segment).ok_or_else(|| {
            bad(format!(
                "lengths.{} (the base length) is required",
                so.segment
            ))
        })?;
        // ponytail: one segment, a rounded normal, every component a full simulated haplotype;
        // upgrade: a length pmf per spec (skewed instability shapes), shared simulation of components.
        let mut rng = Stream::new(master, &format!("somatic/{}/{i}", spec.copy));
        for _ in 0..so.components {
            let draw = rng
                .normal(f64::from(base) + so.shift, so.sd)
                .round()
                .max(1.0);
            let mut c = spec.clone();
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "draw >= 1; `as` saturates at u32::MAX"
            )]
            c.lengths.insert(so.segment.clone(), draw as u32);
            c.fraction = spec.fraction / f64::from(so.components);
            out.push(c);
        }
    }
    Ok(out)
}

fn pick_class<'a>(
    pack: &'a Pack,
    spec: &HaplotypeSpec,
    rng: impl FnOnce() -> Stream,
) -> crate::Result<(String, Vec<&'a Segment>)> {
    let class = match &spec.class {
        Some(c) => c.clone(),
        None if pack.allele_classes.is_empty() => "default".to_owned(),
        None => {
            let rest = 1.0 - pack.allele_classes.iter().map(|c| c.weight).sum::<f64>();
            let mut w = vec![rest.max(0.0)];
            // A class that fixes a segment the spec sets explicitly (a population structure class)
            // would silently ignore that length or chain: draw only among classes that leave it free.
            w.extend(pack.allele_classes.iter().map(|c| {
                let fixes = |id: &String| {
                    c.segments.iter().any(|r| {
                        r.id() == id
                            && !matches!(r, Segment::Repeat { length, .. }
                                if !matches!(length, LengthModel::Fixed { .. }))
                    })
                };
                if spec.lengths.keys().chain(spec.chain.keys()).any(fixes) {
                    0.0
                } else {
                    c.weight
                }
            }));
            match rng().categorical(&w) {
                Some(0) => "default".to_owned(),
                Some(i) => pack.allele_classes[i - 1].id.clone(),
                None => {
                    return Err(config_err(format!(
                        "{}: allele class weights sum to 0",
                        pack.id
                    )));
                }
            }
        }
    };
    if class == "default" {
        return Ok((class, pack.segments.iter().collect()));
    }
    let ac = pack
        .allele_classes
        .iter()
        .find(|c| c.id == class)
        .ok_or_else(|| config_err(format!("{}: unknown allele class {class:?}", pack.id)))?;
    let mut segs: Vec<&'a Segment> = pack
        .segments
        .iter()
        .map(|s| ac.segments.iter().find(|r| r.id() == s.id()).unwrap_or(s))
        .collect();
    segs.extend(
        ac.segments
            .iter()
            .filter(|r| !pack.segments.iter().any(|s| s.id() == r.id())),
    );
    Ok((class, segs))
}

fn unit_seq<'a>(pack: &'a Pack, symbol: &str) -> crate::Result<&'a String> {
    pack.units.get(symbol).ok_or_else(|| Error::InvalidPack {
        id: pack.id.clone(),
        problems: vec![format!("unit {symbol:?} has no sequence")],
    })
}

#[expect(clippy::too_many_lines, reason = "one match over the segment kinds")]
fn resolve_one(
    pack: &Pack,
    spec: &HaplotypeSpec,
    master: u64,
    copy: u32,
    component: usize,
) -> crate::Result<Haplotype> {
    let stream = |what: &str| Stream::new(master, &format!("hap/{copy}/{component}/{what}"));
    let (class, segs) = pick_class(pack, spec, || stream("class"))?;
    let ac = pack.allele_classes.iter().find(|c| c.id == class);
    let methylation = spec.methylation.or_else(|| ac.and_then(|c| c.methylation));

    let repeat_ids: BTreeSet<&str> = segs
        .iter()
        .filter(|s| matches!(s, Segment::Repeat { .. }))
        .map(|s| s.id())
        .collect();
    for key in spec.lengths.keys().chain(spec.chain.keys()) {
        if !repeat_ids.contains(key.as_str()) {
            return Err(config_err(format!(
                "{}: {key:?} is not a repeat segment of class {class}",
                pack.id
            )));
        }
    }

    let mut segments = Vec::with_capacity(segs.len());
    for seg in segs {
        let id = seg.id().to_owned();
        // An empty fixed/choice sequence (a class placeholder) is no unit at all, so it never
        // counts as a copy nor appears in the coordinate map.
        let one = |sequence: &str| {
            (!sequence.is_empty())
                .then(|| UnitInstance {
                    symbol: id.clone(),
                    sequence: sequence.to_owned(),
                    variant: None,
                })
                .into_iter()
                .collect::<Vec<_>>()
        };
        let inst = match seg {
            Segment::Fixed {
                sequence,
                unit_bp: Some(k),
                ..
            } if *k > 0 => SegmentInstance {
                id: id.clone(),
                repeat: false,
                // validate() checks that k divides the length; DNA is ASCII, so the chunks are whole
                units: sequence
                    .as_bytes()
                    .chunks(*k as usize)
                    .map(|c| {
                        let unit = String::from_utf8_lossy(c).into_owned();
                        UnitInstance {
                            symbol: unit.clone(),
                            sequence: unit,
                            variant: None,
                        }
                    })
                    .collect(),
            },
            Segment::Fixed { sequence, .. } => SegmentInstance {
                id: id.clone(),
                repeat: false,
                units: one(sequence),
            },
            // Copied from the reference at assembly time; no units.
            Segment::Reference { .. } => SegmentInstance {
                id: id.clone(),
                repeat: false,
                units: Vec::new(),
            },
            Segment::Choice { options, .. } => {
                let w: Vec<f64> = options.iter().map(|o| o.weight).collect();
                let i = stream(&format!("choice/{id}"))
                    .categorical(&w)
                    .ok_or_else(|| {
                        config_err(format!("{}: choice {id} weights sum to 0", pack.id))
                    })?;
                SegmentInstance {
                    id: id.clone(),
                    repeat: false,
                    units: one(&options[i].sequence),
                }
            }
            Segment::Array { units, .. } => SegmentInstance {
                id: id.clone(),
                repeat: true,
                units: units
                    .iter()
                    .map(|s| {
                        Ok(UnitInstance {
                            sequence: unit_seq(pack, s)?.clone(),
                            symbol: s.clone(),
                            variant: None,
                        })
                    })
                    .collect::<crate::Result<_>>()?,
            },
            Segment::Repeat { chain, length, .. } => {
                let symbols = if let Some(explicit) = spec.chain.get(&id) {
                    check_chain(pack, &id, chain, explicit, spec.lengths.get(&id))?;
                    explicit.clone()
                } else {
                    let len = match spec.lengths.get(&id) {
                        Some(&l) => l,
                        None => sample_length(length, &mut stream(&format!("len/{id}")))?,
                    };
                    // ponytail: explicit lengths only need to be reachable by the chain, not
                    // inside the length model (else no expansion could be requested); upgrade: none (intentional).
                    ChainSampler::new(&id, chain, len)?
                        .sample(len, &mut stream(&format!("chain/{id}")))?
                };
                let units = symbols
                    .into_iter()
                    .map(|s| {
                        Ok(UnitInstance {
                            sequence: unit_seq(pack, &s)?.clone(),
                            symbol: s,
                            variant: None,
                        })
                    })
                    .collect::<crate::Result<_>>()?;
                SegmentInstance {
                    id: id.clone(),
                    repeat: true,
                    units,
                }
            }
        };
        segments.push(inst);
    }

    // Structure, not a variant: before placement, so unit indices, SNP targets and the
    // wildtype twin all see the duplicated array.
    if let Some(d) = ac.and_then(|c| c.duplicate.as_ref()) {
        duplicate(pack, d, &mut segments)?;
    }
    place_variants(pack, spec, &mut segments, |name| {
        stream(&format!("var/{name}"))
    })?;
    Ok(Haplotype {
        name: format!("{}.c{copy}.{component}", pack.id),
        copy,
        fraction: spec.fraction,
        class,
        segments,
        methylation,
        somatic: spec.somatic.clone(),
        flank_deletion: spec.flank_deletion,
    })
}

/// Insert `d.copies` copies of units `d.start..=d.end` right after unit `d.end`.
fn duplicate(
    pack: &Pack,
    d: &crate::pack::Duplicate,
    segments: &mut [SegmentInstance],
) -> crate::Result<()> {
    let seg = segments.iter_mut().find(|s| s.id == d.segment);
    let block = seg.and_then(|s| {
        let b = s
            .units
            .get(d.start.checked_sub(1)? as usize..d.end as usize)?;
        Some((b.to_vec(), s))
    });
    // validate() checks the block; a pack built in code may skip it.
    let Some((block, seg)) = block.filter(|_| d.copies > 0) else {
        return Err(Error::InvalidPack {
            id: pack.id.clone(),
            problems: vec![format!(
                "duplicate: no units {}..={} x{} in segment {}",
                d.start, d.end, d.copies, d.segment
            )],
        });
    };
    let at = d.end as usize;
    let extra = block.iter().cycle().take(block.len() * d.copies as usize);
    seg.units.splice(at..at, extra.cloned());
    Ok(())
}

fn check_chain(
    pack: &Pack,
    seg: &str,
    chain: &crate::pack::Chain,
    explicit: &[String],
    length: Option<&u32>,
) -> crate::Result<()> {
    let bad = |m: String| config_err(format!("{}: chain.{seg}: {m}", pack.id));
    if explicit.is_empty() {
        return Err(bad("empty chain".into()));
    }
    if let Some(&l) = length
        && l as usize != explicit.len()
    {
        return Err(bad(format!(
            "{} units but lengths.{seg} = {l}",
            explicit.len()
        )));
    }
    if let Some(u) = explicit.iter().find(|u| !pack.units.contains_key(*u)) {
        return Err(bad(format!("unknown unit {u:?}")));
    }
    for p in explicit.windows(2) {
        let w = chain
            .transitions
            .get(&p[0])
            .and_then(|r| r.get(&p[1]))
            .copied()
            .unwrap_or(0.0);
        if w <= 0.0 {
            return Err(bad(format!("transition {} -> {} not allowed", p[0], p[1])));
        }
    }
    Ok(())
}

#[expect(
    clippy::too_many_lines,
    reason = "explicit and sampled placement share the checks"
)]
fn place_variants(
    pack: &Pack,
    spec: &HaplotypeSpec,
    segments: &mut [SegmentInstance],
    mut stream: impl FnMut(&str) -> Stream,
) -> crate::Result<()> {
    let mut taken: BTreeSet<(String, usize)> = BTreeSet::new();
    for placement in &spec.variants {
        let name = placement.name.as_str();
        let v = pack
            .variants
            .get(name)
            .ok_or_else(|| variant_err(name, format!("not in pack {}", pack.id)))?;
        let seg = segments
            .iter_mut()
            .find(|s| s.repeat && s.id == v.segment)
            .ok_or_else(|| {
                variant_err(
                    name,
                    format!("repeat segment {:?} not in this haplotype", v.segment),
                )
            })?;
        // Strict always: a unit outside allowed_units is an error, never a silent swap.
        let allowed = |i: usize, u: &UnitInstance| {
            v.allowed_units.contains(&u.symbol)
                && (v.allowed_indices.is_empty()
                    || u32::try_from(i).is_ok_and(|i| v.allowed_indices.contains(&i)))
        };
        let index = if let Some(i) = placement.unit {
            let i = i as usize;
            let u = i
                .checked_sub(1)
                .and_then(|z| seg.units.get(z))
                .ok_or_else(|| {
                    variant_err(
                        name,
                        format!("unit {i} outside 1..={} of {}", seg.units.len(), seg.id),
                    )
                })?;
            if !allowed(i, u) {
                return Err(variant_err(
                    name,
                    format!("unit {i} ({}) is not an allowed target", u.symbol),
                ));
            }
            i
        } else {
            let free: Vec<usize> = (1..=seg.units.len())
                .filter(|&i| allowed(i, &seg.units[i - 1]) && !taken.contains(&(seg.id.clone(), i)))
                .collect();
            if free.is_empty() {
                return Err(variant_err(
                    name,
                    format!("no allowed position in {}", seg.id),
                ));
            }
            let draw = stream(name).below(free.len() as u64);
            free[usize::try_from(draw).unwrap_or(0)]
        };
        if !taken.insert((seg.id.clone(), index)) {
            return Err(variant_err(
                name,
                format!("duplicate target {} unit {index}", seg.id),
            ));
        }
        let unit = &mut seg.units[index - 1];
        unit.sequence =
            crate::allele::apply_edits(&unit.sequence, &v.edits).map_err(|e| match e {
                Error::Variant { reason, .. } => variant_err(name, reason),
                other => other,
            })?;
        unit.variant = Some(name.to_owned());
    }
    Ok(())
}

/// Same haplotypes with every variant removed (the "wildtype twin").
#[must_use]
pub fn wildtype_twin(pack: &Pack, haplotypes: &[Haplotype]) -> Vec<Haplotype> {
    let mut twins = haplotypes.to_vec();
    for unit in twins
        .iter_mut()
        .flat_map(|h| &mut h.segments)
        .flat_map(|s| &mut s.units)
    {
        if unit.variant.take().is_some()
            && let Some(seq) = pack.units.get(&unit.symbol)
        {
            unit.sequence.clone_from(seq);
        }
    }
    twins
}

#[cfg(test)]
mod tests;
