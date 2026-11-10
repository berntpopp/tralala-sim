//! Genotype resolution: config + pack → concrete haplotype structures.
//!
//! Copy number comes from `pack.chrom_class` and `sample.sex` (autosome 2; X = count of `X`;
//! Y = count of `Y`; MT = 1). Unspecified fields are sampled with streams
//! `hap/{copy}/{component}/class|len/{seg}|chain/{seg}|choice/{seg}|var/{name}`.

use std::collections::{BTreeMap, BTreeSet};

use crate::Error;
use crate::config::{HaplotypeSpec, Sample};
use crate::grammar::{ChainSampler, sample_length};
use crate::pack::{ChromClass, Pack, Segment};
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

/// Number of copies of this locus in the sample.
pub fn copy_number(pack: &Pack, sample: &Sample) -> crate::Result<u32> {
    if sample.sex.is_empty() || !sample.sex.chars().all(|c| matches!(c, 'X' | 'Y' | '0')) {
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

/// Resolve every haplotype component of one locus. Validates the specs against the pack
/// (copies, fractions per copy sum to 1 ± 1e-9, lengths feasible, variants placeable and strict).
pub fn resolve(
    pack: &Pack,
    sample: &Sample,
    specs: &[HaplotypeSpec],
    master_seed: u64,
) -> crate::Result<Vec<Haplotype>> {
    let copies = copy_number(pack, sample)?;
    let mut by_copy: BTreeMap<u32, Vec<&HaplotypeSpec>> = BTreeMap::new();
    for s in specs {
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
            };
            out.push(resolve_one(pack, &spec, master_seed, copy, 1)?);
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
            w.extend(pack.allele_classes.iter().map(|c| c.weight));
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
    let segs = pack
        .segments
        .iter()
        .map(|s| ac.segments.iter().find(|r| r.id() == s.id()).unwrap_or(s))
        .collect();
    Ok((class, segs))
}

fn unit_seq<'a>(pack: &'a Pack, symbol: &str) -> crate::Result<&'a String> {
    pack.units.get(symbol).ok_or_else(|| Error::InvalidPack {
        id: pack.id.clone(),
        problems: vec![format!("unit {symbol:?} has no sequence")],
    })
}

#[expect(
    clippy::too_many_lines,
    reason = "one match over the three segment kinds"
)]
fn resolve_one(
    pack: &Pack,
    spec: &HaplotypeSpec,
    master: u64,
    copy: u32,
    component: usize,
) -> crate::Result<Haplotype> {
    let stream = |what: &str| Stream::new(master, &format!("hap/{copy}/{component}/{what}"));
    let (class, segs) = pick_class(pack, spec, || stream("class"))?;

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
                    // inside the length model (else no expansion could be requested); see ISSUE.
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

    place_variants(pack, spec, &mut segments, |name| {
        stream(&format!("var/{name}"))
    })?;
    Ok(Haplotype {
        name: format!("{}.c{copy}.{component}", pack.id),
        copy,
        fraction: spec.fraction,
        class,
        segments,
    })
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
mod tests {
    use super::*;
    use crate::config::VariantPlacement;

    fn load(text: &str) -> Pack {
        serde_json::from_str(text).expect("pack parses")
    }
    fn muc1() -> Pack {
        load(include_str!("../../../packs/ADTKD_MUC1/pack.json"))
    }
    fn htt() -> Pack {
        load(include_str!("../../../packs/HD_HTT/pack.json"))
    }
    fn xx() -> Sample {
        Sample {
            build: "hg38".into(),
            sex: "XX".into(),
            name: None,
        }
    }
    fn spec(copy: u32) -> HaplotypeSpec {
        HaplotypeSpec {
            copy,
            class: None,
            lengths: BTreeMap::new(),
            chain: BTreeMap::new(),
            variants: Vec::new(),
            fraction: 1.0,
        }
    }
    fn place(name: &str, unit: Option<u32>) -> VariantPlacement {
        VariantPlacement {
            name: name.into(),
            unit,
        }
    }

    #[test]
    fn copies_by_chrom_class() {
        let mut p = htt();
        let sex = |s: &str| Sample {
            build: "hg38".into(),
            sex: s.into(),
            name: None,
        };
        assert_eq!(copy_number(&p, &sex("XY")).ok(), Some(2));
        p.chrom_class = ChromClass::X;
        assert_eq!(copy_number(&p, &sex("XY")).ok(), Some(1));
        assert_eq!(copy_number(&p, &sex("XXY")).ok(), Some(2));
        p.chrom_class = ChromClass::Y;
        assert_eq!(copy_number(&p, &sex("XX")).ok(), Some(0));
        p.chrom_class = ChromClass::Mt;
        assert_eq!(copy_number(&p, &sex("XY")).ok(), Some(1));
        assert!(copy_number(&p, &sex("male")).is_err());
    }

    #[test]
    fn muc1_explicit_and_sampled() {
        let pack = muc1();
        let mut s = spec(1);
        s.lengths.insert("vntr".into(), 60);
        s.variants = vec![place("dupC", None)];
        let haps = resolve(&pack, &xx(), std::slice::from_ref(&s), 42).expect("resolve");
        assert_eq!(haps.len(), 2, "copy 2 is sampled");
        assert_eq!(haps[0].name, "ADTKD_MUC1.c1.1");
        assert_eq!(haps[1].name, "ADTKD_MUC1.c2.1");
        let units = &haps[0].segments[0].units;
        assert_eq!(units.len(), 60);
        let hit: Vec<_> = units.iter().filter(|u| u.variant.is_some()).collect();
        assert_eq!(hit.len(), 1);
        assert_eq!(hit[0].symbol, "X");
        let x = &pack.units["X"];
        assert_eq!(hit[0].sequence, format!("{}C{}", &x[..59], &x[59..])); // insert before base 60
        let l2 = haps[1].segments[0].units.len();
        assert!((20..=130).contains(&l2));
        // Deterministic for a seed.
        assert_eq!(resolve(&pack, &xx(), &[s], 42).expect("again"), haps);

        let twins = wildtype_twin(&pack, &haps);
        let wt = &twins[0].segments[0].units;
        assert!(
            wt.iter()
                .all(|u| u.variant.is_none() && u.sequence == pack.units[&u.symbol])
        );
        assert_eq!(wt.len(), 60);
        assert_eq!(twins[1], haps[1]);
    }

    #[test]
    fn variant_strictness() {
        let pack = muc1();
        let chain: Vec<String> = [
            "1", "2", "3", "4", "5", "C", "X", "X", "V", "6", "7", "8", "9",
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
        let with = |vars: Vec<VariantPlacement>| {
            let mut s = spec(1);
            s.chain.insert("vntr".into(), chain.clone());
            s.variants = vars;
            resolve(&pack, &xx(), &[s, spec(2)], 1)
        };
        let ok = with(vec![place("dupC", Some(7)), place("dupC", None)]).expect("two X units");
        let marked: Vec<usize> = ok[0].segments[0]
            .units
            .iter()
            .enumerate()
            .filter(|(_, u)| u.variant.is_some())
            .map(|(i, _)| i + 1)
            .collect();
        assert_eq!(marked, vec![7, 8]);
        assert!(
            matches!(
                with(vec![place("dupC", Some(1))]),
                Err(Error::Variant { .. })
            ),
            "not X"
        );
        assert!(
            matches!(
                with(vec![place("dupC", Some(14))]),
                Err(Error::Variant { .. })
            ),
            "range"
        );
        let dup = with(vec![place("dupC", Some(7)), place("dupA", Some(7))]);
        assert!(
            matches!(dup, Err(Error::Variant { .. })),
            "duplicate target"
        );
        let three = with(vec![
            place("dupC", None),
            place("dupC", None),
            place("dupC", None),
        ]);
        assert!(three.is_err(), "only two X units");
        assert!(with(vec![place("nope", None)]).is_err());
        assert!(with(vec![place("ins16bp", None)]).is_ok(), "C at unit 6");
    }

    #[test]
    fn config_errors() {
        let pack = muc1();
        let mut half = spec(1);
        half.fraction = 0.5;
        assert!(
            resolve(&pack, &xx(), std::slice::from_ref(&half), 1).is_err(),
            "sum 0.5"
        );
        let mut other = spec(1);
        other.fraction = 0.5;
        assert_eq!(
            resolve(&pack, &xx(), &[half, other], 1)
                .expect("mosaic")
                .len(),
            3
        );
        assert!(
            resolve(&pack, &xx(), &[spec(3)], 1).is_err(),
            "copy 3 on an autosome"
        );
        let mut bad_chain = spec(1);
        bad_chain
            .chain
            .insert("vntr".into(), vec!["1".into(), "9".into()]);
        assert!(
            resolve(&pack, &xx(), &[bad_chain], 1).is_err(),
            "1 -> 9 not allowed"
        );
        let mut short = spec(1);
        short.lengths.insert("vntr".into(), 5);
        assert!(matches!(
            resolve(&pack, &xx(), &[short], 1),
            Err(Error::NoChainOfLength { .. })
        ));
        let mut unknown = spec(1);
        unknown.lengths.insert("nope".into(), 5);
        assert!(resolve(&pack, &xx(), &[unknown], 1).is_err());
    }

    #[test]
    fn htt_classes_and_fixed() {
        let pack = htt();
        let mut s = spec(1);
        s.lengths.insert("cag".into(), 45); // expansion beyond the normal-band length model
        s.class = Some("loss_of_interruption".into());
        let haps = resolve(&pack, &xx(), &[s], 9).expect("resolve");
        let h = &haps[0];
        assert_eq!(h.class, "loss_of_interruption");
        assert_eq!(h.segments[0].units.len(), 45);
        assert!(h.segments[0].units.iter().all(|u| u.sequence == "CAG"));
        assert_eq!(h.segments[1].units[0].sequence, "CAGCAGCCGCCA");
        assert!(!h.segments[1].repeat);
        assert_eq!(h.segments[2].units.len(), 7);
        // A weight-0 class is never sampled.
        assert_eq!(haps[1].class, "default");
        assert_eq!(haps[1].segments[1].units[0].sequence, "CAACAGCCGCCA");
        let mut bad = spec(1);
        bad.class = Some("nope".into());
        assert!(resolve(&pack, &xx(), &[bad], 9).is_err());
    }

    #[test]
    fn fixed_unit_bp_splits_into_counted_units() {
        let mut pack = htt();
        if let Segment::Fixed { unit_bp, .. } = &mut pack.segments[1] {
            *unit_bp = Some(3);
        }
        let haps = resolve(&pack, &xx(), &[spec(1)], 9).expect("resolve");
        let syms: Vec<&str> = haps[0].segments[1]
            .units
            .iter()
            .map(|u| u.symbol.as_str())
            .collect();
        assert_eq!(
            syms,
            ["CAA", "CAG", "CCG", "CCA"],
            "one unit per 3 bp, symbol = sequence"
        );
        assert!(!haps[0].segments[1].repeat);
        let mut whole = htt();
        if let Segment::Fixed { unit_bp, .. } = &mut whole.segments[1] {
            *unit_bp = None;
        }
        let one = resolve(&whole, &xx(), &[spec(1)], 9).expect("resolve");
        assert_eq!(one[0].segments[1].units.len(), 1, "default: one unit");
        assert_eq!(one[0].segments[1].units[0].symbol, "interruption");
    }

    #[test]
    fn empty_fixed_placeholder_is_no_unit() {
        let mut pack = htt();
        if let Segment::Fixed { sequence, .. } = &mut pack.segments[1] {
            sequence.clear();
        }
        let haps = resolve(&pack, &xx(), &[spec(1)], 9).expect("resolve");
        assert!(
            haps[0].segments[1].units.is_empty(),
            "no copy, no map record"
        );
        assert_eq!(
            haps[0].segments.len(),
            3,
            "the segment itself stays, in order"
        );
    }
}
