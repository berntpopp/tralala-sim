//! Deterministic Mendelian meiosis: segregation, in-place repeat instability, interruption
//! preservation/loss, post-meiotic methylation reprogramming, and IBD flank SNP transmission.

use std::collections::BTreeMap;

use crate::Error;
use crate::pack::{Band, ChromClass, Pack};
use crate::pedigree::{ParentSide, TransmissionSpec};
use crate::rng::Stream;
use crate::sample::{Haplotype, SegmentInstance, UnitInstance};
use crate::snp::{Snp, Target};

/// Default post-meiotic `CpG` methylation applied when an allele expands into the pathogenic band.
pub const FULL_MUTATION_METH_DEFAULT: f64 = 0.90;

/// One chromosome slot of a parent at a locus (`components` is empty for a deleted/null slot).
#[derive(Debug, Clone, PartialEq)]
pub struct ParentalAllele {
    /// 1-based copy index in the parent, or `None` when this slot is a deleted/null copy.
    pub source_copy: Option<u32>,
    pub components: Vec<Haplotype>,
    /// Flank SNPs (`Target::Flank`) carried IBD on this chromosome copy.
    pub flank_snps: Vec<Snp>,
}

/// One transmitted allele (or null slot) recorded for `pedigree_truth.tsv`.
#[derive(Debug, Clone, PartialEq)]
pub struct MeiosisEvent {
    pub member_id: String,
    pub sex: String,
    pub locus_id: String,
    pub child_copy: u32,
    pub parent_id: String,
    pub parent_side: Option<ParentSide>,
    pub parent_copy: Option<u32>,
    pub parent_units: u32,
    pub child_units: u32,
    pub delta: i32,
    pub dropped_interruptions: u32,
    pub methylation: Option<f64>,
    pub null_allele: bool,
}

/// Result of inheriting one locus from mother and father.
#[derive(Debug, Clone, PartialEq)]
pub struct InheritedLocus {
    pub haplotypes: Vec<Haplotype>,
    /// Per-haplotype IBD flank SNPs (parallel to `haplotypes`).
    pub flank_snps: Vec<Vec<Snp>>,
    /// Number of non-null copies inherited by the child.
    pub copies: u32,
    /// Full chromosome slots of the child (including null slots, for further generations).
    pub slots: Vec<ParentalAllele>,
    pub events: Vec<MeiosisEvent>,
}

/// Parent identity and chromosome slots at one locus.
#[derive(Debug, Clone, Copy)]
pub struct ParentLocus<'a> {
    pub id: &'a str,
    pub slots: &'a [ParentalAllele],
}

/// Request to transmit one locus from mother and father to a child.
#[derive(Debug, Clone, Copy)]
pub struct TransmitReq<'a> {
    pub pack: &'a Pack,
    pub child_id: &'a str,
    pub child_sex: &'a str,
    pub mother: ParentLocus<'a>,
    pub father: ParentLocus<'a>,
    pub maternal_rule: Option<&'a TransmissionSpec>,
    pub paternal_rule: Option<&'a TransmissionSpec>,
    pub master_seed: u64,
}

fn meiosis_err(msg: &str) -> Error {
    Error::InvalidConfig(vec![format!("meiosis: {msg}")])
}

/// Counted repeat units of a haplotype using `pack.ranges.counted_segments` (or all repeat segments).
#[must_use]
pub fn counted_units(pack: &Pack, hap: &Haplotype) -> u32 {
    let counted = pack
        .ranges
        .as_ref()
        .map(|r| r.counted_segments.as_slice())
        .unwrap_or_default();
    let total: usize = hap
        .segments
        .iter()
        .filter(|s| {
            if counted.is_empty() {
                s.repeat
            } else {
                counted.iter().any(|id| id == &s.id)
            }
        })
        .map(|s| s.units.len())
        .sum();
    u32::try_from(total).unwrap_or(u32::MAX)
}

fn pathogenic_band<'a>(pack: &'a Pack, class: &str) -> Option<&'a Band> {
    let class_bands = pack
        .allele_classes
        .iter()
        .find(|c| c.id == class)
        .map(|c| c.bands.as_slice())
        .unwrap_or_default();
    let bands = if class_bands.is_empty() {
        pack.ranges
            .as_ref()
            .map(|r| r.bands.as_slice())
            .unwrap_or_default()
    } else {
        class_bands
    };
    bands.iter().find(|b| b.label == "pathogenic")
}

/// `true` when `hap`'s counted repeat units fall in the pack's `pathogenic` band.
#[must_use]
pub fn is_pathogenic(pack: &Pack, hap: &Haplotype) -> bool {
    let Some(band) = pathogenic_band(pack, &hap.class) else {
        return false;
    };
    let n = counted_units(pack, hap);
    n >= band.min && band.max.is_none_or(|mx| n <= mx)
}

/// Gamete plan `(side, count)` for `(chrom_class, child_sex)`.
fn gamete_plan(chrom: ChromClass, child_sex: &str) -> Vec<ParentSide> {
    let nx = child_sex.chars().filter(|&c| c == 'X').count();
    let ny = child_sex.chars().filter(|&c| c == 'Y').count();
    match chrom {
        ChromClass::Autosome => vec![ParentSide::Maternal, ParentSide::Paternal],
        ChromClass::X => {
            let mut sides = Vec::new();
            if nx >= 1 {
                sides.push(ParentSide::Maternal);
            }
            // XX / XXY daughters/males with >= 2 X chromosomes receive paternal X (or extra maternal X).
            if nx >= 2 && ny == 0 {
                sides.push(ParentSide::Paternal);
            } else if nx >= 2 {
                sides.push(ParentSide::Maternal);
            }
            sides
        }
        ChromClass::Y => {
            if ny >= 1 {
                vec![ParentSide::Paternal]
            } else {
                Vec::new()
            }
        }
        ChromClass::Mt => vec![ParentSide::Maternal],
    }
}

/// Transmit one locus from mother and father to a child according to `req`.
pub fn transmit_locus(req: &TransmitReq<'_>) -> crate::Result<InheritedLocus> {
    let plan = gamete_plan(req.pack.chrom_class, req.child_sex);
    let mut out = InheritedLocus {
        haplotypes: Vec::new(),
        flank_snps: Vec::new(),
        copies: 0,
        slots: Vec::new(),
        events: Vec::new(),
    };
    let mut next_copy = 1_u32;
    for (gamete_idx, side) in plan.into_iter().enumerate() {
        let (parent, rule) = match side {
            ParentSide::Maternal => (req.mother, req.maternal_rule),
            ParentSide::Paternal => (req.father, req.paternal_rule),
        };
        let path = format!(
            "meiosis/{}/{}/{}/{gamete_idx}",
            req.child_id,
            req.pack.id,
            side.as_str()
        );
        let mut rng = Stream::new(req.master_seed, &path);
        transmit_gamete(
            req,
            (parent, side, rule),
            &mut next_copy,
            &mut rng,
            &mut out,
        )?;
    }
    Ok(out)
}

fn push_null_gamete(
    req: &TransmitReq<'_>,
    parent_id: &str,
    side: ParentSide,
    out: &mut InheritedLocus,
) {
    out.slots.push(ParentalAllele {
        source_copy: None,
        components: Vec::new(),
        flank_snps: Vec::new(),
    });
    out.events.push(MeiosisEvent {
        member_id: req.child_id.to_owned(),
        sex: req.child_sex.to_owned(),
        locus_id: req.pack.id.clone(),
        child_copy: 0,
        parent_id: parent_id.to_owned(),
        parent_side: Some(side),
        parent_copy: None,
        parent_units: 0,
        child_units: 0,
        delta: 0,
        dropped_interruptions: 0,
        methylation: None,
        null_allele: true,
    });
}

fn transmit_gamete(
    req: &TransmitReq<'_>,
    (parent, side, rule): (ParentLocus<'_>, ParentSide, Option<&TransmissionSpec>),
    next_copy: &mut u32,
    rng: &mut Stream,
    out: &mut InheritedLocus,
) -> crate::Result<()> {
    let slot = pick_slot(req, parent, side, rule, rng)?;
    if slot.components.is_empty() {
        push_null_gamete(req, parent.id, side, out);
        return Ok(());
    }
    let copy = *next_copy;
    *next_copy += 1;
    out.copies += 1;
    let ibd_flanks: Vec<Snp> = slot
        .flank_snps
        .iter()
        .filter(|s| matches!(s.target, Target::Flank { .. }))
        .cloned()
        .collect();
    let mut child_comps = Vec::with_capacity(slot.components.len());
    let (mut p_units, mut c_units, mut applied_delta, mut dropped, mut final_meth) =
        (0_u32, 0_u32, 0_i32, 0_u32, None);
    for (k, parent_hap) in slot.components.iter().enumerate() {
        let mut h = parent_hap.clone();
        h.copy = copy;
        h.name = format!("{}.c{copy}.{}", req.pack.id, k + 1);
        let pu = counted_units(req.pack, &h);
        let was_path = is_pathogenic(req.pack, &h);
        let (d, dr) = mutate_haplotype_in_place(req.pack, &mut h, rule, rng)?;
        let cu = counted_units(req.pack, &h);
        reprogram_methylation(req.pack, &mut h, was_path, rule);
        if k == 0 {
            (p_units, c_units, applied_delta, dropped, final_meth) = (pu, cu, d, dr, h.methylation);
        }
        out.haplotypes.push(h.clone());
        out.flank_snps.push(ibd_flanks.clone());
        child_comps.push(h);
    }
    out.slots.push(ParentalAllele {
        source_copy: Some(copy),
        components: child_comps,
        flank_snps: ibd_flanks,
    });
    out.events.push(MeiosisEvent {
        member_id: req.child_id.to_owned(),
        sex: req.child_sex.to_owned(),
        locus_id: req.pack.id.clone(),
        child_copy: copy,
        parent_id: parent.id.to_owned(),
        parent_side: Some(side),
        parent_copy: slot.source_copy,
        parent_units: p_units,
        child_units: c_units,
        delta: applied_delta,
        dropped_interruptions: dropped,
        methylation: final_meth,
        null_allele: false,
    });
    Ok(())
}

fn pick_slot<'a>(
    req: &TransmitReq<'_>,
    parent: ParentLocus<'a>,
    side: ParentSide,
    rule: Option<&TransmissionSpec>,
    rng: &mut Stream,
) -> crate::Result<&'a ParentalAllele> {
    if parent.slots.is_empty() {
        return Err(meiosis_err(&format!(
            "{}/{}: {} parent {} has 0 copies to transmit",
            req.child_id,
            req.pack.id,
            side.as_str(),
            parent.id
        )));
    }
    if let Some(wanted) = rule.and_then(|r| r.parental_copy) {
        let target = (wanted > 0).then_some(wanted);
        return parent
            .slots
            .iter()
            .find(|s| s.source_copy == target)
            .ok_or_else(|| {
                meiosis_err(&format!(
                    "{}/{}: {} parent {} has no copy {wanted}",
                    req.child_id,
                    req.pack.id,
                    side.as_str(),
                    parent.id
                ))
            });
    }
    let idx = usize::try_from(rng.below(parent.slots.len() as u64)).unwrap_or(0);
    Ok(&parent.slots[idx])
}

/// Mutate a haplotype's repeat segments in-place (preserving interruptions unless
/// `drop_interruptions > 0`). Returns `(actual_delta, dropped_interruptions)`.
pub fn mutate_haplotype_in_place(
    pack: &Pack,
    hap: &mut Haplotype,
    rule: Option<&TransmissionSpec>,
    rng: &mut Stream,
) -> crate::Result<(i32, u32)> {
    let Some(rule) = rule else {
        return Ok((0, 0));
    };
    let dominant = dominant_repeat_symbol(pack, hap);
    let dropped = if rule.drop_interruptions > 0
        && let Some((sym, seq)) = dominant.as_ref()
    {
        drop_interruption_blocks(&mut hap.segments, sym, seq, rule.drop_interruptions)
    } else {
        0
    };
    let raw_delta = if let Some(d) = rule.delta {
        d
    } else if rule.step_sd > 0.0 || rule.step_mean.abs() > 0.0 {
        #[expect(
            clippy::cast_possible_truncation,
            reason = "meiotic unit step fits in i32"
        )]
        let step = rng.normal(rule.step_mean, rule.step_sd).round() as i32;
        step
    } else {
        0
    };
    if raw_delta == 0 {
        return Ok((0, dropped));
    }
    let seg_idx = find_target_segment(pack, hap, rule.segment.as_deref())?;
    let (sym, seq) = dominant
        .or_else(|| {
            hap.segments[seg_idx]
                .units
                .last()
                .map(|u| (u.symbol.clone(), u.sequence.clone()))
        })
        .ok_or_else(|| meiosis_err(&format!("{}: no repeat units to mutate", pack.id)))?;
    let actual = apply_length_delta(&mut hap.segments[seg_idx], &sym, &seq, raw_delta);
    Ok((actual, dropped))
}

fn dominant_repeat_symbol(pack: &Pack, hap: &Haplotype) -> Option<(String, String)> {
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    for seg in hap.segments.iter().filter(|s| s.repeat) {
        for u in &seg.units {
            *counts.entry(u.symbol.as_str()).or_insert(0) += 1;
        }
    }
    let (&sym, _) = counts.iter().max_by_key(|&(_, c)| *c)?;
    let seq = pack.units.get(sym).cloned().or_else(|| {
        hap.segments
            .iter()
            .flat_map(|s| &s.units)
            .find(|u| u.symbol == sym)
            .map(|u| u.sequence.clone())
    })?;
    Some((sym.to_owned(), seq))
}

/// Convert up to `max_drop` interruption blocks (contiguous non-dominant repeat units without
/// variants) into the dominant repeat motif in-place.
fn drop_interruption_blocks(
    segments: &mut [SegmentInstance],
    dom_sym: &str,
    dom_seq: &str,
    max_drop: u32,
) -> u32 {
    let mut dropped = 0_u32;
    for seg in segments.iter_mut().filter(|s| s.repeat) {
        let mut i = 0;
        while i < seg.units.len() && dropped < max_drop {
            let is_int = seg.units[i].symbol != dom_sym && seg.units[i].variant.is_none();
            if !is_int {
                i += 1;
                continue;
            }
            while i < seg.units.len()
                && seg.units[i].symbol != dom_sym
                && seg.units[i].variant.is_none()
            {
                dom_sym.clone_into(&mut seg.units[i].symbol);
                dom_seq.clone_into(&mut seg.units[i].sequence);
                i += 1;
            }
            dropped += 1;
        }
    }
    dropped
}

fn find_target_segment(
    pack: &Pack,
    hap: &Haplotype,
    explicit: Option<&str>,
) -> crate::Result<usize> {
    if let Some(id) = explicit {
        return hap
            .segments
            .iter()
            .position(|s| s.repeat && s.id == id)
            .ok_or_else(|| {
                meiosis_err(&format!(
                    "{}: target segment {id:?} is not a repeat segment",
                    pack.id
                ))
            });
    }
    let counted = pack
        .ranges
        .as_ref()
        .map(|r| r.counted_segments.as_slice())
        .unwrap_or_default();
    if !counted.is_empty()
        && let Some(idx) = hap
            .segments
            .iter()
            .rposition(|s| s.repeat && !s.units.is_empty() && counted.iter().any(|c| c == &s.id))
    {
        return Ok(idx);
    }
    hap.segments
        .iter()
        .rposition(|s| s.repeat && !s.units.is_empty())
        .ok_or_else(|| meiosis_err(&format!("{}: no non-empty repeat segment", pack.id)))
}

fn apply_length_delta(seg: &mut SegmentInstance, sym: &str, seq: &str, delta: i32) -> i32 {
    if delta > 0 {
        let add = usize::try_from(delta).unwrap_or(0);
        seg.units.reserve(add);
        for _ in 0..add {
            seg.units.push(UnitInstance {
                symbol: sym.to_owned(),
                sequence: seq.to_owned(),
                variant: None,
            });
        }
        return delta;
    }
    let want_remove = usize::try_from(delta.unsigned_abs()).unwrap_or(0);
    let mut removed = 0_usize;
    while removed < want_remove && seg.units.len() > 1 {
        let Some(last) = seg.units.last() else {
            break;
        };
        if last.symbol != sym || last.variant.is_some() {
            break;
        }
        seg.units.pop();
        removed += 1;
    }
    -i32::try_from(removed).unwrap_or(i32::MAX)
}

fn reprogram_methylation(
    pack: &Pack,
    hap: &mut Haplotype,
    was_pathogenic: bool,
    rule: Option<&TransmissionSpec>,
) {
    if !is_pathogenic(pack, hap) {
        return;
    }
    if let Some(m) = rule.and_then(|r| r.full_mutation_methylation) {
        hap.methylation = Some(m);
    } else if !was_pathogenic {
        hap.methylation = Some(FULL_MUTATION_METH_DEFAULT);
    }
}
