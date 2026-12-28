//! SNPs on assembled haplotypes, placed through the coordinate map (no back-translation, A6).
//!
//! A SNP's target is variant-independent: a flank base (1-based reference position) or a base of
//! a unit (segment, 1-based unit index, 0-based offset in reference orientation). So the wildtype
//! twin gets the same SNPs. A SNP may not fall in a variant-edited unit (its base would differ in
//! the twin); a file SNP there is an error, random SNPs avoid those units.

use std::collections::BTreeSet;

use serde::Serialize;

use crate::allele::{Assembled, MapKind, MapRecord};
use crate::config::SnpRegion;
use crate::rng::Stream;

fn err(msg: impl std::fmt::Display) -> crate::Error {
    crate::Error::InvalidConfig(vec![format!("snps: {msg}")])
}

/// One line of a SNP file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SnpSpec {
    pub haplotype: String,
    /// 1-based on the haplotype.
    pub pos: u64,
    pub ref_base: u8,
    pub alt: u8,
}

/// Parse `haplotype<TAB>pos<TAB>ref<TAB>alt` lines; `#` lines and blank lines are skipped, and a
/// first non-comment line `haplotype\tpos\tref\talt` is a header. Bases are one of ACGT; ref ≠ alt.
pub fn parse_tsv(text: &str) -> crate::Result<Vec<SnpSpec>> {
    let base = |s: &str, n: usize| -> crate::Result<u8> {
        match s.to_ascii_uppercase().as_bytes() {
            [b @ (b'A' | b'C' | b'G' | b'T')] => Ok(*b),
            _ => Err(err(format!(
                "line {n}: base {s:?} is not one of A, C, G, T"
            ))),
        }
    };
    let mut out = Vec::new();
    let mut seen_header = false;
    for (i, line) in text.lines().enumerate() {
        let n = i + 1;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').map(str::trim).collect();
        if out.is_empty() && !seen_header && f == ["haplotype", "pos", "ref", "alt"] {
            seen_header = true;
            continue;
        }
        let [hap, pos, r, a] = f[..] else {
            return Err(err(format!(
                "line {n}: expected 4 tab-separated fields, got {}",
                f.len()
            )));
        };
        let pos: u64 = pos
            .parse()
            .ok()
            .filter(|&p| p > 0)
            .ok_or_else(|| err(format!("line {n}: pos {pos:?} is not a positive integer")))?;
        let (ref_base, alt) = (base(r, n)?, base(a, n)?);
        if ref_base == alt {
            return Err(err(format!("line {n}: ref equals alt")));
        }
        out.push(SnpSpec {
            haplotype: hap.into(),
            pos,
            ref_base,
            alt,
        });
    }
    Ok(out)
}

/// Where a SNP sits, independent of repeat lengths elsewhere on the haplotype.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Target {
    Flank {
        ref_pos: u64,
    },
    Unit {
        segment: String,
        unit: u32,
        offset: u64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Source {
    File,
    Random,
}

/// A SNP to apply (upper-case `ref_base`/`alt`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Snp {
    pub target: Target,
    #[serde(serialize_with = "as_char")]
    pub ref_base: u8,
    #[serde(serialize_with = "as_char")]
    pub alt: u8,
    pub source: Source,
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde serialize_with passes &T"
)]
fn as_char<S: serde::Serializer>(b: &u8, s: S) -> Result<S::Ok, S::Error> {
    s.serialize_char(char::from(*b))
}

/// The map record holding 0-based haplotype position `pos0`.
fn record_at(hap: &Assembled, pos0: u64) -> Option<&MapRecord> {
    let i = hap.map.partition_point(|r| r.hap_end <= pos0);
    hap.map.get(i).filter(|r| r.hap_start <= pos0)
}

fn edited(r: &MapRecord) -> bool {
    matches!(
        &r.kind,
        MapKind::Unit {
            variant: Some(_),
            ..
        }
    )
}

fn target_of(r: &MapRecord, pos0: u64) -> Target {
    match &r.kind {
        MapKind::Flank { ref_start0 } => Target::Flank {
            ref_pos: ref_start0 + pos0 - r.hap_start + 1,
        },
        MapKind::Unit { segment, index, .. } => Target::Unit {
            segment: segment.clone(),
            unit: *index,
            offset: pos0 - r.hap_start,
        },
    }
}

/// 0-based haplotype position of `t`, if this haplotype has it.
#[must_use]
pub fn position(hap: &Assembled, t: &Target) -> Option<u64> {
    hap.map.iter().find_map(|r| match (&r.kind, t) {
        (MapKind::Flank { ref_start0 }, Target::Flank { ref_pos }) => {
            let p = ref_pos.checked_sub(1)?.checked_sub(*ref_start0)? + r.hap_start;
            (p < r.hap_end).then_some(p)
        }
        (
            MapKind::Unit { segment, index, .. },
            Target::Unit {
                segment: s,
                unit,
                offset,
            },
        ) => (segment == s && index == unit && r.hap_start + offset < r.hap_end)
            .then_some(r.hap_start + offset),
        _ => None,
    })
}

/// File SNPs for this haplotype as targets; the ref base must match and the unit be unedited.
pub fn from_specs(hap: &Assembled, specs: &[&SnpSpec]) -> crate::Result<Vec<Snp>> {
    specs
        .iter()
        .map(|s| {
            let at = format!("{} pos {}", s.haplotype, s.pos);
            let pos0 = s.pos - 1;
            let r = record_at(hap, pos0).ok_or_else(|| {
                err(format!(
                    "{at}: past the haplotype end ({} bp)",
                    hap.sequence.len()
                ))
            })?;
            let found =
                hap.sequence[usize::try_from(pos0).unwrap_or(usize::MAX)].to_ascii_uppercase();
            if found != s.ref_base {
                return Err(err(format!(
                    "{at}: ref {} but the haplotype has {}",
                    char::from(s.ref_base),
                    char::from(found)
                )));
            }
            if edited(r) {
                return Err(err(format!("{at}: falls in a variant-edited unit")));
            }
            Ok(Snp {
                target: target_of(r, pos0),
                ref_base: s.ref_base,
                alt: s.alt,
                source: Source::File,
            })
        })
        .collect()
}

/// Random SNPs: `per_kb` per 1000 eligible bases (stochastic rounding), positions without
/// replacement, alt uniform over the other three bases. Eligible: in `region`, base ACGT, not in
/// an edited unit, not already a target in `taken`.
pub fn random(
    hap: &Assembled,
    region: SnpRegion,
    per_kb: f64,
    taken: &[Snp],
    rng: &mut Stream,
) -> Vec<Snp> {
    let taken: BTreeSet<u64> = taken
        .iter()
        .filter_map(|s| position(hap, &s.target))
        .collect();
    let mut pool: Vec<u64> = Vec::new();
    for r in &hap.map {
        let flank = matches!(r.kind, MapKind::Flank { .. });
        let wanted = match region {
            SnpRegion::Flanks => flank,
            SnpRegion::Repeat => !flank,
            SnpRegion::All => true,
        };
        if wanted && !edited(r) {
            pool.extend((r.hap_start..r.hap_end).filter(|p| {
                !taken.contains(p)
                    && matches!(
                        hap.sequence[usize::try_from(*p).unwrap_or(usize::MAX)]
                            .to_ascii_uppercase(),
                        b'A' | b'C' | b'G' | b'T'
                    )
            }));
        }
    }
    #[expect(clippy::cast_precision_loss, reason = "pool sizes are far below 2^53")]
    let expected = pool.len() as f64 * per_kb / 1000.0;
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "non-negative, bounded by the pool"
    )]
    let mut n = expected.floor() as usize;
    if rng.unit_f64() < expected.fract() {
        n += 1;
    }
    let n = n.min(pool.len());
    // Partial Fisher-Yates: the first n entries become a uniform sample without replacement.
    for i in 0..n {
        let j = i + usize::try_from(rng.below((pool.len() - i) as u64)).unwrap_or(0);
        pool.swap(i, j);
    }
    let mut picked = pool[..n].to_vec();
    picked.sort_unstable();
    picked
        .into_iter()
        .filter_map(|p| {
            let ref_base = hap.sequence[usize::try_from(p).ok()?].to_ascii_uppercase();
            let others: Vec<u8> = b"ACGT".iter().copied().filter(|&b| b != ref_base).collect();
            let alt = others[usize::try_from(rng.below(3)).ok()?];
            Some(Snp {
                target: target_of(record_at(hap, p)?, p),
                ref_base,
                alt,
                source: Source::Random,
            })
        })
        .collect()
}

/// Apply `snps` (keeping each base's case); every target must exist, match its ref base and be
/// unique. Returns the 0-based positions in `snps` order.
pub fn apply(hap: &mut Assembled, snps: &[Snp]) -> crate::Result<Vec<u64>> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(snps.len());
    for s in snps {
        let p = position(hap, &s.target).ok_or_else(|| {
            err(format!(
                "{}: target {:?} is not on this haplotype",
                hap.name, s.target
            ))
        })?;
        if !seen.insert(p) {
            return Err(err(format!("{}: two SNPs at position {}", hap.name, p + 1)));
        }
        let b = &mut hap.sequence[usize::try_from(p).unwrap_or(usize::MAX)];
        if b.to_ascii_uppercase() != s.ref_base {
            return Err(err(format!(
                "{}: position {} is {}, not ref {}",
                hap.name,
                p + 1,
                char::from(*b),
                char::from(s.ref_base)
            )));
        }
        *b = if b.is_ascii_lowercase() {
            s.alt.to_ascii_lowercase()
        } else {
            s.alt
        };
        out.push(p);
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
