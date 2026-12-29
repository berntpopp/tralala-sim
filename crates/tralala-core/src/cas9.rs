//! Cas9-targeted libraries (issue #62): `PacBio` `PureTarget` / No-Amp (`both_ends`) and ONT
//! `nCATS` (`one_end`). Guides are located on each haplotype like amplicon primers; molecules are slices
//! of the haplotype, so they carry no PCR artefacts and never touch the truth.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::allele::{MapKind, MapRecord};
use crate::capture::{Bed, parse_bed_raw};
use crate::library::{largest_remainder, matches};
use crate::rng::Stream;

/// Protospacer length; the cut lies between protospacer positions 17 and 18 (3 bp before the PAM).
pub const GUIDE_LEN: usize = 20;
const CUT: usize = 17;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Cas9Mode {
    /// Molecule = the haplotype between the two cuts (`PureTarget`, No-Amp).
    BothEnds,
    /// Molecule starts at a cut and runs through the PAM into the target, length drawn (nCATS).
    OneEnd,
}

/// `length = { mean, sd }`: molecule length in bp, normal, resampled below `MIN_MOLECULE_BP`.
///
/// ponytail: symmetric normal resampled below `MIN_MOLECULE_BP`; upgrade: log-normal length model
/// for right-skewed genomic fragments.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MoleculeLength {
    pub mean: f64,
    pub sd: f64,
}

/// A guide's cut on a haplotype: the 0-based position before which Cas9 cuts, and whether the
/// guide (protospacer + NGG) lies on the forward strand, i.e. its PAM is to the right of the cut.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cut {
    pub pos: usize,
    pub forward: bool,
}

/// One on-target molecule species on a haplotype: `[start, end)` and its read count.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Piece {
    pub start: usize,
    pub end: usize,
    pub reads: u64,
}

/// A cas9 library's molecule model: `mode`, `one_end` `length`, and genome-wide off-target model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Design {
    pub mode: Cas9Mode,
    pub length: Option<MoleculeLength>,
    pub off_target_fraction: f64,
    pub off_target_length: Option<MoleculeLength>,
}

fn valid_len(l: MoleculeLength) -> bool {
    l.mean.is_finite() && l.mean >= 1.0 && l.sd.is_finite() && l.sd >= 0.0
}

/// Config problems of a cas9 library (`guides`/`cuts`, `mode`/`length`, off-target settings).
#[must_use]
pub fn check(guides: Option<&[String; 2]>, cuts: Option<&str>, d: &Design) -> Vec<String> {
    let mut p = Vec::new();
    match (guides, cuts) {
        (Some(gs), None) => {
            for g in gs {
                if g.len() != GUIDE_LEN || !g.bytes().all(|b| b"ACGTacgt".contains(&b)) {
                    p.push(format!(
                        "guide {g:?}: need a {GUIDE_LEN}-nt protospacer of A/C/G/T (PAM not included)"
                    ));
                }
            }
        }
        (None, Some(path)) if path.trim().is_empty() => {
            p.push("cuts: BED path must not be empty".into());
        }
        (None, Some(_)) => {}
        _ => p.push("set exactly one of guides or cuts".into()),
    }
    match (d.mode, d.length) {
        (Cas9Mode::OneEnd, None) => p.push("mode one_end needs length = { mean, sd }".into()),
        (Cas9Mode::BothEnds, Some(_)) => {
            p.push("length is for mode one_end; both_ends molecules run cut to cut".into());
        }
        (_, Some(l)) if !valid_len(l) => {
            p.push("length: mean must be >= 1 and sd >= 0".into());
        }
        _ => {}
    }
    if !(0.0..=1.0).contains(&d.off_target_fraction) {
        p.push("off_target_fraction must be in [0, 1]".into());
    }
    if d.off_target_fraction > 0.0 && d.off_target_length.is_none() {
        p.push("off_target_fraction > 0 needs off_target_length = { mean, sd }".into());
    }
    if let Some(l) = d.off_target_length
        && !valid_len(l)
    {
        p.push("off_target_length: mean must be >= 1 and sd >= 0".into());
    }
    p
}

/// Parse a `cuts` BED (`chrom start end [name]`, 0-based half-open) without merging intervals, so
/// duplicate or overlapping target intervals over one locus stay visible and error in [`locus_cuts`].
pub fn parse_cuts(text: &str) -> crate::Result<Bed> {
    parse_bed_raw(text, "cuts")
}

/// The single `[start, end)` cut pair in `bed` overlapping `repeat` (`[start0, end)`) on `chrom`.
pub fn locus_cuts(
    bed: &Bed,
    chrom: &str,
    repeat: (u64, u64),
    pack_id: &str,
) -> crate::Result<(u64, u64)> {
    let (r0, r1) = repeat;
    let hits: Vec<(u64, u64)> = bed
        .get(chrom)
        .map(Vec::as_slice)
        .unwrap_or_default()
        .iter()
        .copied()
        .filter(|&(s, e)| {
            if r0 < r1 {
                s < r1 && e > r0
            } else {
                s <= r1 && e >= r0
            }
        })
        .collect();
    let [pair] = hits[..] else {
        return Err(crate::Error::InvalidConfig(vec![format!(
            "cuts: {} intervals overlap {pack_id} ({chrom}:{r0}-{r1}), need exactly 1",
            hits.len()
        )]));
    };
    Ok(pair)
}

/// Map a locus's reference `[lo, hi)` cut pair onto one haplotype through `map`. Both cuts must
/// lie in flanking `MapKind::Flank` records outside `repeat`; cutting inside the repeat or past
/// the assembled flanks is a hard error.
pub fn map_cuts(
    map: &[MapRecord],
    (lo, hi): (u64, u64),
    repeat: (u64, u64),
    hap: &str,
) -> crate::Result<[Cut; 2]> {
    let (r0, r1) = repeat;
    if lo >= r0 {
        let what = if lo < r1 || r0 == r1 {
            format!("left cut {lo} lies inside the repeat [{r0}, {r1}) on {hap}")
        } else {
            format!("cuts [{lo}, {hi}) do not span the repeat [{r0}, {r1}) on {hap}")
        };
        return Err(err("cuts", what));
    }
    if hi <= r1 {
        let what = if hi > r0 {
            format!("right cut {hi} lies inside the repeat [{r0}, {r1}) on {hap}")
        } else {
            format!("cuts [{lo}, {hi}) do not span the repeat [{r0}, {r1}) on {hap}")
        };
        return Err(err("cuts", what));
    }
    let left = map.iter().find_map(|r| match r.kind {
        MapKind::Flank { ref_start0: rs } if rs <= lo && lo < rs + (r.hap_end - r.hap_start) => {
            usize::try_from(r.hap_start + (lo - rs)).ok()
        }
        _ => None,
    });
    let right = map.iter().find_map(|r| match r.kind {
        MapKind::Flank { ref_start0: rs } if rs < hi && hi <= rs + (r.hap_end - r.hap_start) => {
            usize::try_from(r.hap_start + (hi - rs)).ok()
        }
        _ => None,
    });
    let left = left.ok_or_else(|| {
        err(
            "cuts",
            format!("left cut {lo} lies outside {hap}'s 5' flank or falls in a flank_deletion (increase flank_bp)"),
        )
    })?;
    let right = right.ok_or_else(|| {
        err(
            "cuts",
            format!("right cut {hi} lies outside {hap}'s 3' flank or falls in a flank_deletion (increase flank_bp)"),
        )
    })?;
    Ok([
        Cut {
            pos: left,
            forward: true,
        },
        Cut {
            pos: right,
            forward: false,
        },
    ])
}

/// Locate `guide` on `seq`: exactly one protospacer followed by NGG on either strand
/// (case-insensitive, like amplicon primers), else a hard error naming guide and haplotype.
pub fn find_cut(seq: &[u8], guide: &str, hap: &str) -> crate::Result<Cut> {
    let g = guide.to_ascii_uppercase();
    let pam = |b: Option<&u8>| b.is_some_and(|b| b.eq_ignore_ascii_case(&b'G'));
    let fwd = matches(seq, g.as_bytes())
        .into_iter()
        .filter(|&i| pam(seq.get(i + GUIDE_LEN + 1)) && pam(seq.get(i + GUIDE_LEN + 2)));
    let rc = crate::allele::revcomp(g.as_bytes()).map_err(|e| err(guide, e.to_string()))?;
    let cc = |b: Option<&u8>| b.is_some_and(|b| b.eq_ignore_ascii_case(&b'C'));
    // Minus strand: CCN + revcomp(protospacer) on the forward strand.
    let rev = matches(seq, &rc)
        .into_iter()
        .filter(|&j| j >= 3 && cc(seq.get(j - 3)) && cc(seq.get(j - 2)));
    let cuts: Vec<Cut> = fwd
        .map(|i| Cut {
            pos: i + CUT,
            forward: true,
        })
        .chain(rev.map(|j| Cut {
            pos: j + GUIDE_LEN - CUT,
            forward: false,
        }))
        .collect();
    let [cut] = cuts[..] else {
        return Err(err(
            guide,
            format!(
                "matches {} times with PAM NGG on haplotype {hap}, need exactly 1",
                cuts.len()
            ),
        ));
    };
    Ok(cut)
}

fn err(guide: &str, reason: String) -> crate::Error {
    crate::Error::Cas9 {
        guide: guide.to_owned(),
        reason,
    }
}

/// Split total library `reads` into `(on_target, off_target)` by largest remainder.
#[must_use]
pub fn split_reads(reads: u64, off_target_fraction: f64) -> (u64, u64) {
    let s = largest_remainder(&[1.0 - off_target_fraction, off_target_fraction], reads);
    (s[0], s[1])
}

/// On-target molecules of one haplotype of length `len` with `cuts` for `reads` on-target reads.
/// Draws come from `rng` only; returned sorted, one entry per distinct molecule.
pub fn molecules(
    len: usize,
    cuts: [Cut; 2],
    design: &Design,
    reads: u64,
    rng: &mut Stream,
) -> crate::Result<Vec<Piece>> {
    let (lo, hi) = if cuts[0].pos <= cuts[1].pos {
        (cuts[0], cuts[1])
    } else {
        (cuts[1], cuts[0])
    };
    if lo.pos == hi.pos {
        return Err(err(
            "pair",
            format!("both guides cut at position {}", lo.pos),
        ));
    }
    let mut out = BTreeMap::<(usize, usize), u64>::new();
    match design.mode {
        Cas9Mode::BothEnds if reads > 0 => {
            out.insert((lo.pos, hi.pos), reads);
        }
        Cas9Mode::BothEnds => {}
        Cas9Mode::OneEnd => {
            // nCATS: Cas9 stays on the PAM-distal side, so the read runs from the cut through
            // the PAM; both guides must face the target between them.
            if !lo.forward || hi.forward {
                return Err(err(
                    "pair",
                    "one_end needs the left guide's PAM to face right and the right guide's to \
                     face left (into the target between the cuts)"
                        .into(),
                ));
            }
            let m = design
                .length
                .ok_or_else(|| err("length", "one_end needs length".into()))?;
            for _ in 0..reads {
                let bp = draw_len(m, len, rng);
                let key = if rng.below(2) == 0 {
                    (lo.pos, (lo.pos + bp).min(len))
                } else {
                    (hi.pos.saturating_sub(bp), hi.pos)
                };
                *out.entry(key).or_default() += 1;
            }
        }
    }
    Ok(out
        .into_iter()
        .map(|((start, end), reads)| Piece { start, end, reads })
        .collect())
}

/// Minimum molecule length when `model.mean` and `max_bp` allow it: PBSIM3 `--strategy templ`
/// segfaults on sub-15 bp templates, and negative normal tail draws should be resampled rather
/// than piled onto 1 bp.
const MIN_MOLECULE_BP: f64 = 100.0;

/// Draw one candidate `(contig_index, start0, end)` genome-wide off-target interval from
/// `contig_lens` (weighted by `weights`), with length drawn from `model` and clamped to the contig.
pub fn draw_off_target(
    contig_lens: &[u64],
    weights: &[f64],
    model: MoleculeLength,
    rng: &mut Stream,
) -> Option<(usize, u64, u64)> {
    let ci = rng.categorical(weights)?;
    let contig_len = *contig_lens.get(ci)?;
    if contig_len == 0 {
        return None;
    }
    let bp = sample_bp(model, contig_len, rng);
    let start = rng.below(contig_len - bp + 1);
    Some((ci, start, start + bp))
}

/// True when `seq` contains at least one `A`/`C`/`G`/`T` base (not an `N`-only window).
#[must_use]
pub fn has_acgt(seq: &[u8]) -> bool {
    seq.iter().any(|b| b"ACGTacgt".contains(b))
}

/// Exact integer length drawn from `model` in `[floor, max_bp]`.
fn sample_bp(model: MoleculeLength, max_bp: u64, rng: &mut Stream) -> u64 {
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "clamped to [1, max_bp]; contig and haplotype lengths are far below 2^53"
    )]
    {
        let hi = max_bp as f64;
        let floor = (model.mean * 0.5).clamp(1.0, MIN_MOLECULE_BP).min(hi);
        for _ in 0..64 {
            let x = rng.normal(model.mean, model.sd).round();
            if x >= floor {
                return (x.min(hi) as u64).min(max_bp);
            }
        }
        (floor as u64).clamp(1, max_bp)
    }
}

/// Exact integer length drawn from `model`, clamped to `len`.
fn draw_len(model: MoleculeLength, len: usize, rng: &mut Stream) -> usize {
    usize::try_from(sample_bp(model, len as u64, rng)).unwrap_or(len)
}

#[cfg(test)]
#[path = "cas9_tests.rs"]
mod tests;
