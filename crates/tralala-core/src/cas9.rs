//! Cas9-targeted libraries (issue #62): `PacBio` `PureTarget` / No-Amp (`both_ends`) and ONT
//! `nCATS` (`one_end`). Guides are located on each haplotype like amplicon primers; molecules are slices
//! of the haplotype, so they carry no PCR artefacts and never touch the truth.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::library::{largest_remainder, matches};
use crate::rng::Stream;

/// Protospacer length; the cut lies between protospacer positions 17 and 18 (3 bp before the PAM).
pub const GUIDE_LEN: usize = 20;
const CUT: usize = 17;

/// ponytail: one-end lengths and off-target starts are rounded to this grid so each distinct
/// molecule is one simulator job; upgrade: per-read jobs or a multi-template adapter API.
pub const BIN: usize = 100;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Cas9Mode {
    /// Molecule = the haplotype between the two cuts (`PureTarget`, No-Amp).
    BothEnds,
    /// Molecule starts at a cut and runs through the PAM into the target, length drawn (nCATS).
    OneEnd,
}

/// `length = { mean, sd }`: molecule length in bp, normal, at least 1.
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

/// One molecule species on a haplotype: `[start, end)`, its reads, and whether it is off-target.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Piece {
    pub off_target: bool,
    pub start: usize,
    pub end: usize,
    pub reads: u64,
}

/// A cas9 library's molecule model: `mode`, the `one_end` `length`, `off_target_fraction`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Design {
    pub mode: Cas9Mode,
    pub length: Option<MoleculeLength>,
    pub off_target_fraction: f64,
}

/// Config problems of a cas9 library (`guides`, `mode`/`length`, `off_target_fraction`).
#[must_use]
pub fn check(guides: &[String; 2], d: &Design) -> Vec<String> {
    let mut p = Vec::new();
    for g in guides {
        if g.len() != GUIDE_LEN || !g.bytes().all(|b| b"ACGTacgt".contains(&b)) {
            p.push(format!(
                "guide {g:?}: need a {GUIDE_LEN}-nt protospacer of A/C/G/T (PAM not included)"
            ));
        }
    }
    match (d.mode, d.length) {
        (Cas9Mode::OneEnd, None) => p.push("mode one_end needs length = { mean, sd }".into()),
        (Cas9Mode::BothEnds, Some(_)) => {
            p.push("length is for mode one_end; both_ends molecules run cut to cut".into());
        }
        (_, Some(l))
            if !(l.mean.is_finite() && l.mean >= 1.0 && l.sd.is_finite() && l.sd >= 0.0) =>
        {
            p.push("length: mean must be >= 1 and sd >= 0".into());
        }
        _ => {}
    }
    if !(0.0..=1.0).contains(&d.off_target_fraction) {
        p.push("off_target_fraction must be in [0, 1]".into());
    }
    p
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

/// Molecules of one haplotype of length `len` with the two guides' `cuts`: `reads` split into
/// on- and off-target by `off_target_fraction` (largest remainder), on-target per `mode`.
/// Off-target molecules are random fragments of the haplotype with the on-target length model.
/// Draws come from `rng` only; returned sorted, one entry per distinct molecule.
///
/// ponytail: off-target fragments come from this haplotype window, not the genome; upgrade:
/// background from reference intervals (like `paralogs`).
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
    let off = design.off_target_fraction;
    let split = largest_remainder(&[1.0 - off, off], reads);
    let mut out = BTreeMap::<(bool, usize, usize), u64>::new();
    let draw = |rng: &mut Stream| {
        design
            .length
            .map_or(hi.pos - lo.pos, |m| draw_len(m, len, rng))
    };
    match design.mode {
        Cas9Mode::BothEnds if split[0] > 0 => {
            out.insert((false, lo.pos, hi.pos), split[0]);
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
            for _ in 0..split[0] {
                let bp = draw(rng);
                let key = if rng.below(2) == 0 {
                    (false, lo.pos, (lo.pos + bp).min(len))
                } else {
                    (false, hi.pos.saturating_sub(bp), hi.pos)
                };
                *out.entry(key).or_default() += 1;
            }
        }
    }
    for _ in 0..split[1] {
        let bp = draw(rng).min(len);
        let span = u64::try_from(len - bp + 1).unwrap_or(u64::MAX);
        let start = usize::try_from(rng.below(span)).unwrap_or(0);
        let start = start - start % BIN;
        *out.entry((true, start, start + bp)).or_default() += 1;
    }
    Ok(out
        .into_iter()
        .map(|((off_target, start, end), reads)| Piece {
            off_target,
            start,
            end,
            reads,
        })
        .collect())
}

/// A length from `model`, at least 1, rounded up to `BIN` and capped at `len`.
fn draw_len(model: MoleculeLength, len: usize, rng: &mut Stream) -> usize {
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "clamped to [1, len]; haplotypes are far below 2^53"
    )]
    let bp = rng
        .normal(model.mean, model.sd)
        .round()
        .clamp(1.0, len as f64) as usize;
    (bp.div_ceil(BIN) * BIN).min(len)
}

#[cfg(test)]
mod tests {
    use super::*;

    // 25 bp left part: guide G1 (20) + PAM AGG; then the target; then CCT + revcomp(G2).
    const G1: &str = "GATTACAGATTACAGATTAC";
    const G2: &str = "TTTTCCCCGGGGAAAATTCC"; // revcomp: GGAATTTTCCCCGGGGAAAA

    const fn d(mode: Cas9Mode, length: Option<MoleculeLength>, f: f64) -> Design {
        Design {
            mode,
            length,
            off_target_fraction: f,
        }
    }

    fn hap() -> Vec<u8> {
        [
            b"aa".as_slice(),
            G1.as_bytes(),
            b"AGG",
            b"TATATATATATATATATATA",
            b"CCT",
            b"GGAATTTTCCCCGGGGAAAA",
            b"tt",
        ]
        .concat()
    }

    #[test]
    fn guides_are_located_once_with_pam() {
        let h = hap();
        let l = find_cut(&h, G1, "h").expect("left");
        assert_eq!(
            l,
            Cut {
                pos: 2 + 17,
                forward: true
            }
        );
        let r = find_cut(&h, G2, "h").expect("right");
        // CCT at 45, protospacer (minus) at [48, 68); cut 3 bp from the PAM: 48 + 3.
        assert_eq!(
            r,
            Cut {
                pos: 51,
                forward: false
            }
        );
        // No PAM after the match: zero hits.
        let no_pam = [G1.as_bytes(), b"ATT"].concat();
        let e = find_cut(&no_pam, G1, "h1").unwrap_err().to_string();
        assert!(
            e.contains(G1) && e.contains("matches 0 times") && e.contains("h1"),
            "{e}"
        );
        // Twice: error.
        let twice = [h.as_slice(), &h].concat();
        let e = find_cut(&twice, G1, "h").unwrap_err().to_string();
        assert!(e.contains("matches 2 times"), "{e}");
    }

    #[test]
    fn both_ends_is_cut_to_cut() {
        let h = hap();
        let cuts = [
            find_cut(&h, G2, "h").expect("r"),
            find_cut(&h, G1, "h").expect("l"),
        ];
        let mut rng = Stream::new(1, "x");
        let m = molecules(
            h.len(),
            cuts,
            &d(Cas9Mode::BothEnds, None, 0.0),
            10,
            &mut rng,
        )
        .expect("m");
        assert_eq!(
            m,
            vec![Piece {
                off_target: false,
                start: 19,
                end: 51,
                reads: 10
            }]
        );
        assert_eq!(
            h[19..51],
            *format!("TACAGG{}CCTGGA", "TA".repeat(10)).as_bytes()
        );
        let off = molecules(
            h.len(),
            cuts,
            &d(Cas9Mode::BothEnds, None, 0.3),
            10,
            &mut rng,
        )
        .expect("m");
        let n = |o: bool| {
            off.iter()
                .filter(|p| p.off_target == o)
                .map(|p| p.reads)
                .sum::<u64>()
        };
        assert_eq!((n(false), n(true)), (7, 3));
        assert!(
            off.iter()
                .all(|p| p.end - p.start == 32 && p.end <= h.len())
        );
    }

    #[test]
    fn one_end_starts_at_the_cut_and_clips() {
        let len = 1000;
        let cuts = [
            Cut {
                pos: 100,
                forward: true,
            },
            Cut {
                pos: 900,
                forward: false,
            },
        ];
        let l = Some(MoleculeLength {
            mean: 300.0,
            sd: 0.0,
        });
        let mut rng = Stream::new(3, "cas9");
        let m = molecules(len, cuts, &d(Cas9Mode::OneEnd, l, 0.0), 50, &mut rng).expect("m");
        assert_eq!(m.len(), 2, "{m:?}");
        assert_eq!((m[0].start, m[0].end), (100, 400));
        assert_eq!((m[1].start, m[1].end), (600, 900));
        assert_eq!(m.iter().map(|p| p.reads).sum::<u64>(), 50);
        // Longer than the haplotype: clipped at its ends.
        let long = Some(MoleculeLength {
            mean: 5000.0,
            sd: 0.0,
        });
        let m = molecules(len, cuts, &d(Cas9Mode::OneEnd, long, 0.0), 20, &mut rng).expect("m");
        assert_eq!(
            m.iter().map(|p| (p.start, p.end)).collect::<Vec<_>>(),
            vec![(0, 900), (100, 1000)]
        );
        // Same seed, same molecules.
        let run = || {
            let mut r = Stream::new(9, "d");
            let l = Some(MoleculeLength {
                mean: 300.0,
                sd: 80.0,
            });
            molecules(len, cuts, &d(Cas9Mode::OneEnd, l, 0.1), 200, &mut r).expect("m")
        };
        assert_eq!(run(), run());
        assert!(
            run()
                .iter()
                .all(|p| (p.end - p.start) % BIN == 0 || p.end == len)
        );
        // PAM facing outward: error.
        let out = [
            Cut {
                pos: 100,
                forward: false,
            },
            Cut {
                pos: 900,
                forward: false,
            },
        ];
        assert!(molecules(len, out, &d(Cas9Mode::OneEnd, l, 0.0), 5, &mut rng).is_err());
    }

    #[test]
    fn config_checks() {
        let ok = [G1.to_string(), G2.to_string()];
        assert_eq!(
            check(&ok, &d(Cas9Mode::BothEnds, None, 0.1)),
            Vec::<String>::new()
        );
        let bad = ["ACGT".to_string(), "NNNNNNNNNNNNNNNNNNNN".to_string()];
        let l = Some(MoleculeLength {
            mean: 0.0,
            sd: -1.0,
        });
        assert_eq!(check(&bad, &d(Cas9Mode::OneEnd, l, 2.0)).len(), 4);
        assert_eq!(check(&ok, &d(Cas9Mode::OneEnd, None, 0.0)).len(), 1);
        assert_eq!(check(&ok, &d(Cas9Mode::BothEnds, l, 0.0)).len(), 1);
    }
}
