//! Amplicon molecule artefacts (issue #34): PCR stutter and chimeras as extra templates.
//!
//! Library stage only: each artefact is a molecule spliced from the assembled parent amplicons,
//! simulated as its own job with reads carved from its parent's PCR count. Artefacts never
//! enter the haplotypes or their truth.
//!
//! ponytail: smear, concatemer and off-target products are not modelled; upgrade: more
//! molecule kinds here (MucOneUp's `MoleculeModel`, research 01 §2.8).

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::allele::{Assembled, MapKind, MapRecord};
use crate::library::largest_remainder;
use crate::rng::Stream;

mod bias;
pub use bias::{LengthBias, MAX_SD_DEFAULT, MAX_SD_LIMIT};

/// A chimera junction needs homology: the `K` bases before it occur in both parents.
const K: usize = 12;

/// `stutter = { per_unit, expand_fraction }`: whole-unit PCR slippage of a full product.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stutter {
    /// Slip probability per repeat unit per product, so longer tracts stutter more: a parent
    /// with `n` units in its amplicon puts `1 - (1 - per_unit)^n` of its reads on ±1 products.
    pub per_unit: f64,
    /// Share of slipped products that gain a unit; the rest lose one (contraction-biased).
    #[serde(default = "expand_default")]
    pub expand_fraction: f64,
}

const fn expand_default() -> f64 {
    0.1
}

impl Stutter {
    /// Named presets (`stutter = "pcr"` / `"pcr_free"`).
    ///
    /// `pcr`: `HipSTR` (Willems et al. 2017, Nat Methods 14:590) learns per-locus stutter in PCR
    /// WGS with in-frame stutter probabilities of a few percent; 0.004 per unit gives ~4 % at 10
    /// units and ~8 % at 20, with the contraction-biased default `expand_fraction`
    /// (`HipSTR`: −1 stutter dominates). `pcr_free`: measured on GIAB TR v1.0.1 Tier1 loci where
    /// HG002 equals the reference (pure 2–6 bp STRs of 30–120 bp, 22.8k spanning reads of HG002
    /// `NovaSeq` PCR-free 30x): the MLE of `1 - (1 - p)^n` over per-read whole-unit length errors is
    /// p = 0.0025 with 34 % gains (2-mers 0.0028, 3-mers 0.0016, 4–6-mers 0.0026), so 0.002 and
    /// 0.35. It includes sequencing and alignment whole-unit error, which a simulated library
    /// should reproduce on top of a read simulator that adds almost none (`ReSeq2`: 0.03–0.16 %
    /// ±1 unit).
    #[must_use]
    pub fn preset(name: &str) -> Option<Self> {
        // ponytail: one rate for all motif lengths; upgrade: per-motif-length rates
        match name {
            "pcr" => Some(Self {
                per_unit: 0.004,
                expand_fraction: expand_default(),
            }),
            "pcr_free" => Some(Self {
                per_unit: 0.002,
                expand_fraction: 0.35,
            }),
            _ => None,
        }
    }
}

/// The artefacts of one library (`wgs` and `cas9` libraries carry stutter and length bias only).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Artefacts {
    pub stutter: Option<Stutter>,
    /// Fraction of each parent's reads on a chimera with a template of the same locus; every
    /// chimera differs from both its parents (junctions that rebuild a parent are excluded).
    pub chimera_rate: f64,
    /// Per-read multi-unit length shifts of the clean reads (`bias::LengthBias`).
    pub length_bias: Option<LengthBias>,
}

/// One locus's PCR products: haplotypes, the amplicon `[start, end)` on each, read counts.
#[derive(Debug, Clone, Copy)]
pub struct Products<'a> {
    pub haps: &'a [Assembled],
    pub spans: &'a [(usize, usize)],
    pub counts: &'a [u64],
    /// Segment ids whose units can slip (tandem repeats, not fixed spacers).
    pub repeats: &'a BTreeSet<&'a str>,
}

/// An artefact template, simulated as its own job.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Molecule {
    /// Named `{parent}.stutter_minus`, `{parent}.stutter_plus`, `{parent}.bias_minus{k}`,
    /// `{parent}.bias_plus{k}` or `{parent}.chimera`; its map is
    /// in molecule coordinates, equal to the parent's up to the junction.
    pub asm: Assembled,
    /// The haplotype whose reads it takes (a chimera's 5' parent).
    pub parent: String,
    /// `stutter:-1:{segment}:{index}`, `stutter:+1:{segment}:{index}` (the slipped unit),
    /// `bias:{k:+}:{segment}:{index}` (the first of the `|k|` shifted units) or
    /// `chimera:{partner}:{junction on parent}:{junction on partner}`.
    pub label: String,
    /// The amplicon on `asm`: `[offset, offset + len)`.
    pub offset: usize,
    pub len: usize,
    pub reads: u64,
}

impl Artefacts {
    /// Config problems: every rate in [0, 1], and the length bias's own checks.
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let bias = self.length_bias.map(|b| b.check()).unwrap_or_default();
        let mut rates = vec![("chimera_rate", self.chimera_rate)];
        if let Some(s) = self.stutter {
            rates.extend([
                ("stutter.per_unit", s.per_unit),
                ("stutter.expand_fraction", s.expand_fraction),
            ]);
        }
        rates
            .into_iter()
            .filter(|(_, v)| !(0.0..=1.0).contains(v))
            .map(|(k, v)| format!("{k} must be in [0, 1], got {v}"))
            .chain(bias)
            .collect()
    }

    /// Carve each parent's artefacts out of its PCR count. Per parent `i`, its `counts[i]`
    /// reads split by largest remainder over clean, −1, +1 and chimera products with weights
    /// `(1-p)(1-c)`, `p(1-x)(1-c)`, `p·x·(1-c)`, `c` (`p` the stutter fraction, `x` the
    /// expand fraction, `c` the chimera rate). Returns per parent the clean count and its
    /// artefacts with reads > 0, drawing from the streams `{path}/{parent}/{molecule kind}`.
    /// With `length_bias`, the clean reads then split over its shift bins (`LengthBias::carve`).
    ///
    /// ponytail: one slipped unit per parent and direction, one chimera junction per parent,
    /// one-unit slips only; upgrade: a molecule per drawn unit/junction, multi-unit slips.
    pub fn carve(
        &self,
        prod: &Products<'_>,
        seed: u64,
        path: &str,
    ) -> crate::Result<Vec<(u64, Vec<Molecule>)>> {
        let mut out = Vec::new();
        for (i, (hap, &span)) in prod.haps.iter().zip(prod.spans).enumerate() {
            let units = units_in(hap, span, prod.repeats);
            let (slip, up) = self.stutter.map_or((0.0, 0.0), |t| {
                let n = i32::try_from(units.len()).unwrap_or(i32::MAX);
                (1.0 - (1.0 - t.per_unit).powi(n), t.expand_fraction)
            });
            let chim = self.chimera_rate;
            let weights = [
                (1.0 - slip) * (1.0 - chim),
                slip * (1.0 - up) * (1.0 - chim),
                slip * up * (1.0 - chim),
                chim,
            ];
            let split = largest_remainder(&weights, prod.counts.get(i).copied().unwrap_or(0));
            let rng = |kind: &str| Stream::new(seed, &format!("{path}/{}/{kind}", hap.name));
            let (mut clean, mut mols) = (split[0], Vec::new());
            for (kind, sign, reads) in [
                ("stutter_minus", -1, split[1]),
                ("stutter_plus", 1, split[2]),
            ] {
                if reads > 0 {
                    let unit = units[pick(&mut rng(kind), units.len())];
                    let m = Molecule {
                        reads,
                        ..slipped(
                            hap,
                            span,
                            std::slice::from_ref(&unit),
                            sign,
                            ("stutter", ""),
                        )
                    };
                    // A one-unit amplicon cannot lose its unit: those reads stay clean (#74).
                    if m.len == 0 {
                        clean += reads;
                    } else {
                        mols.push(m);
                    }
                }
            }
            if split[3] > 0 {
                mols.push(chimera(prod, i, split[3], &mut rng("chimera"))?);
            }
            if let Some(b) = self.length_bias {
                let (kept, shifted) = b.carve(hap, span, &units, clean, &rng);
                clean = kept;
                mols.extend(shifted);
            }
            out.push((clean, mols));
        }
        Ok(out)
    }
}

/// A unit's map record, segment and 1-based index.
type Unit<'a> = (&'a MapRecord, &'a str, u32);

/// The units of `repeats` segments that lie inside `span` of `hap`, in map order.
fn units_in<'a>(
    hap: &'a Assembled,
    span: (usize, usize),
    repeats: &BTreeSet<&str>,
) -> Vec<Unit<'a>> {
    hap.map
        .iter()
        .filter_map(|r| match &r.kind {
            MapKind::Unit { segment, index, .. } if repeats.contains(segment.as_str()) => {
                Some((r, segment.as_str(), *index))
            }
            MapKind::Unit { .. } | MapKind::Flank { .. } => None,
        })
        .filter(|(r, ..)| r.hap_start >= span.0 as u64 && r.hap_end <= span.1 as u64)
        .collect()
}

/// `hap` with the adjacent `units` (non-empty) deleted (`sign` < 0) or duplicated, as the molecule
/// `{hap}.{tag}_minus{count}` / `{hap}.{tag}_plus{count}` labelled `{tag}:{sign:+}:{segment}:{index}`
/// of the first unit, with no reads yet.
fn slipped(
    hap: &Assembled,
    (start, end): (usize, usize),
    units: &[Unit<'_>],
    sign: i64,
    (tag, count): (&str, &str),
) -> Molecule {
    let (first, segment, index) = units[0];
    let (from, to) = (first.hap_start, units[units.len() - 1].0.hap_end);
    let ulen = usize::try_from(to - from).unwrap_or(0);
    let (asm, len, dir) = if sign < 0 {
        (splice(hap, from, hap, to), end - start - ulen, "minus")
    } else {
        (splice(hap, to, hap, from), end - start + ulen, "plus")
    };
    Molecule {
        asm: Assembled {
            name: format!("{}.{tag}_{dir}{count}", hap.name),
            ..asm
        },
        parent: hap.name.clone(),
        label: format!("{tag}:{sign:+}:{segment}:{index}"),
        offset: start,
        len,
        reads: 0,
    }
}

/// Uniform index in `[0, n)`, `n > 0`.
fn pick(rng: &mut Stream, n: usize) -> usize {
    usize::try_from(rng.below(n as u64)).unwrap_or(0)
}

/// Parent `i`'s chimera: its prefix up to a junction, then a partner's suffix from a position
/// whose `K` preceding bases match the parent's (case-insensitive). The partner is another
/// template of the locus drawn by read count, or the parent itself when it is the only one.
/// Junctions whose product equals either parent (a switch inside shared flanks, or the identity
/// junction of a lone template) are excluded, so every chimera differs from both parents. The
/// junction is uniform over the matching parent positions, then over the partner's occurrences;
/// both sides keep at least `K` bases of their amplicon.
fn chimera(prod: &Products<'_>, i: usize, reads: u64, rng: &mut Stream) -> crate::Result<Molecule> {
    #[expect(clippy::cast_precision_loss, reason = "read counts are far below 2^53")]
    let weights: Vec<f64> = (prod.counts.iter().enumerate())
        .map(|(k, &n)| if k == i { 0.0 } else { n as f64 })
        .collect();
    let partner = rng.categorical(&weights).unwrap_or(i);
    let (first, second) = (&prod.haps[i], &prod.haps[partner]);
    let ((start1, end1), (start2, end2)) = (prod.spans[i], prod.spans[partner]);
    let amp1 = first.sequence[start1..end1].to_ascii_uppercase();
    let amp2 = second.sequence[start2..end2].to_ascii_uppercase();
    let mut index: BTreeMap<&[u8], Vec<usize>> = BTreeMap::new();
    for q in K..=amp2.len().saturating_sub(K) {
        index.entry(&amp2[q - K..q]).or_default().push(q);
    }
    // amp1[..q] + amp2[h..] is amp2 iff q == h <= shared prefix, amp1 iff the kept suffixes
    // have one length <= shared suffix (both hold for h == q on a lone template).
    let pre = amp1.iter().zip(&amp2).take_while(|(a, b)| a == b).count();
    let suf = (amp1.iter().rev().zip(amp2.iter().rev()))
        .take_while(|(a, b)| a == b)
        .count();
    let (n1, n2) = (amp1.len(), amp2.len());
    let parent_copy =
        move |q: usize, h: usize| (q == h && q <= pre) || (n1 - q == n2 - h && n1 - q <= suf);
    let hits_at = |q: usize| {
        let all = index.get(&amp1[q - K..q]).map_or(&[][..], Vec::as_slice);
        all.iter().copied().filter(move |&h| !parent_copy(q, h))
    };
    let cands: Vec<usize> = (K..=amp1.len().saturating_sub(K))
        .filter(|&q| hits_at(q).next().is_some())
        .collect();
    if cands.is_empty() {
        return Err(crate::Error::Amplicon {
            assay: first.name.clone(),
            reason: format!(
                "chimera with {}: no shared {K}-mer for a junction that changes the product",
                second.name
            ),
        });
    }
    let q1 = cands[pick(rng, cands.len())];
    let hits: Vec<usize> = hits_at(q1).collect();
    let q2 = hits[pick(rng, hits.len())];
    let (j1, j2) = (start1 + q1, start2 + q2);
    Ok(Molecule {
        asm: Assembled {
            name: format!("{}.chimera", first.name),
            ..splice(first, j1 as u64, second, j2 as u64)
        },
        parent: first.name.clone(),
        label: format!("chimera:{}:{j1}:{j2}", second.name),
        offset: start1,
        len: q1 + (end2 - j2),
        reads,
    })
}

/// `a[..cut_a]` then `b[cut_b..]` (named as `a`), both maps clipped at the cut, `b`'s shifted on.
fn splice(a: &Assembled, cut_a: u64, b: &Assembled, cut_b: u64) -> Assembled {
    let mut map: Vec<MapRecord> = a
        .map
        .iter()
        .take_while(|r| r.hap_start < cut_a)
        .map(|r| MapRecord {
            hap_end: r.hap_end.min(cut_a),
            ..r.clone()
        })
        .collect();
    let first = b.map.partition_point(|r| r.hap_end <= cut_b);
    for r in &b.map[first..] {
        let start = r.hap_start.max(cut_b);
        let mut kind = r.kind.clone();
        if let MapKind::Flank { ref_start0 } = &mut kind {
            *ref_start0 += start - r.hap_start;
        }
        map.push(MapRecord {
            hap_start: start - cut_b + cut_a,
            hap_end: r.hap_end - cut_b + cut_a,
            kind,
        });
    }
    let at = |s: &[u8], v: u64| usize::try_from(v).map_or(s.len(), |v| v.min(s.len()));
    let sequence = [
        &a.sequence[..at(&a.sequence, cut_a)],
        &b.sequence[at(&b.sequence, cut_b)..],
    ]
    .concat();
    Assembled {
        name: a.name.clone(),
        sequence,
        map,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// flank [0,20) + `n` units "CAG" of segment `rep` + flank [20,40) of reference sequence.
    pub(super) fn hap(name: &str, n: u64) -> Assembled {
        hap_in(name, n, b"GATTACAGATTACATTGACC", b"TTGCAATCGGATCCAGTTAC")
    }

    /// `left` flank + `n` units "CAG" + `right` flank, the flanks at reference 100 and on.
    fn hap_in(name: &str, n: u64, left: &[u8], right: &[u8]) -> Assembled {
        let (l, r) = (left.len() as u64, right.len() as u64);
        let mut map = vec![MapRecord {
            hap_start: 0,
            hap_end: l,
            kind: MapKind::Flank { ref_start0: 100 },
        }];
        for k in 0..n {
            map.push(MapRecord {
                hap_start: l + 3 * k,
                hap_end: l + 3 + 3 * k,
                kind: MapKind::Unit {
                    segment: "rep".into(),
                    index: u32::try_from(k + 1).unwrap_or(0),
                    symbol: "CAG".into(),
                    variant: None,
                },
            });
        }
        let end = l + 3 * n;
        map.push(MapRecord {
            hap_start: end,
            hap_end: end + r,
            kind: MapKind::Flank {
                ref_start0: 100 + l,
            },
        });
        let units = b"CAG".repeat(usize::try_from(n).unwrap_or(0));
        Assembled {
            name: name.into(),
            sequence: [left, &units, right].concat(),
            map,
        }
    }

    fn gap_free(a: &Assembled) {
        assert_eq!(a.map.first().map(|r| r.hap_start), Some(0));
        assert!(a.map.windows(2).all(|w| w[0].hap_end == w[1].hap_start));
        assert_eq!(
            a.map.last().map(|r| r.hap_end),
            Some(a.sequence.len() as u64)
        );
    }

    #[test]
    fn stutter_moves_exactly_one_unit_and_counts_sum() {
        let haps = [hap("h1", 10), hap("h2", 20)];
        let spans: Vec<(usize, usize)> = haps.iter().map(|h| (2, h.sequence.len() - 2)).collect();
        let p = Products {
            haps: &haps,
            spans: &spans,
            counts: &[1000, 999],
            repeats: &BTreeSet::from(["rep"]),
        };
        let art = Artefacts {
            stutter: Some(Stutter {
                per_unit: 0.01,
                expand_fraction: 0.2,
            }),
            chimera_rate: 0.0,
            length_bias: None,
        };
        let out = art.carve(&p, 7, "artefact/0").unwrap();
        assert_eq!(out, art.carve(&p, 7, "artefact/0").unwrap());
        for ((clean, mols), (h, &total)) in out.iter().zip(haps.iter().zip(p.counts)) {
            assert_eq!(clean + mols.iter().map(|m| m.reads).sum::<u64>(), total);
            assert_eq!(mols.len(), 2, "{mols:?}");
            let (minus, plus) = (&mols[0], &mols[1]);
            // Contraction-biased: about 4x as many −1 as +1 reads.
            assert!(
                minus.reads > 3 * plus.reads,
                "{} {}",
                minus.reads,
                plus.reads
            );
            let parent = &h.sequence[2..h.sequence.len() - 2];
            for (m, d) in [(minus, -3_isize), (plus, 3)] {
                gap_free(&m.asm);
                assert_eq!(m.parent, h.name);
                let amp = &m.asm.sequence[m.offset..m.offset + m.len];
                assert_eq!(Some(amp.len()), parent.len().checked_add_signed(d));
                assert!(
                    amp.starts_with(&parent[..18]) && amp.ends_with(&parent[parent.len() - 18..])
                );
                assert!(m.label.starts_with(if d < 0 {
                    "stutter:-1:rep:"
                } else {
                    "stutter:+1:rep:"
                }));
            }
        }
        // h2 has twice the units, so a larger stutter share: 1-(0.99)^20 vs 1-(0.99)^10.
        let share = |k: usize| out[k].1.iter().map(|m| m.reads).sum::<u64>();
        assert!(share(1) > share(0));
    }

    #[test]
    fn chimera_joins_parents_at_shared_homology() {
        let haps = [hap("h1", 4), hap("h2", 30)];
        let spans: Vec<(usize, usize)> = haps.iter().map(|h| (0, h.sequence.len())).collect();
        let p = Products {
            haps: &haps,
            spans: &spans,
            counts: &[500, 500],
            repeats: &BTreeSet::new(),
        };
        let art = Artefacts {
            stutter: None,
            chimera_rate: 0.1,
            length_bias: None,
        };
        let out = art.carve(&p, 3, "a").unwrap();
        for (i, (clean, mols)) in out.iter().enumerate() {
            assert_eq!((*clean, mols.len(), mols[0].reads), (450, 1, 50));
            let m = &mols[0];
            gap_free(&m.asm);
            let f: Vec<&str> = m.label.split(':').collect();
            let (ja, jb): (usize, usize) = (f[2].parse().unwrap(), f[3].parse().unwrap());
            let partner = haps.iter().find(|h| h.name == f[1]).unwrap();
            let want = [&haps[i].sequence[..ja], &partner.sequence[jb..]].concat();
            assert_eq!(m.asm.sequence, want);
            assert_eq!(haps[i].sequence[ja - K..ja], partner.sequence[jb - K..jb]);
            assert_eq!(m.len, m.asm.sequence.len());
            // The right flank keeps its reference coordinate.
            let last = m.asm.map.last().unwrap();
            assert_eq!(
                last.kind,
                MapKind::Flank {
                    ref_start0: 120 + 20 - (last.hap_end - last.hap_start)
                }
            );
        }
        let none = Artefacts {
            stutter: None,
            chimera_rate: 0.0,
            length_bias: None,
        };
        let plain = none.carve(&p, 3, "a").unwrap();
        assert!(plain.iter().all(|(c, m)| *c == 500 && m.is_empty()));
        // The partner is the other template; a lone template switches within its own repeat.
        assert!(out[0].1[0].label.starts_with("chimera:h2:"));
        let lone = Products {
            haps: &haps[1..],
            spans: &spans[1..],
            counts: &[100],
            repeats: &BTreeSet::new(),
        };
        let m = &art.carve(&lone, 3, "a").unwrap()[0].1[0];
        assert!(m.label.starts_with("chimera:h2:"));
        assert_ne!(m.len, haps[1].sequence.len());
        assert_eq!(
            m.len.abs_diff(haps[1].sequence.len()) % 3,
            0,
            "whole units: {}",
            m.label
        );
    }

    #[test]
    fn chimeras_differ_from_both_parents() {
        // Issue #72: 10/30 units between identical 200 bp flanks.
        let mut x = 7_u64;
        let mut flank = || -> Vec<u8> {
            (0..200)
                .map(|_| {
                    x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                    b"ACGT"[usize::try_from(x >> 62).unwrap_or(0)]
                })
                .collect()
        };
        let (left, right) = (flank(), flank());
        let haps = [
            hap_in("h1", 10, &left, &right),
            hap_in("h2", 30, &left, &right),
        ];
        let spans: Vec<(usize, usize)> = haps.iter().map(|h| (0, h.sequence.len())).collect();
        let p = Products {
            haps: &haps,
            spans: &spans,
            counts: &[100, 100],
            repeats: &BTreeSet::new(),
        };
        let art = Artefacts {
            stutter: None,
            chimera_rate: 0.5,
            length_bias: None,
        };
        let (mut same, mut total) = (0, 0);
        for seed in 0..400 {
            for (_, mols) in art.carve(&p, seed, "a").unwrap() {
                total += 1;
                same += usize::from(haps.iter().any(|h| h.sequence == mols[0].asm.sequence));
            }
        }
        assert_eq!(same, 0, "{same}/{total} chimeras equal a parent");
    }

    #[test]
    fn empty_slip_reads_stay_clean() {
        // One unit and no flanks (wgs, flank_bp = 0): a −1 slip would be an empty molecule.
        let haps = [hap_in("h", 1, b"", b"")];
        let p = Products {
            haps: &haps,
            spans: &[(0, 3)],
            counts: &[100],
            repeats: &BTreeSet::from(["rep"]),
        };
        let art = Artefacts {
            stutter: Some(Stutter {
                per_unit: 1.0,
                expand_fraction: 0.0,
            }),
            chimera_rate: 0.0,
            length_bias: None,
        };
        assert_eq!(art.carve(&p, 1, "a").unwrap(), vec![(100, vec![])]);
    }

    #[test]
    fn rates_are_checked() {
        let bad = Artefacts {
            stutter: Some(Stutter {
                per_unit: -0.1,
                expand_fraction: f64::NAN,
            }),
            chimera_rate: 1.5,
            length_bias: None,
        };
        assert_eq!(bad.check().len(), 3, "{:?}", bad.check());
        let ok = Artefacts {
            stutter: Some(Stutter {
                per_unit: 0.0,
                expand_fraction: 1.0,
            }),
            chimera_rate: 0.0,
            length_bias: None,
        };
        assert_eq!(ok.check(), Vec::<String>::new());
    }
}
