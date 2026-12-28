//! Per-read multi-unit repeat-length bias (issue #222): a library-level stress option.
//!
//! A parent with `n` counted repeat units in its span spreads its clean reads over whole-unit
//! shifts `k ~ Normal(mean_per_unit·n, sd_per_unit·n)`, discretised to the integers within
//! `max_sd` standard deviations. Each `k ≠ 0` becomes one molecule with `|k|` adjacent units
//! deleted (`k < 0`) or duplicated (`k > 0`).
//!
//! ponytail: chosen, not fitted (an ONT-like stress is `mean_per_unit = -0.002, sd_per_unit =
//! 0.004`); upgrade: fit `mean_per_unit` / `sd_per_unit` to pooled real long-read spanning-read
//! length spreads at reference-equal loci, as the `pcr_free` stutter preset was.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::{Molecule, Unit, pick, slipped};
use crate::allele::Assembled;
use crate::library::largest_remainder;
use crate::rng::Stream;

/// Default `max_sd`: the shift window is `μ ± 4σ`. Chosen, not fitted: it keeps all but ~6e-5 of
/// the normal's mass and bounds the molecule count per parent at `8σ + 1`.
pub const MAX_SD_DEFAULT: f64 = 4.0;

/// Upper bound of `max_sd`: `exp(-x²/2)` underflows to 0 in f64 beyond about 38.6, so a wider
/// window only adds zero-weight bins (and memory).
pub const MAX_SD_LIMIT: f64 = 38.0;

const fn max_sd_default() -> f64 {
    MAX_SD_DEFAULT
}

/// `length_bias = { mean_per_unit, sd_per_unit, max_sd }`: per-read whole-unit length shifts.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LengthBias {
    /// Mean shift per counted repeat unit (negative contracts), in [-1, 1].
    pub mean_per_unit: f64,
    /// Standard deviation of the shift per counted repeat unit, in [0, 1].
    pub sd_per_unit: f64,
    /// Half-width of the discretised window in standard deviations, in (0, `MAX_SD_LIMIT`].
    #[serde(default = "max_sd_default")]
    pub max_sd: f64,
}

impl LengthBias {
    /// Config problems: finite values, `mean_per_unit` in [-1, 1] and `sd_per_unit` in [0, 1]
    /// (a shift is at most the tract), `max_sd` in (0, `MAX_SD_LIMIT`].
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let mut out = Vec::new();
        if !(-1.0..=1.0).contains(&self.mean_per_unit) {
            out.push(format!(
                "length_bias.mean_per_unit must be in [-1, 1], got {}",
                self.mean_per_unit
            ));
        }
        if !(0.0..=1.0).contains(&self.sd_per_unit) {
            out.push(format!(
                "length_bias.sd_per_unit must be in [0, 1], got {}",
                self.sd_per_unit
            ));
        }
        if !(self.max_sd > 0.0 && self.max_sd <= MAX_SD_LIMIT) {
            out.push(format!(
                "length_bias.max_sd must be in (0, {MAX_SD_LIMIT}], got {}",
                self.max_sd
            ));
        }
        out
    }

    /// Split `reads` clean reads of `hap` over shift bins; returns the reads left clean and one
    /// molecule per non-zero bin, its start unit drawn from `rng("bias{k}")`
    /// (`{path}/{hap}/bias{k}`). Deletions
    /// keep at least one unit (`|k| ≤ n − 1`) and every shift is at most the longest run of
    /// adjacent units; a clamped bin's reads join the bin at the limit (clamped to 0: clean).
    #[expect(
        clippy::too_many_arguments,
        reason = "the parent, its span and units, its clean reads and its stream namer"
    )]
    pub(super) fn carve(
        &self,
        hap: &Assembled,
        span: (usize, usize),
        units: &[Unit<'_>],
        reads: u64,
        rng: &dyn Fn(&str) -> Stream,
    ) -> (u64, Vec<Molecule>) {
        let n = units.len();
        #[expect(clippy::cast_precision_loss, reason = "unit counts are far below 2^53")]
        let nf = n as f64;
        let (mu, sigma) = (self.mean_per_unit * nf, self.sd_per_unit * nf);
        let (lo, hi) = (
            (mu - self.max_sd * sigma).ceil(),
            (mu + self.max_sd * sigma).floor(),
        );
        #[expect(
            clippy::cast_possible_truncation,
            reason = "|k| <= (1 + MAX_SD_LIMIT)·n, far inside i64"
        )]
        let ks: Vec<i64> = if sigma > 0.0 && lo <= hi {
            (lo as i64..=hi as i64).collect()
        } else {
            // σ = 0 (or a window between two integers): every read at the nearest integer.
            vec![mu.round() as i64]
        };
        #[expect(clippy::cast_precision_loss, reason = "|k| is far below 2^53")]
        let weights: Vec<f64> = (ks.iter())
            .map(|&k| {
                if sigma > 0.0 {
                    (-0.5 * ((k as f64 - mu) / sigma).powi(2)).exp()
                } else {
                    1.0
                }
            })
            .collect();
        let run = longest_run(units);
        let mut bins: BTreeMap<i64, u64> = BTreeMap::new();
        for (k, r) in ks.into_iter().zip(largest_remainder(&weights, reads)) {
            let limit = if k < 0 {
                run.min(n.saturating_sub(1))
            } else {
                run
            };
            let w = usize::try_from(k.unsigned_abs()).map_or(limit, |w| w.min(limit));
            *bins
                .entry(k.signum() * i64::try_from(w).unwrap_or(0))
                .or_default() += r;
        }
        let clean = bins.remove(&0).unwrap_or(0);
        let mols = (bins.into_iter().filter(|&(_, r)| r > 0))
            .map(|(k, r)| {
                let w = usize::try_from(k.unsigned_abs()).unwrap_or(0);
                let starts: Vec<usize> = (0..=n - w)
                    .filter(|&s| adjacent(&units[s..s + w]))
                    .collect();
                let s = starts[pick(&mut rng(&format!("bias{k}")), starts.len())];
                Molecule {
                    reads: r,
                    ..slipped(hap, span, &units[s..s + w], k, ("bias", &w.to_string()))
                }
            })
            .collect();
        (clean, mols)
    }
}

/// Every unit is in the same segment and ends where the next one starts.
fn adjacent(units: &[Unit<'_>]) -> bool {
    units
        .windows(2)
        .all(|p| p[0].1 == p[1].1 && p[0].0.hap_end == p[1].0.hap_start)
}

/// Length of the longest run of adjacent units.
fn longest_run(units: &[Unit<'_>]) -> usize {
    let (mut best, mut cur) = (0, 0);
    for (i, _) in units.iter().enumerate() {
        cur = if i > 0 && adjacent(&units[i - 1..=i]) {
            cur + 1
        } else {
            1
        };
        best = best.max(cur);
    }
    best
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::super::tests::hap;
    use super::super::{Artefacts, Products};
    use super::*;

    fn bias(mean_per_unit: f64, sd_per_unit: f64) -> Artefacts {
        Artefacts {
            stutter: None,
            chimera_rate: 0.0,
            length_bias: Some(LengthBias {
                mean_per_unit,
                sd_per_unit,
                max_sd: MAX_SD_DEFAULT,
            }),
        }
    }

    /// Read-weighted mean amplicon length of a carve over `haps` with full spans.
    #[expect(clippy::cast_precision_loss, reason = "small test counts")]
    fn mean_len(art: &Artefacts, haps: &[Assembled], counts: &[u64]) -> f64 {
        let spans: Vec<(usize, usize)> = haps.iter().map(|h| (0, h.sequence.len())).collect();
        let p = Products {
            haps,
            spans: &spans,
            counts,
            repeats: &BTreeSet::from(["rep"]),
        };
        let out = art.carve(&p, 5, "a").unwrap();
        let (mut sum, mut total) = (0.0, 0);
        for ((clean, mols), h) in out.iter().zip(haps) {
            sum += (*clean * h.sequence.len() as u64) as f64;
            total += clean;
            for m in mols {
                sum += (m.reads * m.len as u64) as f64;
                total += m.reads;
            }
        }
        sum / total as f64
    }

    #[test]
    fn bins_sum_and_shift_whole_units() {
        let haps = [hap("h1", 100), hap("h2", 200)];
        let spans: Vec<(usize, usize)> = haps.iter().map(|h| (0, h.sequence.len())).collect();
        let p = Products {
            haps: &haps,
            spans: &spans,
            counts: &[10_000, 9_999],
            repeats: &BTreeSet::from(["rep"]),
        };
        let art = bias(-0.01, 0.02);
        let out = art.carve(&p, 7, "a").unwrap();
        assert_eq!(out, art.carve(&p, 7, "a").unwrap());
        for ((clean, mols), (h, &total)) in out.iter().zip(haps.iter().zip(p.counts)) {
            assert_eq!(clean + mols.iter().map(|m| m.reads).sum::<u64>(), total);
            assert!(mols.len() > 4, "{}", mols.len());
            for m in mols {
                let f: Vec<&str> = m.label.split(':').collect();
                let k: i64 = f[1].parse().unwrap();
                assert_ne!(k, 0);
                assert_eq!((f[0], f[2]), ("bias", "rep"));
                let d = isize::try_from(3 * k).unwrap();
                assert_eq!(Some(m.len), h.sequence.len().checked_add_signed(d));
                assert_eq!(m.asm.sequence.len(), m.len);
                let kind = if k < 0 { "minus" } else { "plus" };
                assert_eq!(m.asm.name, format!("{}.bias_{kind}{}", h.name, k.abs()));
                assert_eq!(m.parent, h.name);
            }
        }
    }

    #[test]
    fn zero_spread_keeps_reads_clean_and_negative_mean_shortens() {
        let haps = [hap("h1", 50), hap("h2", 120)];
        let spans: Vec<(usize, usize)> = haps.iter().map(|h| (0, h.sequence.len())).collect();
        let p = Products {
            haps: &haps,
            spans: &spans,
            counts: &[300, 300],
            repeats: &BTreeSet::from(["rep"]),
        };
        let none = bias(0.0, 0.0).carve(&p, 1, "a").unwrap();
        assert!(
            none.iter().all(|(c, m)| *c == 300 && m.is_empty()),
            "{none:?}"
        );
        let plain = mean_len(&bias(0.0, 0.0), &haps, &[300, 300]);
        let short = mean_len(&bias(-0.1, 0.01), &haps, &[300, 300]);
        // −10 % of 50 and 120 units: about 8.5 units (25 bp) shorter on average.
        assert!(plain - short > 20.0, "{plain} -> {short}");
    }

    #[test]
    fn deletions_keep_a_unit() {
        let haps = [hap("h", 5)];
        let p = Products {
            haps: &haps,
            spans: &[(0, haps[0].sequence.len())],
            counts: &[100],
            repeats: &BTreeSet::from(["rep"]),
        };
        let (clean, mols) = bias(-1.0, 0.0).carve(&p, 1, "a").unwrap().remove(0);
        assert_eq!((clean, mols.len(), mols[0].reads), (0, 1, 100));
        assert!(
            mols[0].label.starts_with("bias:-4:rep:"),
            "{}",
            mols[0].label
        );
        // A one-unit tract cannot lose its unit: the reads stay clean.
        let one = [hap("h", 1)];
        let p1 = Products {
            haps: &one,
            spans: &[(0, one[0].sequence.len())],
            ..p
        };
        assert_eq!(
            bias(-1.0, 0.0).carve(&p1, 1, "a").unwrap(),
            vec![(100, vec![])]
        );
    }

    #[test]
    fn params_are_checked() {
        let bad = LengthBias {
            mean_per_unit: f64::NAN,
            sd_per_unit: -0.1,
            max_sd: 0.0,
        };
        assert_eq!(bad.check().len(), 3, "{:?}", bad.check());
        let inf = LengthBias {
            mean_per_unit: 2.0,
            sd_per_unit: f64::INFINITY,
            max_sd: f64::NAN,
        };
        assert_eq!(inf.check().len(), 3, "{:?}", inf.check());
        assert_eq!(bias(-0.002, 0.004).check(), Vec::<String>::new());
    }

    #[test]
    fn length_bias_does_not_straddle_adjacent_repeat_segments() {
        use crate::allele::{MapKind, MapRecord};
        let mut map = Vec::new();
        let mut seq = Vec::new();
        for i in 0..3u32 {
            let s = seq.len() as u64;
            seq.extend_from_slice(b"CAGG");
            map.push(MapRecord {
                hap_start: s,
                hap_end: s + 4,
                kind: MapKind::Unit {
                    segment: "s1".into(),
                    index: i + 1,
                    symbol: "CAGG".into(),
                    variant: None,
                },
            });
        }
        for i in 0..3u32 {
            let s = seq.len() as u64;
            seq.extend_from_slice(b"CAGA");
            map.push(MapRecord {
                hap_start: s,
                hap_end: s + 4,
                kind: MapKind::Unit {
                    segment: "s2".into(),
                    index: i + 1,
                    symbol: "CAGA".into(),
                    variant: None,
                },
            });
        }
        let h = Assembled {
            name: "h".into(),
            sequence: seq,
            map,
        };
        let p = Products {
            haps: &[h],
            spans: &[(0, 24)],
            counts: &[100],
            repeats: &BTreeSet::from(["s1", "s2"]),
        };
        // Mean shift -5 on 6 units would try a 5-unit window straddling s1+s2 unless clamped to 3.
        let (_, mols) = bias(-1.0, 0.0).carve(&p, 1, "a").unwrap().remove(0);
        assert_eq!(mols.len(), 1);
        assert!(
            mols[0].label.starts_with("bias:-3:"),
            "must not straddle segments: {}",
            mols[0].label
        );
    }
}
