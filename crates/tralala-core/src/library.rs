//! Library preparation: how many reads each haplotype component gets.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::allele::{Assembled, MapKind};
use crate::cas9::MoleculeLength;
use crate::pack::PcrParams;
use crate::rng::Stream;

/// WGS: per-component coverage = `total_coverage / copies × fraction`.
#[must_use]
pub fn wgs_coverages(total_coverage: f64, copies: u32, fractions: &[f64]) -> Vec<f64> {
    if copies == 0 {
        return vec![0.0; fractions.len()];
    }
    fractions
        .iter()
        .map(|f| total_coverage / f64::from(copies) * f)
        .collect()
}

/// Start positions of `needle` in `hay`, ignoring ASCII case (reference FASTA may be soft-masked).
pub(crate) fn matches(hay: &[u8], needle: &[u8]) -> Vec<usize> {
    if needle.is_empty() || needle.len() > hay.len() {
        return Vec::new();
    }
    hay.windows(needle.len())
        .enumerate()
        .filter(|(_, w)| w.eq_ignore_ascii_case(needle))
        .map(|(i, _)| i)
        .collect()
}

/// Locate an amplicon: the unique forward-primer match and the reverse-complemented
/// reverse-primer match, unique on the whole sequence and downstream of the forward primer. Returns `[start, end)` including both primers.
pub fn find_amplicon(
    sequence: &[u8],
    forward: &str,
    reverse: &str,
    assay: &str,
) -> crate::Result<(usize, usize)> {
    let err = |reason: String| crate::Error::Amplicon {
        assay: assay.to_owned(),
        reason,
    };
    let fwd = matches(sequence, forward.as_bytes());
    let [start] = fwd[..] else {
        return Err(err(format!(
            "forward primer matches {} times, need exactly 1",
            fwd.len()
        )));
    };
    let rc = crate::allele::revcomp(reverse.as_bytes()).map_err(|e| err(e.to_string()))?;
    // Unique on the whole sequence, as MucOneUp requires: a second site upstream would also prime.
    let rev = matches(sequence, &rc);
    let [rstart] = rev[..] else {
        return Err(err(format!(
            "reverse primer matches {} times, need exactly 1",
            rev.len()
        )));
    };
    if rstart < start + forward.len() {
        return Err(err(format!(
            "reverse primer at {rstart} is not downstream of the forward primer at {start}"
        )));
    }
    Ok((start, rstart + rc.len()))
}

/// Deterministic PCR split: `weight_i = fraction_i · (1 + E(len_i))^cycles` with
/// `E(L) = e_max·exp(−alpha·L)`; counts by largest remainder so they sum to `total` exactly.
/// All-zero weights give all-zero counts.
#[must_use]
pub fn pcr_counts(
    lengths: &[usize],
    fractions: &[f64],
    total: u64,
    params: &PcrParams,
) -> Vec<u64> {
    largest_remainder(&pcr_weights(lengths, fractions, params), total)
}

/// The unnormalised PCR weights behind [`pcr_counts`], relative to the fastest-growing product.
#[must_use]
pub fn pcr_weights(lengths: &[usize], fractions: &[f64], params: &PcrParams) -> Vec<f64> {
    #[expect(
        clippy::cast_precision_loss,
        reason = "amplicon lengths are far below 2^53"
    )]
    let log_growth: Vec<f64> = lengths
        .iter()
        .map(|&l| {
            f64::from(params.cycles) * (params.e_max * (-params.alpha * l as f64).exp()).ln_1p()
        })
        .collect();
    // Work relative to the largest growth so many cycles cannot overflow.
    let top = log_growth.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    fractions
        .iter()
        .zip(&log_growth)
        .map(|(f, g)| f * (g - top).exp())
        .collect()
}

/// Post-PCR size selection (beads or gel): products shorter than `min_bp` keep `below` of
/// their weight. Renormalisation happens in [`largest_remainder`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SizeSelect {
    pub min_bp: usize,
    pub below: f64,
}

impl SizeSelect {
    /// Problems: `min_bp` > 0 and `below` in (0, 1] (0 could leave a locus with no product).
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let mut p = Vec::new();
        if self.min_bp == 0 {
            p.push("size_select: min_bp must be > 0".into());
        }
        if !(self.below > 0.0 && self.below <= 1.0) {
            p.push(format!(
                "size_select: below {} must be in (0, 1]",
                self.below
            ));
        }
        p
    }

    /// Scale the weight of every product shorter than `min_bp` by `below`.
    pub fn apply(&self, lengths: &[usize], weights: &mut [f64]) {
        for (w, &l) in weights.iter_mut().zip(lengths) {
            if l < self.min_bp {
                *w *= self.below;
            }
        }
    }
}

/// Split `total` proportionally to non-negative `weights`, by largest remainder so the counts
/// sum to `total` exactly (ties to the lower index). All-zero or NaN weights give all zeros.
#[must_use]
pub fn largest_remainder(weights: &[f64], total: u64) -> Vec<u64> {
    let sum: f64 = weights.iter().sum();
    if sum.is_nan() || sum <= 0.0 {
        return vec![0; weights.len()];
    }
    #[expect(clippy::cast_precision_loss, reason = "read totals are far below 2^53")]
    let exact: Vec<f64> = weights.iter().map(|x| total as f64 * x / sum).collect();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "0 <= floor(x) <= total"
    )]
    let mut counts: Vec<u64> = exact.iter().map(|x| x.floor() as u64).collect();
    let mut order: Vec<usize> = (0..weights.len()).collect();
    // Largest remainder first; ties go to the lower index (stable sort).
    order.sort_by(|&a, &b| (exact[b] - exact[b].floor()).total_cmp(&(exact[a] - exact[a].floor())));
    let short = total.saturating_sub(counts.iter().sum());
    for &i in order
        .iter()
        .cycle()
        .take(usize::try_from(short).unwrap_or(usize::MAX))
    {
        counts[i] += 1;
    }
    counts
}

/// Named GC curves (`gc = "pcr"` / `"pcr_free"`), clamped at the ends like any `gc` curve.
///
/// `ExpansionHunter` (Dolzhenko et al. 2017, Genome Res 27:1895): a 100 % GC CGG repeat was
/// assessable in only 1 of 12 PCR-amplified WGS samples while a 67 % GC CAG repeat was
/// unaffected, and PCR-free samples covered the CGG repeat. So `pcr` keeps weight 1 up to GC 0.7 and drops steeply to 0.1 at 0.9
/// and 0.05 at 1.0; `pcr_free` falls mildly to 0.5 at GC 1.0 (a guess: covered, not quantified).
#[must_use]
pub fn gc_preset(name: &str) -> Option<&'static [[f64; 2]]> {
    // ponytail: provisional, fit on twin data (#59); upgrade: fitted presets
    match name {
        "pcr" => Some(&[[0.7, 1.0], [0.9, 0.1], [1.0, 0.05]]),
        "pcr_free" => Some(&[[0.7, 1.0], [1.0, 0.5]]),
        _ => None,
    }
}

/// Capture + GC read thinning of a WGS library. Weights are relative to a nominal 1.0: the
/// adapter simulates `coverage × max_weight()` and each template is kept with probability
/// `weight / max_weight()`, so a part of weight 1 keeps the library coverage.
#[derive(Debug, Clone, Copy)]
pub struct Thinning<'a> {
    /// Segment id or `flank` → weight; unlisted parts weigh 1.
    pub capture: &'a BTreeMap<String, f64>,
    /// `[gc_fraction, weight]` points, strictly increasing in GC; empty = no GC effect.
    pub gc: &'a [[f64; 2]],
    /// Hybrid capture: off-target templates kept at `off_target` (`crate::capture`).
    pub probes: Option<&'a crate::capture::Probes>,
}

impl Thinning<'_> {
    /// Config problems: weights finite and >= 0, GC points strictly increasing in [0, 1],
    /// capture keys `flank` or a segment id of the run's packs.
    #[must_use]
    pub fn check(&self, segments: &BTreeSet<&str>) -> Vec<String> {
        let bad_w = |w: f64| !(w.is_finite() && w >= 0.0);
        let mut p = Vec::new();
        for (k, &w) in self.capture {
            if bad_w(w) {
                p.push(format!("capture.{k}: weight must be finite and >= 0"));
            }
            if k != "flank" && !segments.contains(k.as_str()) {
                p.push(format!(
                    "capture.{k}: not `flank` or a segment id of the run's packs"
                ));
            }
        }
        for (i, &[x, w]) in self.gc.iter().enumerate() {
            if bad_w(w) {
                p.push(format!("gc[{i}]: weight must be finite and >= 0"));
            }
            if !(0.0..=1.0).contains(&x) {
                p.push(format!("gc[{i}]: GC fraction must be in [0, 1]"));
            } else if i > 0 && self.gc[i - 1][0] >= x {
                p.push(format!("gc[{i}]: GC fractions must be strictly increasing"));
            }
        }
        p.extend(
            self.probes
                .map(crate::capture::Probes::check)
                .unwrap_or_default(),
        );
        p
    }

    /// The largest weight any template can get: the oversimulation factor.
    #[must_use]
    pub fn max_weight(&self) -> f64 {
        let cap = self.capture.values().copied().fold(1.0, f64::max);
        let gc = self.gc.iter().map(|p| p[1]).reduce(f64::max).unwrap_or(1.0);
        cap * gc
    }

    /// GC weight at fraction `x`: linear between points, the end values outside them.
    fn gc_weight(&self, x: f64) -> f64 {
        let (Some(first), Some(last)) = (self.gc.first(), self.gc.last()) else {
            return 1.0;
        };
        if x <= first[0] {
            return first[1];
        }
        self.gc
            .windows(2)
            .find(|w| x <= w[1][0])
            .map_or(last[1], |w| {
                let ([x0, y0], [x1, y1]) = (w[0], w[1]);
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            })
    }

    /// Weight of a template on `[start, end)` of `hap`: the capture weight averaged by bp over
    /// the map records it overlaps, times the GC weight of its bases, times the probe weight
    /// given the haplotype's probe `spans` (`capture::hap_spans`; ignored without `probes`).
    #[must_use]
    #[expect(
        clippy::cast_precision_loss,
        reason = "haplotype lengths are far below 2^53"
    )]
    pub fn weight(&self, hap: &Assembled, spans: &[(u64, u64)], start: u64, end: u64) -> f64 {
        let (mut sum, mut bp) = (0.0, 0u64);
        let first = hap.map.partition_point(|r| r.hap_end <= start);
        for r in hap.map[first..].iter().take_while(|r| r.hap_start < end) {
            let key = match &r.kind {
                MapKind::Flank { .. } => "flank",
                MapKind::Unit { segment, .. } => segment.as_str(),
            };
            let o = r.hap_end.min(end) - r.hap_start.max(start);
            sum += o as f64 * self.capture.get(key).copied().unwrap_or(1.0);
            bp += o;
        }
        let mut cap = if bp == 0 { 1.0 } else { sum / bp as f64 };
        if let Some(p) = self.probes {
            cap *= p.weight(spans, start, end);
        }
        let at =
            |v: u64| usize::try_from(v).map_or(hap.sequence.len(), |v| v.min(hap.sequence.len()));
        let seq = &hap.sequence[at(start).min(at(end))..at(end)];
        if self.gc.is_empty() || seq.is_empty() {
            return cap;
        }
        let gc = seq.iter().filter(|b| b"GCgc".contains(b)).count();
        cap * self.gc_weight(gc as f64 / seq.len() as f64)
    }

    /// Keep a template? Without an origin (e.g. an adapter dimer) always, with no draw;
    /// otherwise with probability `weight / max_weight()`, one draw from `rng`.
    pub fn keep(
        &self,
        hap: &Assembled,
        spans: &[(u64, u64)],
        span: Option<(u64, u64)>,
        rng: &mut Stream,
    ) -> bool {
        let Some((start, end)) = span else {
            return true;
        };
        let m = self.max_weight();
        m > 0.0 && rng.unit_f64() * m < self.weight(hap, spans, start, end)
    }
}

const fn one_f64() -> f64 {
    1.0
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if signature"
)]
fn is_one(v: &f64) -> bool {
    (*v - 1.0).abs() == 0.0
}

/// `adaptive = { buffer_bp, reject_len = { mean, sd }, enrichment = 1.0 }` on a `wgs` library:
/// ONT adaptive sampling (read-until). Haplotypes are simulated at `coverage * enrichment`. The
/// pore decides on the first bases sequenced, so a read is on target when its 5' end (`hap_start`
/// on `+`, `hap_end` on `-`) lies in `target` ± `buffer_bp`; an off-target read is kept with
/// probability `1 / enrichment` and then ejected after a drawn number of bases, while on-target
/// reads are kept whole.
///
/// ponytail: no time-dependent pore decay; the read is cut by bases and its origin by bp alike,
/// ignoring indels; upgrade: model pore-occupancy decay over run time.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Adaptive {
    pub buffer_bp: u64,
    pub reject_len: MoleculeLength,
    #[serde(default = "one_f64", skip_serializing_if = "is_one")]
    pub enrichment: f64,
}

impl Adaptive {
    /// Config problems: `reject_len` mean >= 1 and sd >= 0; `enrichment` finite and >= 1.
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let mut p = Vec::new();
        let l = self.reject_len;
        if !(l.mean.is_finite() && l.mean >= 1.0 && l.sd.is_finite() && l.sd >= 0.0) {
            p.push("adaptive.reject_len: mean must be >= 1 and sd >= 0".into());
        }
        if !(self.enrichment.is_finite() && self.enrichment >= 1.0) {
            p.push("adaptive.enrichment: must be finite and >= 1".into());
        }
        p
    }

    /// Bases kept of a read of `read_len` bases with origin `span` (start, end, strand) on a
    /// haplotype whose locus interval is `target` (`None` for a background haplotype, always off-target), or `None`
    /// when thinned out by `1 / enrichment`. Reads without an origin and on-target reads are kept
    /// whole with no draw; when `enrichment == 1`, no thinning draw is taken.
    pub fn keep_len(
        &self,
        target: Option<(u64, u64)>,
        span: Option<(u64, u64, char)>,
        read_len: usize,
        rng: &mut Stream,
    ) -> Option<usize> {
        let Some((s, e, strand)) = span else {
            return Some(read_len);
        };
        let five = if strand == '-' {
            e.saturating_sub(1)
        } else {
            s
        };
        let b = self.buffer_bp;
        if target
            .is_some_and(|(t0, t1)| five >= t0.saturating_sub(b) && five < t1.saturating_add(b))
        {
            return Some(read_len);
        }
        if self.enrichment > 1.0 && rng.unit_f64() * self.enrichment >= 1.0 {
            return None;
        }
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss,
            reason = "clamped to [1, read_len]; reads are far below 2^53"
        )]
        let k = rng
            .normal(self.reject_len.mean, self.reject_len.sd)
            .round()
            .clamp(1.0, read_len.max(1) as f64) as usize;
        Some(k)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::allele::MapRecord;

    /// flank [0,100) of C + 50 units of "rep" [100,150) of A + flank [150,250) of C.
    fn hap() -> Assembled {
        let rec = |a, b, kind| MapRecord {
            hap_start: a,
            hap_end: b,
            kind,
        };
        let mut map = vec![rec(0, 100, MapKind::Flank { ref_start0: 0 })];
        for i in 0..50 {
            map.push(rec(
                100 + i,
                101 + i,
                MapKind::Unit {
                    segment: "rep".into(),
                    index: u32::try_from(i + 1).unwrap_or(0),
                    symbol: "A".into(),
                    variant: None,
                },
            ));
        }
        map.push(rec(150, 250, MapKind::Flank { ref_start0: 100 }));
        Assembled {
            name: "h".into(),
            sequence: [vec![b'C'; 100], vec![b'A'; 50], vec![b'c'; 100]].concat(),
            map,
        }
    }

    #[test]
    fn weights_average_capture_and_follow_the_gc_curve() {
        let capture = BTreeMap::from([("rep".to_string(), 0.2), ("flank".to_string(), 1.0)]);
        let t = Thinning {
            capture: &capture,
            gc: &[],
            probes: None,
        };
        let h = hap();
        assert!((t.weight(&h, &[], 0, 100) - 1.0).abs() < 1e-12);
        assert!((t.weight(&h, &[], 100, 150) - 0.2).abs() < 1e-12);
        // 50 bp flank + 50 bp repeat: the bp-weighted mean, not the min or product.
        assert!((t.weight(&h, &[], 50, 150) - 0.6).abs() < 1e-12);
        assert!((t.max_weight() - 1.0).abs() < 1e-12);
        let gc = [[0.0, 0.5], [0.5, 1.0], [1.0, 0.2]];
        let none = BTreeMap::new();
        let g = Thinning {
            capture: &none,
            gc: &gc,
            probes: None,
        };
        assert!((g.weight(&h, &[], 100, 150) - 0.5).abs() < 1e-12); // GC 0
        assert!((g.weight(&h, &[], 0, 100) - 0.2).abs() < 1e-12); // GC 1, soft-masked too
        assert!((g.weight(&h, &[], 75, 125) - 1.0).abs() < 1e-12); // GC 0.5
        assert!((g.weight(&h, &[], 50, 150) - 1.0).abs() < 1e-12);
        assert!((g.weight(&h, &[], 90, 140) - 0.7).abs() < 1e-12); // GC 0.2: 0.5 + 0.5 * 0.2 / 0.5
        let one = [[0.3, 0.7]];
        let flat = Thinning {
            capture: &none,
            gc: &one,
            probes: None,
        };
        assert!((flat.weight(&h, &[], 0, 10) - 0.7).abs() < 1e-12);
        assert!((flat.max_weight() - 0.7).abs() < 1e-12);
    }

    #[test]
    fn keep_is_deterministic_and_matches_the_weight() {
        let capture = BTreeMap::from([("rep".to_string(), 0.25), ("flank".to_string(), 2.0)]);
        let t = Thinning {
            capture: &capture,
            gc: &[],
            probes: None,
        };
        assert!((t.max_weight() - 2.0).abs() < 1e-12);
        let h = hap();
        let draws = |span| {
            let mut rng = Stream::new(7, "thin/0/a/h");
            (0..20_000)
                .map(|_| t.keep(&h, &[], span, &mut rng))
                .collect::<Vec<_>>()
        };
        let rep = draws(Some((100, 150)));
        assert_eq!(rep, draws(Some((100, 150))));
        let frac = |v: &[bool]| {
            #[expect(clippy::cast_precision_loss, reason = "small counts")]
            let f = v.iter().filter(|k| **k).count() as f64 / v.len() as f64;
            f
        };
        assert!((frac(&rep) - 0.125).abs() < 0.01, "{}", frac(&rep));
        assert!(draws(Some((0, 100))).iter().all(|k| *k)); // weight == max
        assert!(draws(None).iter().all(|k| *k));
        let zero = BTreeMap::from([("rep".to_string(), 0.0)]);
        let z = Thinning {
            capture: &zero,
            gc: &[],
            probes: None,
        };
        let mut rng = Stream::new(7, "x");
        assert!(!z.keep(&h, &[], Some((100, 150)), &mut rng));
    }

    #[test]
    fn thinning_config_checks() {
        let segs = BTreeSet::from(["rep"]);
        let capture = BTreeMap::from([
            ("rep".to_string(), -1.0),
            ("flank".to_string(), f64::NAN),
            ("nope".to_string(), 1.0),
        ]);
        let gc = [[0.5, 1.0], [0.5, 1.0], [1.5, 1.0], [0.9, f64::INFINITY]];
        let p = Thinning {
            capture: &capture,
            gc: &gc,
            probes: None,
        }
        .check(&segs);
        assert_eq!(p.len(), 7, "{p:?}");
        let ok = BTreeMap::from([("rep".to_string(), 0.3), ("flank".to_string(), 1.0)]);
        let good = [[0.0, 0.5], [0.4, 1.0], [0.8, 0.2]];
        let fine = Thinning {
            capture: &ok,
            gc: &good,
            probes: None,
        };
        assert_eq!(fine.check(&segs), Vec::<String>::new());
    }

    #[test]
    fn adaptive_rejects_off_target_only() {
        let a = Adaptive {
            buffer_bp: 50,
            reject_len: MoleculeLength {
                mean: 400.0,
                sd: 0.0,
            },
            enrichment: 1.0,
        };
        let mut rng = Stream::new(1, "adaptive");
        let t = Some((1000, 2000));
        let p = |s, e| Some((s, e, '+'));
        let m = |s, e| Some((s, e, '-'));
        assert_eq!(a.keep_len(t, p(2049, 9000), 8000, &mut rng), Some(8000));
        assert_eq!(a.keep_len(t, m(0, 951), 951, &mut rng), Some(951));
        assert_eq!(a.keep_len(t, p(2050, 9000), 7000, &mut rng), Some(400));
        assert_eq!(a.keep_len(t, m(0, 950), 300, &mut rng), Some(300));
        assert_eq!(a.keep_len(None, p(1500, 1600), 900, &mut rng), Some(400));
        // The decision is on the 5' end: a '-' read over the target that starts (at its end) far
        // outside is rejected, one starting inside is kept whole, whatever it overlaps.
        assert_eq!(a.keep_len(t, m(1500, 9000), 7500, &mut rng), Some(400));
        assert_eq!(a.keep_len(t, m(100, 1500), 1400, &mut rng), Some(1400));
        assert_eq!(a.keep_len(t, p(100, 1500), 1400, &mut rng), Some(400));
        assert_eq!(a.keep_len(t, None, 900, &mut rng), Some(900));
        assert_eq!(a.check(), Vec::<String>::new());

        let enr = Adaptive {
            enrichment: 4.0,
            ..a
        };
        let kept_off = (0..2000)
            .filter(|_| enr.keep_len(t, p(2050, 9000), 7000, &mut rng) == Some(400))
            .count();
        assert!((420..580).contains(&kept_off), "{kept_off}");
        assert_eq!(enr.keep_len(t, p(1200, 1800), 600, &mut rng), Some(600));

        let bad = Adaptive {
            buffer_bp: 0,
            reject_len: MoleculeLength { mean: 0.0, sd: 1.0 },
            enrichment: 0.5,
        };
        assert_eq!(bad.check().len(), 2);
    }

    #[test]
    fn wgs_split() {
        let c = wgs_coverages(30.0, 2, &[0.25, 0.75, 1.0]);
        assert!(
            (c[0] - 3.75).abs() < 1e-12
                && (c[1] - 11.25).abs() < 1e-12
                && (c[2] - 15.0).abs() < 1e-12
        );
        assert_eq!(wgs_coverages(30.0, 0, &[1.0]).len(), 1);
    }

    #[test]
    fn amplicon() {
        // forward ACGTAC, reverse primer GGTTCA -> rc TGAACC
        let seq = b"ttACGTACnnnnTGAACCgg";
        assert_eq!(
            find_amplicon(seq, "ACGTAC", "GGTTCA", "a").ok(),
            Some((2, 18))
        );
        assert!(find_amplicon(b"ACGTACACGTACTGAACC", "ACGTAC", "GGTTCA", "a").is_err());
        assert!(find_amplicon(b"TGAACCACGTAC", "ACGTAC", "GGTTCA", "a").is_err());
        assert!(find_amplicon(b"ACGTACTGAACCTGAACC", "ACGTAC", "GGTTCA", "a").is_err());
        // A second reverse site upstream of the forward primer also counts (MucOneUp rule).
        let e = find_amplicon(b"TGAACCttACGTACnnTGAACC", "ACGTAC", "GGTTCA", "a").unwrap_err();
        assert!(e.to_string().contains("matches 2 times"), "{e}");
        assert!(find_amplicon(b"ACG", "ACGTAC", "GGTTCA", "a").is_err());
    }

    #[test]
    fn pcr_sums_and_bias() {
        let p = PcrParams {
            e_max: 0.95,
            alpha: 5e-5,
            cycles: 25,
        };
        assert_eq!(
            pcr_counts(&[3000, 3000], &[0.5, 0.5], 1000, &p),
            vec![500, 500]
        );
        let c = pcr_counts(&[2000, 5000, 3000], &[0.3, 0.3, 0.4], 1001, &p);
        assert_eq!(c.iter().sum::<u64>(), 1001);
        assert!(c[0] > c[1]);
        let huge = PcrParams {
            e_max: 0.95,
            alpha: 5e-5,
            cycles: 5000,
        };
        assert_eq!(
            pcr_counts(&[2000, 5000], &[0.5, 0.5], 10, &huge)
                .iter()
                .sum::<u64>(),
            10
        );
        assert_eq!(pcr_counts(&[1, 2], &[0.0, 0.0], 10, &p), vec![0, 0]);
    }

    #[test]
    fn size_select_scales_short_products() {
        let p = PcrParams {
            e_max: 0.95,
            alpha: 5e-5,
            cycles: 25,
        };
        let lens = [1000, 6000];
        let w = pcr_weights(&lens, &[0.5, 0.5], &p);
        let before = largest_remainder(&w, 1000);
        assert_eq!(before, pcr_counts(&lens, &[0.5, 0.5], 1000, &p));
        assert!(
            before[1] < 100,
            "expanded allele is a few percent: {before:?}"
        );
        let sel = |min_bp, below| {
            let mut v = w.clone();
            SizeSelect { min_bp, below }.apply(&lens, &mut v);
            v
        };
        // Short product scaled, long untouched; counts renormalise to the total.
        let after = sel(2000, 0.05);
        assert_eq!(after, vec![w[0] * 0.05, w[1]]);
        let c = largest_remainder(&after, 1000);
        assert_eq!(c.iter().sum::<u64>(), 1000);
        assert!(c[1] > before[1] * 5, "{c:?} vs {before:?}");
        // Exactly min_bp is kept; below = 1 is a no-op; apply itself still scales by 0.
        assert_eq!(sel(1000, 0.0), w);
        assert_eq!(sel(1001, 0.0), vec![0.0, w[1]]);
        assert_eq!(largest_remainder(&sel(1001, 0.0), 10), vec![0, 10]);
        assert_eq!(sel(9000, 1.0), w);
        let bad = SizeSelect {
            min_bp: 0,
            below: -0.1,
        }
        .check();
        assert_eq!(bad.len(), 2, "{bad:?}");
        let good = SizeSelect {
            min_bp: 1,
            below: 1e-9,
        };
        assert_eq!(
            SizeSelect {
                min_bp: 1,
                below: 0.0
            }
            .check()
            .len(),
            1
        );
        assert_eq!(good.check(), Vec::<String>::new());
    }
}
