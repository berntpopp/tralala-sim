//! Library preparation: how many reads each haplotype component gets.

use serde::{Deserialize, Serialize};

use crate::cas9::MoleculeLength;
use crate::pack::PcrParams;
use crate::rng::Stream;

/// WGS: per-component coverage = `coverage / 2 × fraction`. `coverage` is the autosomal (diploid) depth, so each
/// copy gets half of it whatever the locus copy number: chrX in XY reads at half depth, as in real data (a
/// `copies` divisor gave a haploid copy the full depth, and `--sex auto` callers saw XY as XX, caller #76).
/// ponytail: a `Mt` locus is one copy at half depth (real mtDNA is hundreds of copies); upgrade: a copy-number
/// multiplier per `chrom_class`.
#[must_use]
pub fn wgs_coverages(coverage: f64, copies: u32, fractions: &[f64]) -> Vec<f64> {
    if copies == 0 {
        return vec![0.0; fractions.len()];
    }
    fractions.iter().map(|f| coverage / 2.0 * f).collect()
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

/// Named GC curves (`gc = "pcr"` / `"pcr_free"` / `"hifi_revio"`), clamped at the ends like any `gc` curve.
///
/// `ExpansionHunter` (Dolzhenko et al. 2017, Genome Res 27:1895): a 100 % GC CGG repeat was
/// assessable in only 1 of 12 PCR-amplified WGS samples while a 67 % GC CAG repeat was
/// unaffected, and PCR-free samples covered the CGG repeat. So `pcr` keeps weight 1 up to GC 0.7 and drops steeply to 0.1 at 0.9
/// and 0.05 at 1.0 (a guess). `pcr_free` is measured: fragment-GC survival of HG002 `NovaSeq` PCR-free 30x
/// (`tools/gcband.py`, chr1-22, 282M proper pairs, bin midpoints, GC 0.40-0.50 = 1): a hump to 1.13 at 0.65,
/// 0.85 at 0.825, 0.83 at 0.8625 and 0.70 at 0.8875 (95 % CI 0.62-0.79, 976 fragments), 0.65 for 0.90-0.95 pooled
/// (254 fragments), held flat to 1.0. Weights above 1 add depth (1 keeps the coverage).
/// `hifi_revio` is measured on HG002 `PacBio` Revio 48x (`GIAB` v3 alignment): median MAPQ >= 20 depth of N-free 20 kb
/// windows on chr1-22 per 0.025 GC bin over the genome median (133,887 windows, bins with >= 50 windows): 1.12 at
/// GC 0.31, 1.0 near 0.40, 0.80 at 0.49, 0.66 at 0.56 and 0.51 at 0.64. Real `HiFi` reads at GC-rich loci (VWA1,
/// CACNA1A, RILPL1, THAP11) sit at half the median depth while ONT there is normal.
#[must_use]
pub fn gc_preset(name: &str) -> Option<&'static [[f64; 2]]> {
    // ponytail: `pcr_free` is one sample; above 0.95 the curve is held flat (whole-genome fragments there are few and
    // mapping artefacts dominate: O/E 1.24, n 228); CHM1/CHM13 HiSeq X falls to 0.60 by 0.825 and stays flat (a
    // library-specific spread); upgrade: more samples.
    match name {
        "pcr" => Some(&[[0.7, 1.0], [0.9, 0.1], [1.0, 0.05]]),
        "pcr_free" => Some(&[
            [0.0, 0.922],
            [0.35, 0.937],
            [0.45, 1.0],
            [0.55, 1.072],
            [0.65, 1.131],
            [0.75, 1.093],
            [0.825, 0.847],
            [0.8625, 0.829],
            [0.8875, 0.695],
            [0.925, 0.651],
            [1.0, 0.651],
        ]),
        // ponytail: window depth vs window GC, not read-level survival; a template's GC is read over the
        // simulated haplotype only, so use flanks near the read length (flank_bp ~ 10 kb) for HiFi cells;
        // one sample; upgrade: read-GC survival against random placements as tools/gcband.py does for pairs.
        "hifi_revio" => Some(&[
            [0.3125, 1.122],
            [0.3375, 1.11],
            [0.3625, 1.088],
            [0.3875, 1.049],
            [0.4125, 0.987],
            [0.4375, 0.916],
            [0.4625, 0.852],
            [0.4875, 0.803],
            [0.5125, 0.744],
            [0.5375, 0.699],
            [0.5625, 0.658],
            [0.5875, 0.616],
            [0.6125, 0.566],
            [0.6375, 0.512],
        ]),
        _ => None,
    }
}

/// Capture + GC + insert-length + probe read thinning of a WGS library (`Thinning`).
mod thinning;
pub use thinning::{HapSpans, TRACT, Thinning};

/// `HP:i` tags on aligned reads of a WGS library (`Haplotag`).
mod haplotag;
pub use haplotag::Haplotag;

/// Longest tandem-repeat period `Adaptive::unplaceable` checks.
const MAX_PERIOD: usize = 6;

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
/// reads are kept whole. With `repeat_start_bp`, a read whose first that many bases are a short tandem repeat cannot be
/// placed by read-until and is handled as off-target (real ONT panels show no read that starts inside an expanded
/// C9orf72 tract, #162).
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repeat_start_bp: Option<usize>,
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
        if self.repeat_start_bp.is_some_and(|n| n < 2 * MAX_PERIOD) {
            p.push(format!(
                "adaptive.repeat_start_bp: must be >= {}",
                2 * MAX_PERIOD
            ));
        }
        p
    }

    /// The read cannot be placed from its first `repeat_start_bp` bases: they are a tandem repeat of period 1-6 (at
    /// least 75 % of them equal the base one period back, which tolerates ONT errors). `false` when off or shorter.
    /// ponytail: tandem repeats only, not other unmappable starts (segmental duplications); upgrade: a mappability
    /// track of the reference.
    #[must_use]
    pub fn unplaceable(&self, seq: &[u8]) -> bool {
        let Some(n) = self.repeat_start_bp else {
            return false;
        };
        let Some(head) = seq.get(..n) else {
            return false;
        };
        (1..=MAX_PERIOD).any(|p| {
            let same = (p..n).filter(|&i| head[i] == head[i - p]).count();
            4 * same >= 3 * (n - p)
        })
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

    #[test]
    fn adaptive_repeat_start_is_unplaceable() {
        let a = Adaptive {
            buffer_bp: 0,
            reject_len: MoleculeLength {
                mean: 400.0,
                sd: 0.0,
            },
            enrichment: 1.0,
            repeat_start_bp: Some(200),
        };
        let mut c9 = b"GGGGCC".repeat(60);
        c9[50] = b'A'; // an ONT error does not make it placeable
        c9.insert(100, b'T');
        assert!(a.unplaceable(&c9));
        assert!(a.unplaceable(&b"A".repeat(300)));
        let mut rng = Stream::new(7, "flank");
        let flank: Vec<u8> = (0..300)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect();
        assert!(!a.unplaceable(&flank), "a non-repeat start is placeable");
        assert!(
            !a.unplaceable(&c9[..150]),
            "shorter than repeat_start_bp: placeable"
        );
        assert!(
            !Adaptive {
                repeat_start_bp: None,
                ..a
            }
            .unplaceable(&c9),
            "off by default"
        );
        let short = Adaptive {
            repeat_start_bp: Some(5),
            ..a
        };
        assert_eq!(short.check().len(), 1, "shorter than two periods");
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
            repeat_start_bp: None,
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
            repeat_start_bp: None,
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
        // a haploid copy (chrX in XY) reads at half the autosomal depth; three X copies sum to 1.5x
        assert!((wgs_coverages(30.0, 1, &[1.0])[0] - 15.0).abs() < 1e-12);
        assert!((wgs_coverages(30.0, 3, &[1.0; 3]).iter().sum::<f64>() - 45.0).abs() < 1e-12);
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
