//! Library preparation: how many reads each haplotype component gets.

use crate::pack::PcrParams;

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
fn matches(hay: &[u8], needle: &[u8]) -> Vec<usize> {
    if needle.is_empty() || needle.len() > hay.len() {
        return Vec::new();
    }
    hay.windows(needle.len())
        .enumerate()
        .filter(|(_, w)| w.eq_ignore_ascii_case(needle))
        .map(|(i, _)| i)
        .collect()
}

/// Locate an amplicon: the unique forward-primer match and the unique reverse-complemented
/// reverse-primer match downstream. Returns `[start, end)` including both primers.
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
    let after = start + forward.len();
    let rev: Vec<usize> = matches(&sequence[after.min(sequence.len())..], &rc)
        .into_iter()
        .map(|i| i + after)
        .collect();
    let [rstart] = rev[..] else {
        return Err(err(format!(
            "reverse primer matches {} times downstream, need exactly 1",
            rev.len()
        )));
    };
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
    #[expect(
        clippy::cast_precision_loss,
        reason = "amplicon lengths and read totals are far below 2^53"
    )]
    let (log_growth, total_f): (Vec<f64>, f64) = (
        lengths
            .iter()
            .map(|&l| {
                f64::from(params.cycles) * (params.e_max * (-params.alpha * l as f64).exp()).ln_1p()
            })
            .collect(),
        total as f64,
    );
    // Work relative to the largest growth so many cycles cannot overflow.
    let top = log_growth.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let w: Vec<f64> = fractions
        .iter()
        .zip(&log_growth)
        .map(|(f, g)| f * (g - top).exp())
        .collect();
    let sum: f64 = w.iter().sum();
    if sum.is_nan() || sum <= 0.0 {
        return vec![0; w.len()];
    }
    let exact: Vec<f64> = w.iter().map(|x| total_f * x / sum).collect();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "0 <= floor(x) <= total"
    )]
    let mut counts: Vec<u64> = exact.iter().map(|x| x.floor() as u64).collect();
    let mut order: Vec<usize> = (0..w.len()).collect();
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

#[cfg(test)]
mod tests {
    use super::*;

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
}
