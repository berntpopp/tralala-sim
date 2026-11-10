//! Library preparation: how many reads each haplotype component gets.

use crate::pack::PcrParams;

/// WGS: per-component coverage = `total_coverage / copies × fraction`.
#[must_use]
pub fn wgs_coverages(total_coverage: f64, copies: u32, fractions: &[f64]) -> Vec<f64> {
    let _ = (total_coverage, copies, fractions);
    todo!("agent core-engine")
}

/// Locate an amplicon: the unique forward-primer match and the unique reverse-complemented
/// reverse-primer match downstream. Returns `[start, end)` including both primers.
pub fn find_amplicon(
    sequence: &[u8],
    forward: &str,
    reverse: &str,
    assay: &str,
) -> crate::Result<(usize, usize)> {
    let _ = (sequence, forward, reverse, assay);
    todo!("agent core-engine")
}

/// Deterministic PCR split: weight_i = fraction_i · (1 + E(len_i))^cycles with
/// `E(L) = e_max·exp(−alpha·L)`; counts by largest remainder so they sum to `total` exactly.
#[must_use]
pub fn pcr_counts(lengths: &[usize], fractions: &[f64], total: u64, params: &PcrParams) -> Vec<u64> {
    let _ = (lengths, fractions, total, params);
    todo!("agent core-engine")
}
