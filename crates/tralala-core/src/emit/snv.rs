//! Flank SNPs of the GT components as phased SNV records, apart from the repeat record.

use std::collections::BTreeMap;

use super::{LocusTruth, gt_components, interval};
use crate::snp::Target;

/// Flank SNPs of the GT components as phased SNV records `(POS, line)`, one per position. SNPs
/// in a `reference` segment lie inside the pack interval, so they are already in the locus allele;
/// a SNP on the padding base (`POS = start0`) is in the repeat record's ALT.
pub(super) fn records(l: &LocusTruth<'_>) -> crate::Result<Vec<(u64, String)>> {
    let gt_haps = gt_components(l)?;
    let (start0, end) = interval(l)?;
    let mut at: BTreeMap<u64, (u8, Vec<u8>)> = BTreeMap::new();
    for (ci, (h, _)) in gt_haps.iter().enumerate() {
        for (_, s) in l.snps.iter().filter(|(n, _)| *n == h.name) {
            if let Target::Flank { ref_pos } = s.target
                && (ref_pos < start0 || ref_pos > end)
            {
                let e = at
                    .entry(ref_pos)
                    .or_insert_with(|| (s.ref_base, vec![s.ref_base; gt_haps.len()]));
                e.1[ci] = s.alt;
            }
        }
    }
    Ok(at
        .into_iter()
        .map(|(pos, (r, per_copy))| {
            let mut alts: Vec<u8> = Vec::new();
            let gt: Vec<String> = per_copy
                .iter()
                .map(|&b| {
                    if b == r {
                        return "0".to_string();
                    }
                    let i = alts.iter().position(|&a| a == b).unwrap_or_else(|| {
                        alts.push(b);
                        alts.len() - 1
                    });
                    (i + 1).to_string()
                })
                .collect();
            let alt: Vec<String> = alts.iter().map(|&a| char::from(a).to_string()).collect();
            let line = format!(
                "{}\t{pos}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\n",
                l.chrom,
                char::from(r),
                alt.join(","),
                gt.join("|")
            );
            (pos, line)
        })
        .collect())
}
