//! Flank deletions of the GT components as phased VCF records, apart from the repeat record.

use std::collections::BTreeMap;

use super::{LocusTruth, gt_components, interval};
use crate::config::FlankSide;

/// `(POS, line)` per distinct deletion, left-padded with the base before it.
pub(super) fn records(l: &LocusTruth<'_>) -> crate::Result<Vec<(u64, String)>> {
    let gt_haps = gt_components(l)?;
    let (start0, end) = interval(l)?;
    let mut at: BTreeMap<(u64, Vec<u8>), Vec<bool>> = BTreeMap::new();
    for (ci, (h, _)) in gt_haps.iter().enumerate() {
        let Some(d) = h.flank_deletion else { continue };
        let (flank, flank_start0) = match d.side {
            FlankSide::Left => (l.flanks[0], start0 - l.flanks[0].len() as u64),
            FlankSide::Right => (l.flanks[1], end),
        };
        let (lo, hi) = d.span(flank.len())?;
        // POS is 1-based, so the padding base at 0-based `flank_start0 + lo - 1` has POS `+ lo`.
        let key = (
            flank_start0 + lo as u64,
            flank[lo - 1..hi].to_ascii_uppercase(),
        );
        at.entry(key).or_insert_with(|| vec![false; gt_haps.len()])[ci] = true;
    }
    Ok(at
        .into_iter()
        .map(|((pos, r), per_copy)| {
            let gt: Vec<&str> = per_copy
                .iter()
                .map(|&x| if x { "1" } else { "0" })
                .collect();
            let line = format!(
                "{}\t{pos}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\n",
                l.chrom,
                String::from_utf8_lossy(&r),
                char::from(r[0]),
                gt.join("|")
            );
            (pos, line)
        })
        .collect())
}
