//! Truth MC: repeat units per motif in TRGT's nearest-motif convention.

use super::{LocusTruth, orient_seq, oriented};
use crate::sample::Haplotype;

/// Units per motif, `_`-joined in `motifs` order, in TRGT's nearest-motif convention: a repeat unit
/// that is a motif counts as that motif; any other unit (an interruption inside a repeat, or a short
/// fixed segment such as `CAACAGCCGCCA` between two codon repeats) is cut into motif-length pieces, each counted under
/// its nearest motif (fewest mismatches, first on ties), as TRGT's documented two-codon example `17_9,24_9` does.
///
/// ponytail: pieces only when all motifs share one length and the unit is at most 4 motifs long
/// (longer spacers stay uncounted); upgrade: an edit-distance motif decomposition like TRGT's HMM.
pub(super) fn motif_counts(
    l: &LocusTruth<'_>,
    motifs: &[String],
    h: &Haplotype,
) -> crate::Result<String> {
    let mut n = vec![0_usize; motifs.len()];
    let len = motifs.first().map_or(0, String::len);
    let same_len = len > 0 && motifs.iter().all(|m| m.len() == len);
    for s in &h.segments {
        for u in &s.units {
            let m = if s.repeat {
                oriented(l.pack, l.build, &u.symbol)?
            } else {
                orient_seq(l.pack, l.build, &u.sequence)?
            };
            if let Some(i) = motifs.iter().position(|x| *x == m) {
                n[i] += 1;
            } else if same_len && m.len() % len == 0 && m.len() <= 4 * len {
                for piece in m.as_bytes().chunks(len) {
                    let miss = |x: &String| x.bytes().zip(piece).filter(|(a, b)| a != *b).count();
                    if let Some(i) = (0..motifs.len()).min_by_key(|&i| miss(&motifs[i])) {
                        n[i] += 1;
                    }
                }
            }
        }
    }
    Ok(n.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join("_"))
}
