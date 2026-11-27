//! Sequence-context masks for the native adapter's per-base error rates (tandem repeats, homopolymers).

/// Per base of `seq`: inside a run of one base at least `min` long.
pub(super) fn homopolymer_runs(seq: &[u8], min: usize) -> Vec<bool> {
    let mut hp = vec![false; seq.len()];
    let mut i = 0;
    while i < seq.len() {
        let j = i + seq[i..].iter().take_while(|b| **b == seq[i]).count();
        if j - i >= min {
            hp[i..j].iter_mut().for_each(|x| *x = true);
        }
        i = j;
    }
    hp
}

/// Shortest tandem repeat `repeat_del_rate` / `repeat_ins_rate` apply to.
const REPEAT_MIN_BP: usize = 12;

/// Per base of `seq`: inside a tandem repeat of period 2-6 spanning at least `REPEAT_MIN_BP` bases, and not inside a
/// homopolymer run of 3 or more. ponytail: exact period matches only (no impure repeats); upgrade: an impurity-tolerant
/// repeat finder.
pub(super) fn tandem_repeats(seq: &[u8]) -> Vec<bool> {
    let mut rep = vec![false; seq.len()];
    for p in 2..=6 {
        let mut i = p;
        while i < seq.len() {
            let j = i + seq[i..]
                .iter()
                .zip(&seq[i - p..])
                .take_while(|(a, b)| a == b)
                .count();
            if j - (i - p) >= REPEAT_MIN_BP {
                rep[i - p..j].iter_mut().for_each(|x| *x = true);
            }
            i = j + 1;
        }
    }
    for k in 1..seq.len().saturating_sub(1) {
        if seq[k - 1] == seq[k] && seq[k] == seq[k + 1] {
            rep[k - 1..=k + 1].iter_mut().for_each(|x| *x = false);
        }
    }
    rep
}

/// Copy of `seq` where each exact tandem repeat run of period 2-6 and >= `REPEAT_MIN_BP` loses one whole unit with
/// probability `p2` (period 2), `p3` (period 3) or `p4` (period 4-6): one draw per run, the unit removed at the run's end. Runs are counted at
/// their primitive period and do not overlap. ponytail: -1 only, no +1 and no multi-unit slips; upgrade: a fitted slip
/// size distribution (real ONT is almost all -1, #258).
pub(super) fn slip_units(
    seq: &[u8],
    (p2, p3, p4): (f64, f64, f64),
    rng: &mut crate::rng::Stream,
) -> Vec<u8> {
    let mut drop = vec![false; seq.len()];
    let mut taken = vec![false; seq.len()];
    for p in (2..=6).rev() {
        let mut i = p;
        while i < seq.len() {
            let j = i + seq[i..]
                .iter()
                .zip(&seq[i - p..])
                .take_while(|(a, b)| a == b)
                .count();
            let start = i - p;
            let unit = &seq[start..start + p];
            // primitive period only: (CA)n also matches as period 4 and 6
            let primitive = (1..p).all(|q| p % q != 0 || unit[q..] != unit[..p - q]);
            if primitive
                && j - start >= REPEAT_MIN_BP.max(2 * p)
                && !taken[start..j].iter().any(|&t| t)
            {
                taken[start..j].iter_mut().for_each(|t| *t = true);
                let prob = match p {
                    2 => p2,
                    3 => p3,
                    _ => p4,
                };
                if prob > 0.0 && rng.unit_f64() < prob {
                    drop[j - p..j].iter_mut().for_each(|d| *d = true);
                }
            }
            i = j + 1;
        }
    }
    seq.iter()
        .zip(&drop)
        .filter(|(_, d)| !**d)
        .map(|(b, _)| *b)
        .collect()
}
