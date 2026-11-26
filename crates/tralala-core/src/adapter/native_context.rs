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
