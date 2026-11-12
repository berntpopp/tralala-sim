//! `orf-motif-score/0`: ORFs over the repeat, scored by motif repeats and residue composition
//! (MucOneUp `toxic_protein_detector.py`, same arithmetic in the same order).

use serde::{Deserialize, Serialize};

use super::Target;

#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Peptide motif slid over the variable region.
    pub consensus_motif: String,
    /// Minimum fraction of identical residues for a window to count, in [0, 1].
    pub identity_threshold: f64,
    pub expected_repeat_count: u32,
    pub key_residues: Vec<char>,
    pub weights: Weights,
    /// Flag when the overall score is strictly above this.
    pub toxic_cutoff: f64,
    /// ORFs shorter than this many residues are ignored.
    pub min_orf_aa: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Weights {
    pub repeat: f64,
    pub composition: f64,
}

impl Params {
    pub(super) fn check(&self) -> Result<(), String> {
        let aa = |c: char| c.is_ascii_uppercase();
        if self.consensus_motif.is_empty() || !self.consensus_motif.chars().all(aa) {
            return Err("consensus_motif: needs upper-case residues".into());
        }
        if self.key_residues.is_empty() || !self.key_residues.iter().all(|&c| aa(c)) {
            return Err("key_residues: needs upper-case residues".into());
        }
        if !(0.0..=1.0).contains(&self.identity_threshold) {
            return Err("identity_threshold: must be in [0, 1]".into());
        }
        let w = [self.weights.repeat, self.weights.composition];
        if !w.iter().all(|w| w.is_finite() && *w >= 0.0) || !self.toxic_cutoff.is_finite() {
            return Err("weights and toxic_cutoff must be finite, weights >= 0".into());
        }
        if self.expected_repeat_count == 0 || self.min_orf_aa == 0 {
            return Err("expected_repeat_count and min_orf_aa must be >= 1".into());
        }
        Ok(())
    }
}

/// MucOneUp's metrics for one variable region (`toxic_flag` as a bool).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Metrics {
    pub repeat_count: usize,
    pub avg_repeat_identity: f64,
    pub repeat_score: f64,
    pub composition_similarity: f64,
    pub overall_score: f64,
    pub toxic: bool,
}

#[expect(
    clippy::cast_precision_loss,
    reason = "sequence lengths are far below 2^53"
)]
fn f(n: usize) -> f64 {
    n as f64
}

/// Score a variable-region peptide.
#[must_use]
pub fn score(region: &[u8], p: &Params) -> Metrics {
    let motif = p.consensus_motif.as_bytes();
    let ids: Vec<f64> = region
        .windows(motif.len())
        .map(|w| f(w.iter().zip(motif).filter(|(a, b)| a == b).count()) / f(motif.len()))
        .filter(|&i| i >= p.identity_threshold)
        .collect();
    let n = ids.len();
    let avg = if n > 0 {
        ids.iter().sum::<f64>() / f(n)
    } else {
        0.0
    };
    let expected = p.expected_repeat_count as usize;
    let repeat_score = avg * f(n.min(expected)) / f(expected);
    let reference = motif.repeat(expected);
    let freq = |s: &[u8], aa: char| {
        if s.is_empty() {
            0.0
        } else {
            f(s.iter().filter(|&&c| char::from(c) == aa).count()) / f(s.len())
        }
    };
    let keys = &p.key_residues;
    let diff: f64 = keys
        .iter()
        .map(|&k| (freq(region, k) - freq(&reference, k)).abs())
        .sum();
    let norm: f64 = keys.iter().map(|&k| freq(&reference, k)).sum();
    let composition = if norm > 0.0 {
        (1.0 - diff / norm).max(0.0)
    } else {
        0.0
    };
    let overall = p.weights.repeat * repeat_score + p.weights.composition * composition;
    Metrics {
        repeat_count: n,
        avg_repeat_identity: avg,
        repeat_score,
        composition_similarity: composition,
        overall_score: overall,
        toxic: overall > p.toxic_cutoff,
    }
}

const STOP: u8 = b'*';

/// Standard genetic code; any codon with a non-ACGT base is `X`.
fn codon(c: &[u8]) -> u8 {
    const AA: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let idx = |b: u8| match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    };
    match (idx(c[0]), idx(c[1]), idx(c[2])) {
        (Some(a), Some(b), Some(d)) => AA[a * 16 + b * 4 + d],
        _ => b'X',
    }
}

/// Complete forward-strand ORFs `[start, stop)` (stop codon excluded) of at least `min_aa`
/// residues: in each frame, the first ATG after the previous stop up to the next stop (orfipy
/// with `between_stops = False`, starts `ATG`, stops `TAA TAG TGA`). Sorted by position.
#[must_use]
pub fn orfs(seq: &[u8], min_aa: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for frame in 0..3 {
        let mut start = None;
        let mut pos = frame;
        while pos + 3 <= seq.len() {
            let c = &seq[pos..pos + 3];
            if codon(c) == STOP {
                if let Some(s) = start.take()
                    && pos - s >= 3 * min_aa
                {
                    out.push((s, pos));
                }
            } else if start.is_none() && c == b"ATG" {
                start = Some(pos);
            }
            pos += 3;
        }
    }
    out.sort_unstable();
    out
}

/// One scored ORF; coordinates on the haplotype as written.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Orf {
    pub hap_start: usize,
    pub hap_end: usize,
    pub aa: usize,
    /// Residues whose codon overlaps the repeat (the scored variable region).
    pub variable_aa: usize,
    #[serde(flatten)]
    pub metrics: Metrics,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct HapResult {
    pub toxic: bool,
    pub orfs: Vec<Orf>,
}

/// Score every gene-strand ORF that overlaps the repeat. The variable region is the residues
/// whose codon overlaps the repeat span (MucOneUp strips the translated flanks instead).
// ponytail: gene-strand ORFs only (MucOneUp also scores antisense ORFs); upgrade: a strand param
#[must_use]
pub fn run(p: &Params, t: &Target) -> HapResult {
    let (rs, re) = t.repeat;
    let mut orfs: Vec<Orf> = orfs(&t.seq, p.min_orf_aa as usize)
        .into_iter()
        .filter(|&(s, e)| s < re && e > rs)
        .map(|(s, e)| {
            let peptide: Vec<u8> = t.seq[s..e]
                .as_chunks::<3>()
                .0
                .iter()
                .map(|c| codon(c))
                .collect();
            // codon i spans [s + 3i, s + 3i + 3)
            let first = rs
                .saturating_sub(s)
                .saturating_sub(2)
                .div_ceil(3)
                .min(peptide.len());
            let last = (re - s).min(e - s).div_ceil(3);
            let region = &peptide[first..last.max(first)];
            let (hap_start, hap_end) = t.hap_span(s, e);
            Orf {
                hap_start,
                hap_end,
                aa: peptide.len(),
                variable_aa: region.len(),
                metrics: score(region, p),
            }
        })
        .collect();
    orfs.sort_by_key(|o| (o.hap_start, o.hap_end));
    HapResult {
        toxic: orfs.iter().any(|o| o.metrics.toxic),
        orfs,
    }
}
