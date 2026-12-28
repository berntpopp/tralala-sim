//! Sequence-context masks for the native adapter's per-base error rates (tandem repeats, homopolymers, G/C runs).

/// Per base of `seq`: inside a run of one base at least `min` long.
pub(super) fn homopolymer_runs(seq: &[u8], min: usize) -> Vec<usize> {
    let mut hp = vec![0; seq.len()];
    let mut i = 0;
    while i < seq.len() {
        let j = i + seq[i..].iter().take_while(|b| **b == seq[i]).count();
        if j - i >= min {
            hp[i..j].iter_mut().for_each(|x| *x = j - i);
        }
        i = j;
    }
    hp
}

/// Per base of `seq`: inside a G/C run of at least `run_bp` bases, past its first `skip` bases.
pub(super) fn gc_runs(seq: &[u8], run_bp: usize, skip: usize) -> Vec<bool> {
    let gc = |b: &u8| matches!(b, b'G' | b'C' | b'g' | b'c');
    let mut in_run = vec![false; seq.len()];
    let mut i = 0;
    while i < seq.len() {
        let j = i + seq[i..].iter().take_while(|b| gc(b)).count();
        if j - i >= run_bp && j - i > skip {
            in_run[i + skip..j].iter_mut().for_each(|x| *x = true);
        }
        i = j.max(i + 1);
    }
    in_run
}

/// Homopolymer error rates by run length: deletion per base inside runs of at least `min` (one rate per length from
/// `min`, the last for all longer runs), and insertion of a copy of the base, per base, by run length from 1 (`ins`,
/// empty: off; the last for all longer runs). `repeat_min` (`repeat_hp_min`; `None`: off): inside tandem repeats only
/// runs of at least this length take `del`, shorter ones keep the repeat rates (see `tandem_repeats`).
#[derive(Debug, Clone, PartialEq)]
pub struct Homopolymer {
    pub del: Vec<f64>,
    pub min: usize,
    pub ins: Vec<f64>,
    pub repeat_min: Option<usize>,
}

impl Homopolymer {
    /// Minimum run length recorded by [`Self::runs`].
    pub(super) const fn min_stored(&self) -> usize {
        if self.ins.is_empty() { self.min } else { 1 }
    }

    /// Run length of every base (0 for none: only when nothing below `min` and no insertions are needed).
    pub(super) fn runs(&self, seq: &[u8]) -> Vec<usize> {
        homopolymer_runs(seq, self.min_stored())
    }

    /// `rep_len`: length of the tandem repeat holding the base (0: none); with `repeat_min` set it keeps its rates.
    pub(super) fn del_at(&self, n: usize, rep_len: usize) -> Option<f64> {
        (!self.del.is_empty() && n >= self.min && (rep_len == 0 || self.repeat_min.is_none()))
            .then(|| self.del[(n - self.min).min(self.del.len() - 1)])
    }

    pub(super) fn ins_at(&self, n: usize) -> Option<f64> {
        (!self.ins.is_empty() && n >= 1).then(|| self.ins[(n - 1).min(self.ins.len() - 1)])
    }
}

/// Indel and substitution-burst event lengths of the native adapters (params `del_len`, `ins_len`, `sub_len`):
/// probabilities of length 1, 2, 3, ... (summing to 1); empty: every event is 1 bp and draws no length. ponytail: one
/// length distribution for flank, repeat and homopolymer events; upgrade: per-context lengths fitted on real reads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct IndelLen {
    pub del: Vec<f64>,
    pub ins: Vec<f64>,
    pub sub: Vec<f64>,
}

impl IndelLen {
    /// A deletion of a `del` length starting at the base just taken from `rest`: skips the next length - 1 bases (fewer
    /// at the read end).
    pub(super) fn delete<I: Iterator>(&self, rest: &mut I, rng: &mut crate::rng::Stream) {
        rest.take(draw_len(&self.del, rng) - 1).for_each(drop);
    }

    /// Push an insertion of an `ins` length: copies of `base`, or uniform random bases for `None`.
    pub(super) fn insert(&self, out: &mut Vec<u8>, base: Option<u8>, rng: &mut crate::rng::Stream) {
        for _ in 0..draw_len(&self.ins, rng) {
            out.push(base.unwrap_or_else(|| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]));
        }
    }

    /// Push a substitution burst of a `sub` length (1 without a draw when `sub` is empty): substitutes `first` and up
    /// to `len - 1` following bases taken from `rest`.
    pub(super) fn substitute<'a, I: Iterator<Item = (usize, &'a u8)>>(
        &self,
        out: &mut Vec<u8>,
        first: u8,
        rest: &mut I,
        rng: &mut crate::rng::Stream,
    ) {
        out.push(super::params::substitute(first, rng));
        for (_, &b) in rest.take(draw_len(&self.sub, rng) - 1) {
            out.push(super::params::substitute(b, rng));
        }
    }
}

/// A length from `probs` (index + 1; 1 without a draw when empty). Rounding past the sum gives the last nonzero entry.
pub(super) fn draw_len(probs: &[f64], rng: &mut crate::rng::Stream) -> usize {
    if probs.is_empty() {
        return 1;
    }
    let u = rng.unit_f64();
    let mut acc = 0.0;
    let last = probs.iter().rposition(|&q| q > 0.0).unwrap_or(0);
    1 + probs
        .iter()
        .position(|&q| {
            acc += q;
            u < acc
        })
        .map_or(last, |k| k.min(last))
}

/// Shortest tandem repeat `repeat_del_rate` / `repeat_ins_rate` apply to.
const REPEAT_MIN_BP: usize = 12;

/// Per base of `seq`: the bp length of the tandem repeat of period 2-6 spanning at least `REPEAT_MIN_BP` bases that
/// holds it, or 0 outside one and inside a homopolymer run of 3 or more (of `hp.repeat_min` or more when set).
/// ponytail: exact period matches only (no impure repeats); upgrade: an impurity-tolerant repeat finder.
pub(super) fn tandem_repeats(
    seq: &[u8],
    hp: Option<&Homopolymer>,
    existing_hp_runs: Option<&[usize]>,
) -> Vec<usize> {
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
    let mut lens = vec![0; seq.len()];
    let mut i = 0;
    while i < seq.len() {
        let j = i + rep[i..].iter().take_while(|&&x| x).count();
        lens[i..j].fill(j - i);
        i = j.max(i + 1);
    }
    let hp_min = hp.and_then(|h| h.repeat_min).unwrap_or(3);
    if let Some(runs) = existing_hp_runs {
        for (len, &run) in lens.iter_mut().zip(runs) {
            if run >= hp_min {
                *len = 0;
            }
        }
    } else {
        let mut i = 0;
        while i < seq.len() {
            let j = i + seq[i..].iter().take_while(|b| **b == seq[i]).count();
            if j - i >= hp_min {
                lens[i..j].fill(0);
            }
            i = j;
        }
    }
    lens
}

/// A repeat rate at a base inside a repeat of `len` bp (0: outside, `None`): per base, or with `per_run`
/// (`repeat_indel_scale = "run"`) per run, spread over its bases.
#[expect(clippy::cast_precision_loss, reason = "repeat lengths << 2^52")]
pub(super) fn repeat_rate(rate: Option<f64>, len: usize, per_run: bool) -> Option<f64> {
    rate.filter(|_| len > 0)
        .map(|r| if per_run { r / len as f64 } else { r })
}

/// `SplitMix64` finalizer (with Weyl offset so `mix64(0) != 0`) for deterministic sequence-anchored region hashes.
fn mix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Mean-1 lognormal multiplier (capped at 8) for a sequence-anchored region key.
#[expect(clippy::cast_precision_loss, reason = "53-bit uniforms")]
fn region_mult(key: u64, sd: f64) -> f64 {
    let h1 = mix64(key);
    let h2 = mix64(key ^ 0xD1B5_4A32_D192_ED03);
    let u1 = ((h1 >> 11) as f64 + 0.5) / (1u64 << 53) as f64;
    let u2 = (h2 >> 11) as f64 / (1u64 << 53) as f64;
    let z = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
    (sd * z - 0.5 * sd * sd).exp().min(8.0)
}

/// Per-base regional flank error-rate multiplier (mean 1, sd `sd`), anchored on canonical 12-mers (~512 bp spacing,
/// skipping period 1-2 repeats): a block between two anchors is keyed on the pair, so reads on both strands and at any
/// offset share it. ponytail: a read's edge blocks (before its first anchor, after its last) are keyed on that one anchor,
/// so their level depends on where the read starts; upgrade: key edges on genomic neighbour anchors.
pub(super) fn region_mults(seq: &[u8], sd: f64) -> Vec<f64> {
    const MASK24: u32 = (1u32 << 24) - 1;
    let mut anchors: Vec<(usize, u32)> = Vec::new();
    let (mut fwd, mut rev, mut valid) = (0u32, 0u32, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        let code = match b.to_ascii_uppercase() {
            b'A' => 0u32,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                valid = 0;
                continue;
            }
        };
        fwd = ((fwd << 2) | code) & MASK24;
        rev = (rev >> 2) | ((3 - code) << 22);
        valid += 1;
        if valid >= 12 {
            let canon = fwd.min(rev);
            let p2 = (canon & 0xF) * 0x0011_1111; // covers both period-1 and period-2 12-mers
            if canon != p2 && mix64(u64::from(canon)).trailing_zeros() >= 9 {
                anchors.push((i - 5, canon)); // center of seq[i-11..=i]
            }
        }
    }
    let mut out = vec![1.0; seq.len()];
    let Some(&(first_pos, first_c)) = anchors.first() else {
        return out;
    };
    out[..first_pos].fill(region_mult((1u64 << 63) | u64::from(first_c), sd));
    for w in anchors.windows(2) {
        let ((p0, c0), (p1, c1)) = (w[0], w[1]);
        let key = (u64::from(c0.min(c1)) << 24) | u64::from(c0.max(c1));
        out[p0..p1].fill(region_mult(key, sd));
    }
    let &(last_pos, last_c) = anchors.last().unwrap_or(&(first_pos, first_c));
    out[last_pos..].fill(region_mult((1u64 << 63) | u64::from(last_c), sd));
    out
}

/// Maximum number of repeat units added by a single geometric gain slip.
const MAX_GEOM_GAIN_UNITS: usize = 12;

/// Whole-unit slip model of the native adapters (`repeat_slip_*`, `repeat_gain_*`, `repeat_slip_scale`,
/// `repeat_slip_multi`, `repeat_slip_geom`, `repeat_slip_locus_sd`, `repeat_slip_bias_sd`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SlipModel {
    /// (loss, gain) per period 2, 3, 4-6.
    pub rates: [(f64, f64); 3],
    /// Rates per unit (a run of n units: 1 - (1 - r)^n) instead of per run.
    pub per_unit: bool,
    /// Per-unit rates count at most this many units (real ONT slip shares level off); 0: no cap.
    pub units_max: u32,
    /// Per-unit rates skip a run's first this many units (real `PacBio` dinucleotide slips start near 8 units); 0: none.
    pub units_free: u32,
    /// Share of slip events that move two units instead of one (runs of >= 3 units); 0: off, no draw.
    pub multi: f64,
    /// Geometric continuation probability in (0, 1) for slip size 1 + Geom(1 - geom) units (mutually exclusive with
    /// `multi`); 0: off, no draw.
    pub geom: f64,
    /// Lognormal sd of a per-locus rate multiplier (mean 1), fixed by a hash of 8 bp of flank on each side of the run
    /// (not the run), so every read and both alleles of a locus share it; 0: off.
    pub locus_sd: f64,
    /// Log-odds sd of a per-locus directional (loss vs gain) slip bias, fixed by a flank hash while preserving
    /// `loss + gain`; 0: off.
    pub bias_sd: f64,
}

/// Deterministic N(0, 1) from the bytes of a run and its flanks (Box-Muller on SHA-256 halves).
#[expect(clippy::cast_precision_loss, reason = "53-bit uniforms")]
fn locus_z(context: &[u8]) -> f64 {
    use sha2::{Digest, Sha256};
    let h = Sha256::digest(context);
    let word = |k: usize| u64::from_le_bytes(h[k..k + 8].try_into().unwrap_or([0; 8])) >> 11;
    let (u1, u2) = (
        (word(0) as f64 + 0.5) / (1u64 << 53) as f64,
        (word(8) as f64) / (1u64 << 53) as f64,
    );
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// (loss, gain) probability of the run `seq[start..end]` at period `p` under `m`.
#[expect(clippy::cast_precision_loss, reason = "run lengths << 2^52")]
pub(super) fn run_probs(
    m: &SlipModel,
    seq: &[u8],
    start: usize,
    end: usize,
    p: usize,
) -> (f64, f64) {
    let (mut rl, mut rg) = m.rates[(p - 2).min(2)];
    if m.locus_sd > 0.0 {
        // keyed on the flanks only: both alleles of a locus (any run length) share its slip level
        let ctx = [
            &seq[start.saturating_sub(8)..start],
            &seq[end..(end + 8).min(seq.len())],
        ]
        .concat();
        let mult = (m.locus_sd * locus_z(&ctx) - m.locus_sd * m.locus_sd / 2.0).exp();
        (rl, rg) = ((rl * mult).min(1.0), (rg * mult).min(1.0));
    }
    if m.bias_sd > 0.0 && rl > 0.0 && rg > 0.0 {
        // keyed on flanks with a distinct prefix: tilts loss vs gain while keeping rl + rg unchanged
        let bctx = [
            b"bias:".as_slice(),
            &seq[start.saturating_sub(8)..start],
            &seq[end..(end + 8).min(seq.len())],
        ]
        .concat();
        let tot = rl + rg;
        let shift = (m.bias_sd * locus_z(&bctx)).exp();
        let (wl, wg) = (rl * shift, rg / shift);
        (rl, rg) = (tot * wl / (wl + wg), tot * wg / (wl + wg));
    }
    if !m.per_unit {
        let sum = rl + rg;
        return if sum > 1.0 {
            (rl / sum, rg / sum)
        } else {
            (rl, rg)
        };
    }
    let mut units = ((end - start) as f64 / p as f64).floor();
    units = (units - f64::from(m.units_free)).max(0.0);
    if m.units_max > 0 {
        units = units.min(f64::from(m.units_max));
    }
    let (pl, pg) = (1.0 - (1.0 - rl).powf(units), 1.0 - (1.0 - rg).powf(units));
    let sum = pl + pg;
    if sum > 1.0 {
        (pl / sum, pg / sum)
    } else {
        (pl, pg)
    }
}

/// Copy of `seq` where each exact tandem repeat run of period 2-6 and >= `REPEAT_MIN_BP` loses or gains whole units
/// under `m` (`run_probs`): one draw per run (none when both probabilities are 0), plus one for the size when
/// `m.multi` > 0 or `m.geom` > 0 and a slip happened; units are removed or repeated at the run's end. Runs are counted
/// at their primitive period and do not overlap.
pub(super) fn slip_units(seq: &[u8], m: &SlipModel, rng: &mut crate::rng::Stream) -> Vec<u8> {
    let (drop, gain) = slip_ops(seq, m, rng);
    splice(seq, &drop, gain)
}

/// The whole-unit slips of a native adapter (`repeat_slip_*`) on a read: the same edits on its bases and, position for
/// position, on its qualities (an inserted unit repeats its source qualities). For reads an adapter did not slip
/// (background, external simulators).
pub fn slip_read(
    seq: &[u8],
    qual: &[u8],
    m: &SlipModel,
    rng: &mut crate::rng::Stream,
) -> (Vec<u8>, Vec<u8>) {
    let (drop, gain) = slip_ops(seq, m, rng);
    (splice(seq, &drop, gain.clone()), splice(qual, &drop, gain))
}

/// The edits of [`slip_units`]: bases to drop and `(run end, unit_bp, reps)` copies to insert; draws as documented there.
type SlipOps = (Vec<bool>, Vec<(usize, usize, usize)>);
fn slip_ops(seq: &[u8], m: &SlipModel, rng: &mut crate::rng::Stream) -> SlipOps {
    let mut drop = vec![false; seq.len()];
    let mut taken = vec![false; seq.len()];
    let mut gain = Vec::new(); // (run end, unit_bp, reps): repeat seq[end - unit_bp..end] reps times before seq[end]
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
                if let Some((loss, units)) =
                    slip_event(m, run_probs(m, seq, start, j, p), j - start, p, rng)
                {
                    if loss {
                        let bp = units * p;
                        drop[j - bp..j].iter_mut().for_each(|d| *d = true);
                    } else if m.geom > 0.0 {
                        gain.push((j, p, units));
                    } else {
                        gain.push((j, units * p, 1));
                    }
                }
            }
            i = j + 1;
        }
    }
    (drop, gain)
}

/// One run's slip: `Some((is_loss, units))` or `None`. One draw when `lose + add` > 0, a second for the size when
/// `m.multi` > 0 (runs of >= 3 units) or `m.geom` > 0 and a slip happened.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "non-negative floor capped to MAX_GEOM_GAIN_UNITS / run units (<< 2^52)"
)]
fn slip_event(
    m: &SlipModel,
    (lose, add): (f64, f64),
    run_bp: usize,
    p: usize,
    rng: &mut crate::rng::Stream,
) -> Option<(bool, usize)> {
    if lose + add <= 0.0 {
        return None;
    }
    let u = rng.unit_f64();
    if u >= lose + add {
        return None;
    }
    let is_loss = u < lose;
    let units = if m.geom > 0.0 {
        // ponytail: geometric gain size capped at MAX_GEOM_GAIN_UNITS; upgrade: empirical large-event tail
        let v = rng.unit_f64().max(f64::MIN_POSITIVE);
        let extra = (v.ln() / m.geom.ln()).floor().max(0.0);
        let max_u = if is_loss {
            run_bp.div_euclid(p).saturating_sub(1).max(1)
        } else {
            MAX_GEOM_GAIN_UNITS
        };
        (1 + extra.min(max_u as f64) as usize).min(max_u)
    } else if m.multi > 0.0 && run_bp >= 3 * p && rng.unit_f64() < m.multi {
        2
    } else {
        1
    };
    Some((is_loss, units))
}

/// `seq` without the `drop` bases and with each `(end, unit_bp, reps)` copy of `seq[end - unit_bp..end]` inserted
/// `reps` times before `seq[end]`.
fn splice(seq: &[u8], drop: &[bool], mut gain: Vec<(usize, usize, usize)>) -> Vec<u8> {
    gain.sort_unstable();
    let extra: usize = gain.iter().map(|g| g.1 * g.2).sum();
    let mut out = Vec::with_capacity(seq.len() + extra);
    let mut g = gain.iter().peekable();
    for (k, (&b, &d)) in seq.iter().zip(drop).enumerate() {
        while let Some(&&(end, unit_bp, reps)) = g.peek() {
            if end != k {
                break;
            }
            for _ in 0..reps {
                out.extend_from_slice(&seq[end - unit_bp..end]);
            }
            g.next();
        }
        if !d {
            out.push(b);
        }
    }
    for &(end, unit_bp, reps) in g {
        for _ in 0..reps {
            out.extend_from_slice(&seq[end - unit_bp..end]);
        }
    }
    out
}

/// Per-read context tables and scaled rates for [`super::NativeBasic::with_errors_scaled`].
struct ErrorCtx<'a> {
    err_rate: f64,
    ins_rate: f64,
    del_rate: f64,
    rep_del: Option<f64>,
    rep_ins: Option<f64>,
    per_run: bool,
    hp_scale: f64,
    runs: Option<Vec<bool>>,
    hps: Option<(&'a Homopolymer, Vec<usize>)>,
    reps: Option<Vec<usize>>,
    reg: Option<Vec<f64>>,
}

impl super::NativeBasic {
    /// Copy `bases` applying deletions, substitutions, insertions, and context-aware error rates.
    #[cfg(test)]
    pub(super) fn with_errors(&self, bases: &[u8], rng: &mut crate::rng::Stream) -> Vec<u8> {
        self.with_errors_scaled(bases, None, rng).0
    }

    /// Core error pass with optional per-read scalar multipliers; also returns `region_mults` when
    /// `out` stayed byte-identical to `bases` so `context_quals` can reuse it without rescanning.
    pub(super) fn with_errors_scaled(
        &self,
        bases: &[u8],
        sc: Option<super::params::ReadScale>,
        rng: &mut crate::rng::Stream,
    ) -> (Vec<u8>, Option<Vec<f64>>) {
        let cap = |r: f64, g: f64| (r * g).min(1.0);
        let (err_rate, ins_rate, del_rate) =
            sc.map_or((self.error_rate, self.ins_rate, self.del_rate), |s| {
                (
                    cap(self.error_rate, s.sub),
                    cap(self.ins_rate, s.indel),
                    cap(self.del_rate, s.indel),
                )
            });
        let &(rep_del, rep_ins, ref hp_del, ref slip, rr, per_run) = &self.repeat_rates;
        let rep_del = rep_del.map(|r| sc.map_or(r, |s| cap(r, s.indel)));
        let rep_ins = rep_ins.map(|r| sc.map_or(r, |s| cap(r, s.indel)));
        let slipped = slip.map(|m| slip_units(bases, &sc.map_or(m, |s| s.scale_slip(m)), rng));
        let bases = slipped.as_deref().unwrap_or(bases);
        // ponytail: degraded reads share one extra insertion rate in every G/C run; upgrade: a fitted
        // substitution / deletion share
        let degrades = (self.gc_run_ins > 0.0 || self.gc_run_derail > 0.0)
            && (self.gc_run_read_frac >= 1.0 || rng.unit_f64() < self.gc_run_read_frac);
        let runs = degrades.then(|| gc_runs(bases, self.gc_run_bp, self.gc_run_ins_after));
        let hps = hp_del.as_ref().map(|h| (h, h.runs(bases)));
        let hp_min = hp_del.as_ref().and_then(|h| h.repeat_min).unwrap_or(3);
        let reuse_hp = hps
            .as_ref()
            .filter(|(h, _)| h.min_stored() <= hp_min)
            .map(|(_, r)| r.as_slice());
        let reps = rep_del
            .or(rep_ins)
            .map(|_| tandem_repeats(bases, hp_del.as_ref(), reuse_hp));
        let reg = (rr.reg_sd > 0.0).then(|| region_mults(bases, rr.reg_sd));
        let ctx = ErrorCtx {
            err_rate,
            ins_rate,
            del_rate,
            rep_del,
            rep_ins,
            per_run,
            hp_scale: sc.map_or(1.0, |s| s.hp),
            runs,
            hps,
            reps,
            reg,
        };
        let (out, edited) = self.apply_errors(bases, &ctx, rng);
        (out, (!edited).then_some(ctx.reg).flatten())
    }

    fn apply_errors(
        &self,
        bases: &[u8],
        ctx: &ErrorCtx<'_>,
        rng: &mut crate::rng::Stream,
    ) -> (Vec<u8>, bool) {
        let mut out = Vec::with_capacity(bases.len());
        let rep_len = |i: usize| ctx.reps.as_ref().map_or(0, |r| r[i]);
        let rep_rate = |r: Option<f64>, i: usize| repeat_rate(r, rep_len(i), ctx.per_run);
        let scale = |r: f64, i: usize| ctx.reg.as_ref().map_or(r, |m| r * m[i]);
        let scale_hp = |r: f64| (r * ctx.hp_scale).min(1.0);
        let hp_rate = |i: usize| {
            ctx.hps
                .as_ref()
                .and_then(|(h, r)| h.del_at(r[i], rep_len(i)))
                .map(scale_hp)
        };
        let hp_ins = |i: usize| {
            ctx.hps
                .as_ref()
                .and_then(|(h, r)| h.ins_at(r[i]))
                .map(scale_hp)
        };
        let in_run = |i: usize| ctx.runs.as_ref().is_some_and(|r| r[i]);
        let (mut it, mut edited) = (bases.iter().enumerate(), false);
        while let Some((i, &b)) = it.next() {
            if self.gc_run_derail > 0.0 && in_run(i) && rng.unit_f64() < self.gc_run_derail {
                // ponytail: uniform ACGT after the derail point; upgrade: a fitted junk composition / length
                out.extend(
                    (i..bases.len()).map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]),
                );
                edited = true;
                break;
            }
            let in_rep = rep_len(i) > 0;
            let del = hp_rate(i).map_or_else(
                || rep_rate(ctx.rep_del, i).unwrap_or_else(|| scale(ctx.del_rate, i)),
                |r| if in_rep { r } else { scale(r, i) },
            );
            if (ctx.del_rate > 0.0 || del > 0.0) && rng.unit_f64() < del {
                self.indel_len.delete(&mut it, rng);
                edited = true;
                continue;
            }
            if ctx.err_rate > 0.0 && rng.unit_f64() < scale(ctx.err_rate, i) {
                self.indel_len.substitute(&mut out, b, &mut it, rng);
                edited = true;
            } else {
                out.push(b);
            }
            if let Some(r) = hp_ins(i).filter(|_| !in_rep)
                && rng.unit_f64() < scale(r, i)
            {
                self.indel_len.insert(&mut out, Some(b), rng);
                edited = true;
            }
            let ins = rep_rate(ctx.rep_ins, i).unwrap_or_else(|| scale(ctx.ins_rate, i));
            if (ctx.ins_rate > 0.0 || ins > 0.0) && rng.unit_f64() < ins {
                self.indel_len.insert(&mut out, None, rng);
                edited = true;
            }
            if self.gc_run_ins > 0.0 && in_run(i) && rng.unit_f64() < self.gc_run_ins {
                out.push(b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]);
                edited = true;
            }
        }
        (out, edited)
    }
}
