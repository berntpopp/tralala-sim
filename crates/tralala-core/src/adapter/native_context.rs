//! Sequence-context masks for the native adapter's per-base error rates (tandem repeats, homopolymers, G/C runs).

use super::precomp::{
    NativeScratch, SliceRef, ZCache, fill_periods, fill_region_mults_direct,
    fill_tandem_repeats_from_per,
};

/// Fill `out` per base of `seq`: run length inside a homopolymer run of at least `min` bases (else 0).
pub(super) fn fill_homopolymer_runs(seq: &[u8], min: usize, out: &mut Vec<usize>) {
    let n = seq.len();
    out.clear();
    out.resize(n, 0);
    let mut i = 0;
    while i < n {
        let b = seq[i];
        let mut j = i + 1;
        while j < n && seq[j] == b {
            j += 1;
        }
        let len = j - i;
        if len >= min {
            out[i..j].fill(len);
        }
        i = j;
    }
}

/// Fill `out` per base of `seq`: inside a G/C run of at least `run_bp` bases, past its first `skip` bases.
pub(super) fn fill_gc_runs(seq: &[u8], run_bp: usize, skip: usize, out: &mut Vec<bool>) {
    let is_gc = |b: u8| matches!(b, b'G' | b'C' | b'g' | b'c');
    let n = seq.len();
    out.clear();
    out.resize(n, false);
    let mut i = 0;
    while i < n {
        if !is_gc(seq[i]) {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < n && is_gc(seq[j]) {
            j += 1;
        }
        if j - i >= run_bp && j - i > skip {
            out[i + skip..j].fill(true);
        }
        i = j;
    }
}

/// Per base of `seq`: inside a G/C run of at least `run_bp` bases, past its first `skip` bases.
pub(super) fn gc_runs(seq: &[u8], run_bp: usize, skip: usize) -> Vec<bool> {
    let mut out = Vec::new();
    fill_gc_runs(seq, run_bp, skip, &mut out);
    out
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

    /// Fill `out` with the run length of every base (0 for none).
    pub(super) fn fill_runs(&self, seq: &[u8], out: &mut Vec<usize>) {
        fill_homopolymer_runs(seq, self.min_stored(), out);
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
pub(super) const REPEAT_MIN_BP: usize = 12;

/// A repeat rate at a base inside a repeat of `len` bp (0: outside, `None`): per base, or with `per_run`
/// (`repeat_indel_scale = "run"`) per run, spread over its bases.
#[expect(clippy::cast_precision_loss, reason = "repeat lengths << 2^52")]
pub(super) fn repeat_rate(rate: Option<f64>, len: usize, per_run: bool) -> Option<f64> {
    rate.filter(|_| len > 0)
        .map(|r| if per_run { r / len as f64 } else { r })
}

/// `SplitMix64` finalizer (with Weyl offset so `mix64(0) != 0`) for deterministic sequence-anchored region hashes.
pub(super) fn mix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Mean-1 lognormal multiplier (capped at 8) for a sequence-anchored region key.
#[expect(clippy::cast_precision_loss, reason = "53-bit uniforms")]
pub(super) fn region_mult(key: u64, sd: f64) -> f64 {
    let h1 = mix64(key);
    let h2 = mix64(key ^ 0xD1B5_4A32_D192_ED03);
    let u1 = ((h1 >> 11) as f64 + 0.5) / (1u64 << 53) as f64;
    let u2 = (h2 >> 11) as f64 / (1u64 << 53) as f64;
    let z = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
    (sd * z - 0.5 * sd * sd).exp().min(8.0)
}

#[cfg(test)]
pub(super) fn region_mults(seq: &[u8], sd: f64) -> Vec<f64> {
    let (mut anchors, mut out) = (Vec::new(), Vec::new());
    fill_region_mults_direct(seq, sd, &mut anchors, &mut out);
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
pub(super) fn locus_z(context: &[u8]) -> f64 {
    use sha2::{Digest, Sha256};
    let h = Sha256::digest(context);
    let word = |k: usize| u64::from_le_bytes(h[k..k + 8].try_into().unwrap_or([0; 8])) >> 11;
    let (u1, u2) = (
        (word(0) as f64 + 0.5) / (1u64 << 53) as f64,
        (word(8) as f64) / (1u64 << 53) as f64,
    );
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// (loss, gain) probability of the run `seq[start..end]` at period `p` under `m`, using `z_cache`.
#[expect(clippy::cast_precision_loss, reason = "run lengths << 2^52")]
fn run_probs_cached(
    m: &SlipModel,
    seq: &[u8],
    (start, end, p): (usize, usize, usize),
    z_cache: &mut ZCache,
) -> (f64, f64) {
    let (mut rl, mut rg) = m.rates[(p - 2).min(2)];
    let left = &seq[start.saturating_sub(8)..start];
    let right = &seq[end..(end + 8).min(seq.len())];
    if m.locus_sd > 0.0 {
        let mut buf = [0u8; 16];
        buf[..left.len()].copy_from_slice(left);
        buf[left.len()..left.len() + right.len()].copy_from_slice(right);
        let z = z_cache.get_or_compute(&buf[..left.len() + right.len()]);
        let mult = (m.locus_sd * z - m.locus_sd * m.locus_sd / 2.0).exp();
        (rl, rg) = ((rl * mult).min(1.0), (rg * mult).min(1.0));
    }
    if m.bias_sd > 0.0 && rl > 0.0 && rg > 0.0 {
        let mut buf = [0u8; 21];
        buf[..5].copy_from_slice(b"bias:");
        buf[5..5 + left.len()].copy_from_slice(left);
        buf[5 + left.len()..5 + left.len() + right.len()].copy_from_slice(right);
        let z = z_cache.get_or_compute(&buf[..5 + left.len() + right.len()]);
        let tot = rl + rg;
        let shift = (m.bias_sd * z).exp();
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

#[cfg(test)]
pub(super) fn run_probs(
    m: &SlipModel,
    seq: &[u8],
    start: usize,
    end: usize,
    p: usize,
) -> (f64, f64) {
    let mut cache = ZCache::default();
    run_probs_cached(m, seq, (start, end, p), &mut cache)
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
    let mut scratch = NativeScratch::default();
    let has_drop = collect_slips(seq, (m, false), None, &mut scratch, rng).0;
    if !has_drop && scratch.gain.is_empty() {
        return (seq.to_vec(), qual.to_vec());
    }
    let (mut s_out, mut q_out) = (Vec::new(), Vec::new());
    splice_into(seq, has_drop, &scratch, &mut s_out);
    splice_into(qual, has_drop, &scratch, &mut q_out);
    (s_out, q_out)
}

/// Direct scan of exact `>= REPEAT_MIN_BP` runs at period `p` in `seq`.
fn scan_period_runs(seq: &[u8], p: usize, mut cb: impl FnMut(usize, usize)) {
    let n = seq.len();
    let mut i = p;
    while i < n {
        if seq[i] != seq[i - p] {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < n && seq[j] == seq[j - p] {
            j += 1;
        }
        let start = i - p;
        if j - start >= REPEAT_MIN_BP {
            cb(start, j);
        }
        i = j + 1;
    }
}

/// Collect slips into `scratch` (and optionally populate `scratch.per` when `need_per`).
/// Returns `(has_drop, per_any)`.
fn collect_slips(
    seq: &[u8],
    (m, need_per): (&SlipModel, bool),
    sr: Option<SliceRef<'_>>,
    scratch: &mut NativeScratch,
    rng: &mut crate::rng::Stream,
) -> (bool, bool) {
    let (mut has_drop, mut per_any) = (false, false);
    let (mut taken_ready, mut drop_ready) = (false, false);
    scratch.gain.clear();
    let mut handle = |start: usize, end: usize, p: usize, scratch: &mut NativeScratch| {
        if need_per {
            if !per_any {
                scratch.per.clear();
                scratch.per.resize(seq.len(), 0);
                per_any = true;
            }
            scratch.per[start..end].fill(u8::try_from(p).unwrap_or(6));
        }
        let unit = &seq[start..start + p];
        if !(1..p).all(|q| !p.is_multiple_of(q) || unit[q..] != unit[..p - q]) {
            return;
        }
        if !taken_ready {
            scratch.reset_taken(seq.len());
            taken_ready = true;
        }
        if scratch.any_taken(start, end) {
            return;
        }
        scratch.mark_taken(start, end);
        let probs = run_probs_cached(m, seq, (start, end, p), &mut scratch.z_cache);
        if let Some((loss, units)) = slip_event(m, probs, end - start, p, rng) {
            if loss {
                if !drop_ready {
                    scratch.reset_drop(seq.len());
                    drop_ready = true;
                }
                scratch.mark_drop(end - units * p, end);
                has_drop = true;
            } else if m.geom > 0.0 {
                scratch.gain.push((end, p, units));
            } else {
                scratch.gain.push((end, units * p, 1));
            }
        }
    };
    for p in (2..=6).rev() {
        if let Some(sref) = sr.filter(SliceRef::usable) {
            sref.for_each_run(p, |s, e| handle(s, e, p, scratch));
        } else {
            scan_period_runs(seq, p, |s, e| handle(s, e, p, scratch));
        }
    }
    scratch.gain.sort_unstable();
    (has_drop, per_any)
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

/// Write `seq` without dropped bases and with each sorted `(end, unit_bp, reps)` insertion into `out`.
fn splice_into(seq: &[u8], has_drop: bool, scratch: &NativeScratch, out: &mut Vec<u8>) {
    let extra: usize = scratch.gain.iter().map(|g| g.1 * g.2).sum();
    out.clear();
    out.reserve(seq.len() + extra);
    let mut g = scratch.gain.iter().peekable();
    for (k, &b) in seq.iter().enumerate() {
        while let Some(&&(end, unit_bp, reps)) = g.peek() {
            if end != k {
                break;
            }
            for _ in 0..reps {
                out.extend_from_slice(&seq[end - unit_bp..end]);
            }
            g.next();
        }
        if !has_drop || !scratch.is_dropped(k) {
            out.push(b);
        }
    }
    for &(end, unit_bp, reps) in g {
        for _ in 0..reps {
            out.extend_from_slice(&seq[end - unit_bp..end]);
        }
    }
}

/// Per-read context tables and scaled rates for [`super::NativeBasic::with_errors_scaled_scratch`].
struct ErrorCtx<'a> {
    err_rate: f64,
    ins_rate: f64,
    del_rate: f64,
    rep_del: Option<f64>,
    rep_ins: Option<f64>,
    per_run: bool,
    hp_scale: f64,
    runs: Option<&'a [bool]>,
    hps: Option<(&'a Homopolymer, &'a [usize])>,
    reps: Option<&'a [usize]>,
    reg: Option<&'a [f64]>,
}

impl super::NativeBasic {
    /// Copy `bases` applying deletions, substitutions, insertions, and context-aware error rates.
    #[cfg(test)]
    pub(super) fn with_errors(&self, bases: &[u8], rng: &mut crate::rng::Stream) -> Vec<u8> {
        let mut scratch = NativeScratch::default();
        self.with_errors_scaled_scratch(bases, (None, None), &mut scratch, rng)
            .0
    }

    #[cfg(test)]
    pub(super) fn with_errors_scaled(
        &self,
        bases: &[u8],
        sc: Option<super::params::ReadScale>,
        rng: &mut crate::rng::Stream,
    ) -> (Vec<u8>, Option<Vec<f64>>) {
        let mut scratch = NativeScratch::default();
        let (out, reused_reg, _) =
            self.with_errors_scaled_scratch(bases, (sc, None), &mut scratch, rng);
        (out, reused_reg.then_some(scratch.reg))
    }

    pub(super) fn qual_needs_periods(&self) -> bool {
        self.qual_bins
            .as_ref()
            .is_some_and(|b| b.2.iter().any(|&m| m > 1.0))
    }

    /// Core error pass with optional per-read scalar multipliers, precomp slice, and reusable
    /// `scratch`. Returns `(out, reused_reg, reused_per)` where `reused_reg` indicates `scratch.reg`
    /// stays valid for `out` and `reused_per = Some(any)` indicates `scratch.per` stays valid.
    #[expect(
        clippy::too_many_lines,
        reason = "single scratch-borrowing pipeline from slips through context masks to apply_errors"
    )]
    pub(super) fn with_errors_scaled_scratch(
        &self,
        bases: &[u8],
        (sc, sr): (Option<super::params::ReadScale>, Option<SliceRef<'_>>),
        scratch: &mut NativeScratch,
        rng: &mut crate::rng::Stream,
    ) -> (Vec<u8>, bool, Option<bool>) {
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
        let need_reps = rep_del.is_some() || rep_ins.is_some();
        let need_per = need_reps || self.qual_needs_periods();
        let (slipped_buf, active_sr, mut per_state) = if let Some(m) = slip {
            let m_sc = sc.map_or(*m, |s| s.scale_slip(*m));
            let (has_drop, per_any) = collect_slips(bases, (&m_sc, need_per), sr, scratch, rng);
            if has_drop || !scratch.gain.is_empty() {
                let mut buf = std::mem::take(&mut scratch.slipped);
                splice_into(bases, has_drop, scratch, &mut buf);
                (Some(buf), None, None)
            } else {
                (None, sr, need_per.then_some(per_any))
            }
        } else {
            (None, sr, None)
        };
        let seq = slipped_buf.as_deref().unwrap_or(bases);
        // ponytail: degraded reads share one extra insertion rate in every G/C run; upgrade: a fitted
        // substitution / deletion share
        let degrades = (self.gc_run_ins > 0.0 || self.gc_run_derail > 0.0)
            && (self.gc_run_read_frac >= 1.0 || rng.unit_f64() < self.gc_run_read_frac);
        if degrades {
            fill_gc_runs(
                seq,
                self.gc_run_bp,
                self.gc_run_ins_after,
                &mut scratch.runs,
            );
        }
        if let Some(h) = hp_del {
            h.fill_runs(seq, &mut scratch.hps);
        }
        if need_per && per_state.is_none() {
            per_state = Some(fill_periods(seq, active_sr, &mut scratch.per));
        }
        let hp_min = hp_del.as_ref().and_then(|h| h.repeat_min).unwrap_or(3);
        let has_reps = need_reps && per_state == Some(true);
        if has_reps {
            let reuse_hp = hp_del
                .as_ref()
                .filter(|h| h.min_stored() <= hp_min)
                .map(|_| scratch.hps.as_slice());
            fill_tandem_repeats_from_per(&scratch.per, hp_min, reuse_hp, seq, &mut scratch.reps);
        }
        let has_reg = rr.reg_sd > 0.0;
        if has_reg {
            if let Some(sref) = active_sr.filter(SliceRef::usable) {
                sref.fill_region_mults(rr.reg_sd, &mut scratch.reg);
            } else {
                fill_region_mults_direct(seq, rr.reg_sd, &mut scratch.anchors, &mut scratch.reg);
            }
        }
        let ctx = ErrorCtx {
            err_rate,
            ins_rate,
            del_rate,
            rep_del,
            rep_ins,
            per_run,
            hp_scale: sc.map_or(1.0, |s| s.hp),
            runs: degrades.then_some(scratch.runs.as_slice()),
            hps: hp_del.as_ref().map(|h| (h, scratch.hps.as_slice())),
            reps: has_reps.then_some(scratch.reps.as_slice()),
            reg: has_reg.then_some(scratch.reg.as_slice()),
        };
        let (out, edited) = self.apply_errors(seq, &ctx, rng);
        if let Some(buf) = slipped_buf {
            scratch.slipped = buf;
        }
        (
            out,
            !edited && has_reg,
            (!edited).then_some(per_state).flatten(),
        )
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
