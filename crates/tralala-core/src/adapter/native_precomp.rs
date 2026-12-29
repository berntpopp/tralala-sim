//! Per-haplotype repeat/anchor precomputation, content-keyed `locus_z` memo, and reusable per-job
//! scratch buffers for [`super::NativeBasic`].

use super::context::{REPEAT_MIN_BP, locus_z, mix64, region_mult};
use super::revcomp_into;

/// Power-of-two size of the direct-mapped content-keyed `locus_z` memo (no `HashMap`).
const Z_CACHE_LEN: usize = 1024;
const Z_EMPTY_LEN: u8 = u8::MAX;

#[derive(Debug, Clone, Copy)]
struct ZEntry {
    key: [u8; 21],
    len: u8,
    val: f64,
}

impl Default for ZEntry {
    fn default() -> Self {
        Self {
            key: [0; 21],
            len: Z_EMPTY_LEN,
            val: 0.0,
        }
    }
}

/// Direct-mapped, deterministic content-keyed cache for `locus_z(ctx)` (`ctx.len() <= 21`).
#[derive(Debug, Default)]
pub(super) struct ZCache {
    slots: Vec<ZEntry>,
}

impl ZCache {
    pub(super) fn get_or_compute(&mut self, ctx: &[u8]) -> f64 {
        if ctx.len() > 21 {
            return locus_z(ctx);
        }
        if self.slots.is_empty() {
            self.slots.resize(Z_CACHE_LEN, ZEntry::default());
        }
        let mut h = ctx.len() as u64;
        for &b in ctx {
            h = h.wrapping_mul(0x100_0000_01B3) ^ u64::from(b);
        }
        let idx = usize::try_from(mix64(h)).unwrap_or(0) & (Z_CACHE_LEN - 1);
        let len_u8 = u8::try_from(ctx.len()).unwrap_or(21);
        let slot = &mut self.slots[idx];
        if slot.len == len_u8 && &slot.key[..ctx.len()] == ctx {
            return slot.val;
        }
        let val = locus_z(ctx);
        slot.key[..ctx.len()].copy_from_slice(ctx);
        slot.len = len_u8;
        slot.val = val;
        val
    }
}

/// Reusable per-job scratch buffers (eliminates per-read `Vec` allocations).
#[derive(Debug, Default)]
pub(super) struct NativeScratch {
    pub(super) per: Vec<u8>,
    pub(super) reps: Vec<usize>,
    pub(super) hps: Vec<usize>,
    pub(super) runs: Vec<bool>,
    pub(super) reg: Vec<f64>,
    pub(super) anchors: Vec<(usize, u32)>,
    taken_gen: Vec<u32>,
    taken_epoch: u32,
    drop_gen: Vec<u32>,
    drop_epoch: u32,
    pub(super) gain: Vec<(usize, usize, usize)>,
    pub(super) slipped: Vec<u8>,
    pub(super) ctx_read: Vec<u8>,
    pub(super) z_cache: ZCache,
}

impl NativeScratch {
    pub(super) fn reset_taken(&mut self, len: usize) {
        bump_epoch(&mut self.taken_gen, &mut self.taken_epoch, len);
    }

    pub(super) fn any_taken(&self, start: usize, end: usize) -> bool {
        let ep = self.taken_epoch;
        self.taken_gen[start..end].contains(&ep)
    }

    pub(super) fn mark_taken(&mut self, start: usize, end: usize) {
        self.taken_gen[start..end].fill(self.taken_epoch);
    }

    pub(super) fn reset_drop(&mut self, len: usize) {
        bump_epoch(&mut self.drop_gen, &mut self.drop_epoch, len);
    }

    pub(super) fn mark_drop(&mut self, start: usize, end: usize) {
        self.drop_gen[start..end].fill(self.drop_epoch);
    }

    pub(super) fn is_dropped(&self, idx: usize) -> bool {
        self.drop_gen[idx] == self.drop_epoch
    }
}

fn bump_epoch(buf: &mut Vec<u32>, epoch: &mut u32, len: usize) {
    if *epoch == u32::MAX {
        buf.fill(0);
        *epoch = 1;
    } else {
        *epoch += 1;
    }
    if buf.len() < len {
        buf.resize(len, 0);
    }
}

/// Sparse per-haplotype precomputation: maximal exact `>= 12 bp` runs for periods 2..=6 and
/// canonical 12-mer anchors for `region_mults`. Memory is O(#runs + #anchors), never flat O(L).
#[derive(Debug)]
pub(super) struct HapPrecomp {
    /// True iff every base is uppercase `A/C/G/T/N` (`revcomp` is a bijection on those 5 symbols).
    acgtn_only: bool,
    /// Maximal exact period-`p` runs `(start, end)` with `end - start >= 12`, indexed by `p - 2`.
    runs: [Vec<(u32, u32)>; 5],
    /// Canonical 12-mer anchors `(center_pos, canon_code)` for `region_mults`.
    anchors: Vec<(u32, u32)>,
}

impl HapPrecomp {
    pub(super) fn build(seq: &[u8], need_runs: bool, need_reg: bool) -> Option<Self> {
        if (!need_runs && !need_reg) || seq.len() > u32::MAX as usize {
            return None;
        }
        let acgtn_only = seq
            .iter()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'));
        let runs = if need_runs {
            build_runs(seq)
        } else {
            Default::default()
        };
        let anchors = if need_reg {
            build_anchors(seq)
        } else {
            Vec::new()
        };
        Some(Self {
            acgtn_only,
            runs,
            anchors,
        })
    }

    pub(super) const fn usable(&self, plus: bool) -> bool {
        plus || self.acgtn_only
    }
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "caller checks seq.len() <= u32::MAX"
)]
fn build_runs(seq: &[u8]) -> [Vec<(u32, u32)>; 5] {
    let mut out: [Vec<(u32, u32)>; 5] = Default::default();
    let n = seq.len();
    for p in 2..=6 {
        let v = &mut out[p - 2];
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
                v.push((start as u32, j as u32));
            }
            i = j + 1;
        }
    }
    out
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "caller checks seq.len() <= u32::MAX"
)]
fn build_anchors(seq: &[u8]) -> Vec<(u32, u32)> {
    const MASK24: u32 = (1u32 << 24) - 1;
    let mut anchors = Vec::new();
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
            let p2 = (canon & 0xF) * 0x0011_1111;
            if canon != p2 && mix64(u64::from(canon)).trailing_zeros() >= 9 {
                anchors.push(((i - 5) as u32, canon));
            }
        }
    }
    anchors
}

/// View of a single read slice `[lo, hi)` (forward or reverse-complement) into a [`HapPrecomp`].
#[derive(Debug, Clone, Copy)]
pub(super) struct SliceRef<'a> {
    pub(super) precomp: &'a HapPrecomp,
    pub(super) lo: usize,
    pub(super) hi: usize,
    pub(super) plus: bool,
}

impl SliceRef<'_> {
    pub(super) const fn usable(&self) -> bool {
        self.precomp.usable(self.plus)
    }

    /// Visit every exact period-`p` run of length `>= 12 bp` within `[lo, hi)` in exact read
    /// left-to-right order (reversed on `-` strand), clipped to `[lo, hi)`.
    pub(super) fn for_each_run(&self, period: usize, mut cb: impl FnMut(usize, usize)) {
        if self.hi.saturating_sub(self.lo) < REPEAT_MIN_BP {
            return;
        }
        let runs = &self.precomp.runs[period - 2];
        let min_end = self.lo + REPEAT_MIN_BP;
        let first = runs.partition_point(|&(_, end)| (end as usize) < min_end);
        let slice = &runs[first..];
        let count =
            slice.partition_point(|&(start, _)| (start as usize) + REPEAT_MIN_BP <= self.hi);
        let cand = &slice[..count];
        let min_match = REPEAT_MIN_BP - period;
        let emit = |start: usize, end: usize, visit: &mut dyn FnMut(usize, usize)| {
            let lo_m = (start + period).max(self.lo + period);
            let hi_m = end.min(self.hi);
            if hi_m >= lo_m + min_match {
                if self.plus {
                    visit(lo_m - period - self.lo, hi_m - self.lo);
                } else {
                    visit(self.hi - hi_m, self.hi - (lo_m - period));
                }
            }
        };
        if self.plus {
            for &(start, end) in cand {
                emit(start as usize, end as usize, &mut cb);
            }
        } else {
            for &(start, end) in cand.iter().rev() {
                emit(start as usize, end as usize, &mut cb);
            }
        }
    }

    /// Fill `out` with exact `region_mults` for `[lo, hi)` in `O(#anchors_in_slice)`, preserving
    /// the 0-anchor `1.0` rule and exact edge-block keying on both strands.
    pub(super) fn fill_region_mults(&self, sd: f64, out: &mut Vec<f64>) {
        let len = self.hi - self.lo;
        out.clear();
        if len < 12 {
            out.resize(len, 1.0);
            return;
        }
        let a_lo = self.lo + 6;
        let a_hi = self.hi - 6;
        let anchors = &self.precomp.anchors;
        let i0 = anchors.partition_point(|&(c, _)| (c as usize) < a_lo);
        let i1 = i0 + anchors[i0..].partition_point(|&(c, _)| (c as usize) <= a_hi);
        let slice = &anchors[i0..i1];
        if slice.is_empty() {
            out.resize(len, 1.0);
            return;
        }
        out.resize(len, 1.0);
        if self.plus {
            let (c0, k0) = slice[0];
            out[..c0 as usize - self.lo].fill(region_mult((1u64 << 63) | u64::from(k0), sd));
            for w in slice.windows(2) {
                let ((pa, ka), (pb, kb)) = (w[0], w[1]);
                let key = (u64::from(ka.min(kb)) << 24) | u64::from(ka.max(kb));
                out[pa as usize - self.lo..pb as usize - self.lo].fill(region_mult(key, sd));
            }
            let (cl, kl) = slice[slice.len() - 1];
            out[cl as usize - self.lo..].fill(region_mult((1u64 << 63) | u64::from(kl), sd));
        } else {
            let (c_last, k_last) = slice[slice.len() - 1];
            out[..self.hi - c_last as usize]
                .fill(region_mult((1u64 << 63) | u64::from(k_last), sd));
            for w in slice.windows(2) {
                let ((pa, ka), (pb, kb)) = (w[0], w[1]);
                let key = (u64::from(ka.min(kb)) << 24) | u64::from(ka.max(kb));
                out[self.hi - pb as usize..self.hi - pa as usize].fill(region_mult(key, sd));
            }
            let (c_first, k_first) = slice[0];
            out[self.hi - c_first as usize..]
                .fill(region_mult((1u64 << 63) | u64::from(k_first), sd));
        }
    }
}

/// Fill `out` with shortest period (2-6) of any exact tandem run of `>= REPEAT_MIN_BP` covering
/// each base (0 for none). Returns `true` iff at least one run was found (`out` untouched if false).
pub(super) fn fill_periods_direct(seq: &[u8], out: &mut Vec<u8>) -> bool {
    let n = seq.len();
    let mut any = false;
    for p in (2..=6_u8).rev() {
        let w = usize::from(p);
        let mut i = w;
        while i < n {
            if seq[i] != seq[i - w] {
                i += 1;
                continue;
            }
            let mut j = i + 1;
            while j < n && seq[j] == seq[j - w] {
                j += 1;
            }
            let start = i - w;
            if j - start >= REPEAT_MIN_BP {
                if !any {
                    out.clear();
                    out.resize(n, 0);
                    any = true;
                }
                out[start..j].fill(p);
            }
            i = j + 1;
        }
    }
    any
}

/// Fill `out` with shortest period (2-6) per base using precomp when available, else direct scan.
pub(super) fn fill_periods(seq: &[u8], sr: Option<SliceRef<'_>>, out: &mut Vec<u8>) -> bool {
    let Some(sref) = sr.filter(SliceRef::usable) else {
        return fill_periods_direct(seq, out);
    };
    let n = seq.len();
    let mut any = false;
    for p in (2..=6_u8).rev() {
        sref.for_each_run(usize::from(p), |start, end| {
            if !any {
                out.clear();
                out.resize(n, 0);
                any = true;
            }
            out[start..end].fill(p);
        });
    }
    any
}

/// Derive per-base tandem-repeat lengths from a non-empty `per` mask (`per[i] > 0`), masking out
/// homopolymer runs of length `>= hp_min`.
pub(super) fn fill_tandem_repeats_from_per(
    per: &[u8],
    hp_min: usize,
    existing_hp_runs: Option<&[usize]>,
    seq: &[u8],
    out: &mut Vec<usize>,
) {
    let n = per.len();
    out.clear();
    out.resize(n, 0);
    let mut i = 0;
    while i < n {
        if per[i] == 0 {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < n && per[j] != 0 {
            j += 1;
        }
        out[i..j].fill(j - i);
        i = j;
    }
    if let Some(runs) = existing_hp_runs {
        for (len, &run) in out.iter_mut().zip(runs) {
            if run >= hp_min {
                *len = 0;
            }
        }
    } else {
        let mut i = 0;
        while i < n {
            let b = seq[i];
            let mut j = i + 1;
            while j < n && seq[j] == b {
                j += 1;
            }
            if j - i >= hp_min {
                out[i..j].fill(0);
            }
            i = j;
        }
    }
}

/// Fill `out` with per-base regional flank error-rate multipliers (reusing `anchors` and `out`).
pub(super) fn fill_region_mults_direct(
    seq: &[u8],
    sd: f64,
    anchors: &mut Vec<(usize, u32)>,
    out: &mut Vec<f64>,
) {
    const MASK24: u32 = (1u32 << 24) - 1;
    anchors.clear();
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
            let p2 = (canon & 0xF) * 0x0011_1111;
            if canon != p2 && mix64(u64::from(canon)).trailing_zeros() >= 9 {
                anchors.push((i - 5, canon));
            }
        }
    }
    out.clear();
    out.resize(seq.len(), 1.0);
    let Some(&(first_pos, first_c)) = anchors.first() else {
        return;
    };
    out[..first_pos].fill(region_mult((1u64 << 63) | u64::from(first_c), sd));
    for w in anchors.windows(2) {
        let ((p0, c0), (p1, c1)) = (w[0], w[1]);
        let key = (u64::from(c0.min(c1)) << 24) | u64::from(c0.max(c1));
        out[p0..p1].fill(region_mult(key, sd));
    }
    let &(last_pos, last_c) = anchors.last().unwrap_or(&(first_pos, first_c));
    out[last_pos..].fill(region_mult((1u64 << 63) | u64::from(last_c), sd));
}

/// Borrowed mate slices and their haplotype slice refs without cloning or computing unused R2.
pub(super) fn prepare_mates<'a>(
    seq: &'a [u8],
    (s0, e0, rl): (usize, usize, usize),
    (paired, plus): (bool, bool),
    pre: Option<&'a HapPrecomp>,
    rc_buf: &'a mut Vec<u8>,
) -> (
    &'a [u8],
    &'a [u8],
    Option<SliceRef<'a>>,
    Option<SliceRef<'a>>,
) {
    let (head_lo, head_hi, tail_lo, tail_hi) = (s0, s0 + rl, e0 - rl, e0);
    let sr = |lo, hi, is_plus| {
        pre.map(|p| SliceRef {
            precomp: p,
            lo,
            hi,
            plus: is_plus,
        })
    };
    if paired || !plus {
        revcomp_into(&seq[tail_lo..tail_hi], rc_buf);
    }
    let head = &seq[head_lo..head_hi];
    if plus {
        let r2 = if paired { rc_buf.as_slice() } else { &[] };
        (
            head,
            r2,
            sr(head_lo, head_hi, true),
            paired.then(|| sr(tail_lo, tail_hi, false)).flatten(),
        )
    } else {
        let r2 = if paired { head } else { &[] };
        (
            rc_buf.as_slice(),
            r2,
            sr(tail_lo, tail_hi, false),
            paired.then(|| sr(head_lo, head_hi, true)).flatten(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::super::revcomp;
    use super::*;
    use crate::adapter::{AdapterDef, NativeBasic};
    use crate::rng::Stream;

    fn direct_runs(seq: &[u8], p: usize) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        let mut i = p;
        while i < seq.len() {
            let j = i + seq[i..]
                .iter()
                .zip(&seq[i - p..])
                .take_while(|(a, b)| a == b)
                .count();
            if j - (i - p) >= REPEAT_MIN_BP {
                out.push((i - p, j));
            }
            i = j + 1;
        }
        out
    }

    fn adversarial_hap() -> Vec<u8> {
        let mut rng = Stream::new(99, "adv");
        let mut seq = Vec::new();
        // Mix 11/12/13/24 bp runs of periods 2..=6 at 0/1/7/8/9 bp spacings + 1-bp-separated runs.
        for &(motif, len, gap) in &[
            (b"CA".as_slice(), 11usize, 0usize),
            (b"CA", 12, 1),
            (b"GT", 13, 7),
            (b"CAG", 12, 8),
            (b"CAG", 24, 9),
            (b"AAGG", 12, 1),
            (b"ATTTC", 15, 7),
            (b"GGGGCC", 24, 8),
            (b"CA", 24, 0),
            (b"CTG", 13, 1),
        ] {
            for _ in 0..gap {
                seq.push(b"ACGT"[usize::try_from(rng.below(4)).unwrap()]);
            }
            for k in 0..len {
                seq.push(motif[k % motif.len()]);
            }
        }
        // Add 2000 bp random DNA with embedded 12-mer anchors and repeats.
        for _ in 0..2000 {
            seq.push(b"ACGT"[usize::try_from(rng.below(4)).unwrap()]);
        }
        seq
    }

    #[test]
    fn precomp_runs_and_region_mults_match_direct_on_every_boundary_offset() {
        let hap = adversarial_hap();
        let pre = HapPrecomp::build(&hap, true, true).unwrap();
        let mut reg_pre = Vec::new();
        // Sweep all boundary offsets 0, 1, 7, 8, 9 around repeats and anchors on both strands.
        let windows = [
            (0, 12),
            (0, 13),
            (0, 40),
            (1, 41),
            (7, 60),
            (8, 61),
            (9, 62),
            (0, hap.len()),
            (11, hap.len() - 7),
            (50, 500),
            (100, 112),
            (100, 111),
            (200, 1200),
            (500, 1800),
            (hap.len() - 40, hap.len()),
        ];
        for (lo, hi) in windows {
            for plus in [true, false] {
                let sub = if plus {
                    hap[lo..hi].to_vec()
                } else {
                    revcomp(&hap[lo..hi])
                };
                let sr = SliceRef {
                    precomp: &pre,
                    lo,
                    hi,
                    plus,
                };
                for p in 2..=6 {
                    let mut got = Vec::new();
                    sr.for_each_run(p, |s, e| got.push((s, e)));
                    assert_eq!(got, direct_runs(&sub, p), "p={p} [{lo},{hi}) plus={plus}");
                }
                sr.fill_region_mults(0.65, &mut reg_pre);
                let want_reg = super::super::context::region_mults(&sub, 0.65);
                assert_eq!(reg_pre, want_reg, "reg [{lo},{hi}) plus={plus}");
            }
        }
    }

    #[test]
    fn record_with_precomp_is_bit_exact_with_direct_including_edge_features() {
        let hap = adversarial_hap();
        let pre = HapPrecomp::build(&hap, true, true).unwrap();
        let def = AdapterDef::from_toml(
            "id = \"adv\"\nplatform = \"ont\"\nkind = \"native\"\n\
             params = { read_len = \"120\", read_len_sd = \"30\", error_rate = \"0.005\", \
             ins_rate = \"0.002\", del_rate = \"0.002\", homopolymer_min = \"2\", \
             homopolymer_del_rate = \"0.01,0.02,0.04\", homopolymer_ins_rate = \"0.005,0.01\", \
             repeat_del_rate = \"0.02\", repeat_ins_rate = \"0.02\", repeat_indel_scale = \"run\", \
             repeat_hp_min = \"4\", repeat_slip_2 = \"0.08\", repeat_gain_2 = \"0.08\", \
             repeat_slip_3 = \"0.05\", repeat_gain_3 = \"0.05\", repeat_slip_4plus = \"0.05\", \
             repeat_gain_4plus = \"0.05\", repeat_slip_scale = \"unit\", repeat_slip_multi = \"0.2\", \
             repeat_slip_locus_sd = \"0.75\", repeat_slip_bias_sd = \"0.75\", \
             read_rate_sd = \"1.2\", region_rate_sd = \"0.8\", foldback = \"0.15\", \
             fold_error = \"0.05\", end_junk = \"0.2\", gc_run_ins = \"0.05\", \
             gc_run_derail = \"0.01\", gc_run_read_frac = \"0.5\", qual = \"20\" }\n",
        )
        .unwrap();
        let sim = NativeBasic::from_def(&def).unwrap();
        let mut scratch = NativeScratch::default();
        for (k, &(lo, hi)) in [
            (0, 60),
            (1, 70),
            (7, 80),
            (8, 90),
            (9, 100),
            (100, 260),
            (500, 1200),
            (hap.len() - 120, hap.len()),
        ]
        .iter()
        .enumerate()
        {
            for plus in [true, false] {
                let sub = if plus {
                    hap[lo..hi].to_vec()
                } else {
                    revcomp(&hap[lo..hi])
                };
                let sr = SliceRef {
                    precomp: &pre,
                    lo,
                    hi,
                    plus,
                };
                let seed = (k as u64) * 10 + u64::from(plus);
                let direct = sim.record(seed, &sub, true, &mut Stream::new(seed, "rec"));
                let fast = sim.record_with_scratch(
                    (seed, true),
                    (&sub, Some(sr)),
                    &mut scratch,
                    &mut Stream::new(seed, "rec"),
                );
                assert_eq!(fast, direct, "mismatch at [{lo},{hi}) plus={plus}");
            }
        }
    }

    #[test]
    fn z_cache_matches_locus_z_including_empty_and_short_flanks() {
        let mut cache = ZCache::default();
        for ctx in [
            b"".as_slice(),
            b"A",
            b"ACGT",
            b"ACGTACGTACGTACGT",
            b"bias:",
            b"bias:ACGTACGTACGTACGT",
            b"ACGTACGTACGTACGT", // repeat hit
        ] {
            let want = locus_z(ctx);
            let got1 = cache.get_or_compute(ctx);
            let got2 = cache.get_or_compute(ctx);
            assert_eq!(got1.to_bits(), want.to_bits());
            assert_eq!(got2.to_bits(), want.to_bits());
        }
    }
}
