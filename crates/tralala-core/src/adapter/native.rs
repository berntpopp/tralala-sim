//! `NativeBasic`: the built-in simulator that needs no external tool.

use super::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, SimTemplates, TemplateJob,
};
use crate::rng::Stream;

#[path = "native_context.rs"]
mod context;
#[path = "native_precomp.rs"]
mod precomp;
/// In-repeat deletion / insertion rates, homopolymer (rates by run length from the min run, min run), the whole-unit
/// slip model, the per-read rate multiplier (`read_rate_sd`, `read_rate_mix`, `read_rate_weights`), per-run flag.
pub(crate) type RepeatRates = (
    Option<f64>,
    Option<f64>,
    Option<Homopolymer>,
    Option<SlipModel>,
    params::ReadRate,
    bool,
);
#[path = "native_params.rs"]
mod params;
use context::gc_runs;
use precomp::{HapPrecomp, NativeScratch, SliceRef, prepare_mates};

pub use context::{Homopolymer, IndelLen, SlipModel, slip_read};
pub use params::slip_model;

use params::substitute;
use params::{QualBins, Shape, degraded, dup_rate, known, lognormal, param, probs, qual, rates};

/// Native simulator: uniform fragments, paired or single-end reads, substitution errors at
/// `error_rate`, insertions at `ins_rate` and deletions at `del_rate` per base, constant
/// quality. Single-end read lengths are `read_len` or, with `read_len_sd`, normal around it.
/// Exact origins (indels never move a read's template span), `Determinism::Exact`. No
/// external tool. Every rate at 0 draws nothing, so older configs give the same bytes.
#[derive(Debug, Clone, PartialEq)]
pub struct NativeBasic {
    pub id: String,
    pub read_len: u32,
    /// `None` = single-end.
    pub fragment_mean: Option<u32>,
    pub fragment_sd: u32,
    /// Draw fragment lengths from a lognormal with mean `fragment_mean` and sd `fragment_sd`
    /// (right-skewed, as real Illumina libraries); `false`: normal.
    pub fragment_lognormal: bool,
    pub error_rate: f64,
    pub qual: u8,
    /// Single-end read length sd (0: every read is `read_len`).
    pub read_len_sd: u32,
    pub ins_rate: f64,
    pub del_rate: f64,
    /// Context-aware error rates: in-repeat del/ins (`repeat_del_rate`, `repeat_ins_rate`, scaled per base or per run
    /// via `repeat_indel_scale`), homopolymer del/ins (`homopolymer_*`, `repeat_hp_min`), whole-unit slips
    /// (`repeat_slip_*`, `repeat_gain_*`), and per-read / regional multipliers (`read_rate_*`, `region_rate_sd`).
    pub(crate) repeat_rates: RepeatRates,
    /// Lengths of every drawn deletion / insertion event (params `del_len`, `ins_len`; unset: 1 bp, no draw).
    pub indel_len: IndelLen,
    /// Per-bp probability that a single-end read stops while crossing a G/C run of at least
    /// `gc_run_bp` bases (ONT pore stalls in G4 / `GGGGCC` tracts); 0: off.
    pub gc_run_stall: f64,
    /// Extra per-base insertion probability inside G/C runs of at least `gc_run_bp` bases (degraded
    /// ONT basecalls in long `GGGGCC` tracts: real expanded reads carry ~2x the insertions); 0: off.
    pub gc_run_ins: f64,
    /// Per-base probability, inside the same G/C-run bases as `gc_run_ins`, that the basecall derails: the rest of
    /// the read becomes uniform random sequence (real degraded ONT tails after a long `GGGGCC` tract are junk,
    /// GC ~0.47, not motif-like); 0: off.
    pub gc_run_derail: f64,
    /// Shortest G/C run that `gc_run_stall`, `gc_run_ins` and `gc_run_derail` apply to (param `gc_run_bp`, default 12).
    pub gc_run_bp: usize,
    /// `gc_run_ins` and `gc_run_derail` start this many bases into each run (param `gc_run_ins_after`, default 0): ONT basecalls
    /// degrade deep inside long `GGGGCC` tracts while short runs and their flanks stay clean.
    pub gc_run_ins_after: usize,
    /// Share of reads that `gc_run_ins` and `gc_run_derail` act on (param `gc_run_read_frac`, default 1): real ONT
    /// reads through an expanded tract either degrade or stay clean, so a per-base rate on every read cannot keep
    /// clean long spanning reads and junk tails together (#162). One draw per read, none at 1.
    pub gc_run_read_frac: f64,
    /// Probability that a single-end read carries random non-template sequence (`end_junk_pct` of
    /// its length) at one end, which aligners soft-clip (ONT adapter / chimera ends); 0: off.
    pub end_junk: f64,
    /// Inclusive uniform percent range of an `end_junk` end's length (param `end_junk_pct`, default 10-25).
    pub end_junk_pct: (u64, u64),
    /// Probability that a single-end read folds back: after its template it reads the reverse
    /// complement of its own last `foldback_pct` (ONT hairpin / fold-back chimera); 0: off.
    pub foldback: f64,
    /// Inclusive uniform percent range of the read end a fold-back returns over (param
    /// `foldback_pct`, default 50-100).
    pub foldback_pct: (u64, u64),
    /// Extra substitution probability per base on a fold-back's returning part (a degraded turn and
    /// return, as on real ONT reads inside GC-rich repeats); 0: as accurate as the template.
    pub fold_error: f64,
    /// G/C share of `end_junk` bases (real junk after GC-rich repeats is GC-rich); `None`: uniform ACGT.
    pub junk_gc: Option<f64>,
    /// Probability that a molecule is read once more (a PCR duplicate: same template, own
    /// sequencing errors), repeatedly; the read count is unchanged, so about this share of reads are
    /// duplicates. Capture libraries run 10-30 %.
    pub duplicate_rate: f64,
    /// Probability that a duplicate copy (not the first read of the molecule) starts one of its
    /// reads with `duplicate_clip_bp` random bases, which aligners soft-clip: the copy keeps the
    /// molecule but its mapped outer end moves (a stress for callers that key molecules on mapped ends).
    pub duplicate_clip: f64,
    /// Inclusive uniform range of the clipped bases (param `duplicate_clip_bp`, default 5-15).
    pub duplicate_clip_bp: (u64, u64),
    /// SAM tags put on every read (tab-joined `XX:T:value`, e.g. `rq:f:0.999` that `TRGT`
    /// needs on `HiFi` reads); empty for none.
    pub tags: String,
    /// `(motif, rate, qual)`: the base after `motif` in read orientation is substituted with that quality (`context_sub_*`).
    pub context_sub: Option<(Vec<u8>, f64, u8)>,
    /// Binned qualities `(phred, share, error)` and their ramp along the read (`qual_bins`, `qual_ramp`).
    pub qual_bins: Option<QualBins>,
}

impl NativeBasic {
    /// Build from a `kind = "native"` adapter's params (`read_len`, `fragment_mean`, ...).
    #[expect(clippy::too_many_lines, reason = "one field per param")]
    pub fn from_def(def: &AdapterDef) -> crate::Result<Self> {
        let mut p = known(def);
        let read_len: u32 = param(def, "read_len", &mut p).unwrap_or(0);
        if read_len == 0 {
            p.push("param read_len must be a positive integer".into());
        }
        let fragment_mean: Option<u32> = param(def, "fragment_mean", &mut p);
        if fragment_mean == Some(0) {
            p.push("param fragment_mean must be positive".into());
        }
        let fragment_sd = param(def, "fragment_sd", &mut p).unwrap_or(0);
        let fragment_lognormal = lognormal(def, fragment_mean.is_some() && fragment_sd > 0, &mut p);
        let (error_rate, ins_rate, del_rate) = rates(def, &mut p);
        let read_len_sd: u32 = param(def, "read_len_sd", &mut p).unwrap_or(0);
        if read_len_sd > 0 && fragment_mean.is_some() {
            p.push("param read_len_sd is for single-end reads (no fragment_mean)".into());
        }
        let se = fragment_mean.is_none() && read_len_sd > 0;
        let [gc_run_stall, gc_run_ins, gc_run_derail, end_junk, foldback] = probs(def, se, &mut p);
        let (fold_error, junk_gc) = degraded(def, se, (foldback, end_junk), &mut p);
        let (duplicate_rate, duplicate_clip) = dup_rate(def, &mut p);
        let runs = gc_run_ins + gc_run_derail; // both use gc_run_ins_after
        let on = (gc_run_stall, runs, end_junk, foldback, duplicate_clip);
        let (shape, qual) = (Shape::from_def(def, on, &mut p), qual(def, &mut p));
        if !p.is_empty() {
            return Err(crate::Error::InvalidAdapter {
                id: def.id.clone(),
                problems: p,
            });
        }
        Ok(Self {
            id: def.id.clone(),
            read_len,
            fragment_mean,
            fragment_sd,
            fragment_lognormal,
            error_rate,
            qual,
            read_len_sd,
            ins_rate,
            del_rate,
            repeat_rates: shape.repeat_rates,
            indel_len: shape.indel_len,
            gc_run_stall,
            gc_run_ins,
            gc_run_derail,
            gc_run_bp: shape.gc_run_bp,
            gc_run_ins_after: shape.gc_run_ins_after,
            gc_run_read_frac: shape.gc_run_read_frac,
            end_junk,
            end_junk_pct: shape.end_junk_pct,
            foldback,
            foldback_pct: shape.foldback_pct,
            fold_error,
            junk_gc,
            duplicate_rate,
            duplicate_clip,
            duplicate_clip_bp: shape.duplicate_clip_bp,
            tags: shape.tags,
            context_sub: shape.context_sub,
            qual_bins: shape.qual_bins,
        })
    }

    /// Whether this adapter scans period 2..=6 repeats (slips, in-repeat indels, or `qual_repeat_mult`).
    fn needs_repeat_runs(&self) -> bool {
        let &(rep_del, rep_ins, _, ref slip, _, _) = &self.repeat_rates;
        rep_del.is_some() || rep_ins.is_some() || slip.is_some() || self.qual_needs_periods()
    }

    /// Possibly clip the start of one read on a duplicate copy (`copy > 0`) into `dup_buf`,
    /// returning which read was replaced (`Some(true)` = R2, `Some(false)` = R1, `None` = no clip).
    fn dup_clip_into(
        &self,
        (copy, paired): (u32, bool),
        (r1, r2): (&[u8], &[u8]),
        dup_buf: &mut Vec<u8>,
        rng: &mut Stream,
    ) -> Option<bool> {
        if copy == 0 || self.duplicate_clip == 0.0 || rng.unit_f64() >= self.duplicate_clip {
            return None;
        }
        let clip_r2 = paired && rng.below(2) == 1;
        let src = if clip_r2 { r2 } else { r1 };
        dup_buf.clear();
        dup_buf.extend_from_slice(src);
        let clip = usize::try_from(draw(self.duplicate_clip_bp, rng))
            .unwrap_or(usize::MAX)
            .min(dup_buf.len());
        for base in &mut dup_buf[..clip] {
            *base = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
        }
        Some(clip_r2)
    }

    fn sim_err(&self, reason: String) -> crate::Error {
        crate::Error::Simulator {
            id: self.id.clone(),
            reason,
        }
    }

    /// The job's budget: exactly `n` reads (pairs), or `coverage * len` bases of read coverage
    /// that [`Self::place`] charges per draw, so the depth is the coverage for any read-length
    /// spread (#219; a read count from the mean read length missed it by -30 to +45 % for long
    /// reads near one and two read lengths).
    #[expect(
        clippy::cast_precision_loss,
        reason = "lengths fit f64 exactly below 2^53"
    )]
    fn budget(&self, q: Quantity, len: usize) -> crate::Result<Budget> {
        match q {
            Quantity::Reads(n) => Ok(Budget {
                reads: Some(n),
                bases: 0.0,
            }),
            Quantity::Coverage(c) if c.is_finite() && c >= 0.0 => Ok(Budget {
                reads: None,
                bases: c * len as f64,
            }),
            Quantity::Coverage(c) => Err(self.sim_err(format!("invalid coverage {c}"))),
        }
    }

    /// `whole`: the read reached its molecule's end (a stalled read cannot fold back).
    #[cfg(test)]
    fn record(&self, n: u64, bases: &[u8], whole: bool, rng: &mut Stream) -> FastqRecord {
        let mut scratch = NativeScratch::default();
        self.record_with_scratch((n, whole), (bases, None), &mut scratch, rng)
    }

    fn record_with_scratch(
        &self,
        (n, whole): (u64, bool),
        (bases, sr): (&[u8], Option<SliceRef<'_>>),
        scratch: &mut NativeScratch,
        rng: &mut Stream,
    ) -> FastqRecord {
        let folded;
        let (bases, active_sr) = if whole && self.foldback > 0.0 && rng.unit_f64() < self.foldback {
            // ponytail: uniform extra substitutions after the turn (fold_error); upgrade: fitted fold length and an
            // error profile that decays along the return
            let pct = usize::try_from(draw(self.foldback_pct, rng)).unwrap_or(100);
            let k = (bases.len() * pct).div_euclid(100);
            let mut back = revcomp(&bases[bases.len() - k..]);
            if self.fold_error > 0.0 {
                for b in &mut back {
                    if rng.unit_f64() < self.fold_error {
                        *b = substitute(*b, rng);
                    }
                }
            }
            folded = [bases, &back].concat();
            (&folded[..], None)
        } else {
            (bases, sr)
        };
        let sc = self.per_read(rng); // repeat_rates.4: per-read rate multiplier (None: off, no draw)
        let (mut seq, mut reused_reg, mut reused_per) =
            self.with_errors_scaled_scratch(bases, (sc, active_sr), scratch, rng);
        if self.end_junk > 0.0 && rng.unit_f64() < self.end_junk {
            // ponytail: uniform random junk at the 3' end; upgrade: real adapter / chimera sequence, 5' ends
            // (3' only: an adaptive-sampling cut keeps a read's first bases, which must stay template)
            let pct = usize::try_from(draw(self.end_junk_pct, rng)).unwrap_or(0);
            let junk_len = (seq.len() * pct).div_euclid(100);
            if junk_len > 0 {
                reused_reg = false;
                reused_per = None;
            }
            seq.extend((0..junk_len).map(|_| match self.junk_gc {
                // GC-rich junk: G/C with probability junk_gc, then one of the pair
                Some(g) => {
                    let pair = if rng.unit_f64() < g { b"GC" } else { b"AT" };
                    pair[usize::try_from(rng.below(2)).unwrap_or(0)]
                }
                None => b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)],
            }));
        }
        FastqRecord {
            name: format!("nb{n}"),
            qual: self.context_quals_scratch(&mut seq, (sc, reused_reg, reused_per), scratch, rng),
            seq,
            tags: self.tags.clone(),
        }
    }

    /// The part of a fragment the read covers and its length: single-end reads with a length spread
    /// read the whole fragment, others `read_len`; with `gc_run_stall` a single-end read may stop
    /// early in a G/C run, and its origin follows the cut.
    fn read_part<'a>(
        &self,
        frag: &'a [u8],
        plus: bool,
        (start, end): (&mut u64, &mut u64),
        rng: &mut Stream,
    ) -> (&'a [u8], usize) {
        if self.gc_run_stall > 0.0 {
            let keep = stall_len(frag, plus, (self.gc_run_stall, self.gc_run_bp), rng);
            (*start, *end) = stalled_origin(*start, *end, keep, plus);
            return (
                if plus {
                    &frag[..keep]
                } else {
                    &frag[frag.len() - keep..]
                },
                keep,
            );
        }
        let rl = if self.read_len_sd > 0 {
            frag.len()
        } else {
            frag.len().min(self.read_len as usize)
        };
        (frag, rl)
    }

    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "fragment length is rounded and clamped to [1, len] before the cast"
    )]
    fn fragment_len(&self, rng: &mut Stream, len: u64) -> u64 {
        match self.fragment_mean {
            Some(m) if self.fragment_lognormal => {
                // moments -> log-space: sigma^2 = ln(1 + sd^2 / mean^2), mu = ln(mean) - sigma^2 / 2
                let (m, sd) = (f64::from(m), f64::from(self.fragment_sd));
                let s2 = (sd * sd / (m * m)).ln_1p();
                let f = rng.normal(m.ln() - s2 / 2.0, s2.sqrt()).exp().round();
                (f.max(1.0) as u64).min(len)
            }
            Some(m) => {
                let f = rng
                    .normal(f64::from(m), f64::from(self.fragment_sd))
                    .round();
                (f.max(1.0) as u64).min(len)
            }
            None if self.read_len_sd > 0 => {
                let f = rng
                    .normal(f64::from(self.read_len), f64::from(self.read_len_sd))
                    .round();
                (f.max(1.0) as u64).min(len)
            }
            None => u64::from(self.read_len).min(len),
        }
    }
}

impl NativeBasic {
    /// A fragment's `(start, length)` on a `len` bp template, or `None` when it is dropped (#219).
    /// Coverage (`cov`): a fragment starts uniformly over the whole template and one running off
    /// the end is dropped but still spends its share of the budget, so the interior (one fragment
    /// from each end) gets the coverage exactly and the ends thin, like a window cut from a
    /// chromosome; starts confined to the fit positions gave ~L/(L-f) x. A single-end read on a
    /// template shorter than two reads (no interior) is clipped to it instead, depth c everywhere.
    /// ponytail: a paired template shorter than two fragments has no full-depth interior
    /// (c(L-f)/f at the centre: ~14x of 30x at 600 bp), e.g. `background` intervals under 1 kb
    /// and short artefact molecules; upgrade: clip paired fragments with mate-aware ends.
    /// Reads(n) keeps exactly n reads over the fit positions; a template no longer than the
    /// fragment is read whole.
    #[expect(
        clippy::cast_precision_loss,
        reason = "lengths fit f64 exactly below 2^53"
    )]
    fn place(&self, cov: bool, len: u64, rng: &mut Stream) -> Placed {
        let flen = self.fragment_len(rng, len);
        // read bases a molecule of `f` bp puts on the template (both mates when paired)
        let bases = |f: u64| {
            if self.fragment_mean.is_some() {
                2 * f.min(u64::from(self.read_len))
            } else {
                f
            }
        };
        if !cov || flen >= len {
            let span = (rng.below(len - flen + 1), flen);
            return Placed {
                span: Some(span),
                charge: bases(flen) as f64,
                clipped: false,
            };
        }
        if self.fragment_mean.is_some() || len >= 2 * flen {
            // drop: charged whether kept or not, so the interior gets the coverage exactly;
            // paired fragments are never clipped (their mates would pile up at the end)
            let start = rng.below(len);
            let span = (start + flen <= len).then_some((start, flen));
            return Placed {
                span,
                charge: bases(flen) as f64,
                clipped: false,
            };
        }
        // single-end on a template shorter than two reads (no interior): clip to it (start over
        // [1 - f, L)); a position is covered with probability f / (L + f - 1)
        let pos = rng.below(len + flen - 1);
        let (lo, hi) = (pos.saturating_sub(flen - 1), (pos + 1).min(len));
        let (fl, tl) = (flen as f64, len as f64);
        Placed {
            span: Some((lo, hi - lo)),
            charge: fl * tl / (tl + fl - 1.0),
            clipped: hi - lo < flen,
        }
    }
}

/// A job's read budget: `reads` exactly, else `bases` of read coverage.
struct Budget {
    reads: Option<u64>,
    bases: f64,
}

/// One draw of [`NativeBasic::place`]: the kept `(start, len)` (`None` when dropped), the
/// coverage bases it spends and whether a clip cut it short of its molecule.
struct Placed {
    span: Option<(u64, u64)>,
    charge: f64,
    clipped: bool,
}

impl Budget {
    /// Spend one read (or `charge` bases); false when the budget is used up. The last partial
    /// draw is kept with probability equal to its remaining fraction (stream `native/count`), so
    /// the expected depth is exact even below one read per job.
    fn spend(&mut self, done: u64, charge: f64, rng: &mut Stream) -> bool {
        if let Some(n) = self.reads {
            return done < n;
        }
        if self.bases <= 0.0 || (charge > self.bases && rng.unit_f64() * charge >= self.bases) {
            self.bases = 0.0;
            return false;
        }
        self.bases -= charge;
        true
    }
}

/// A uniform integer in the inclusive range: `a + below(b - a + 1)`, one draw.
fn draw((a, b): (u64, u64), rng: &mut Stream) -> u64 {
    a + rng.below(b - a + 1)
}

/// A read stalled after `keep` bases is sequenced from its 5' end (start on +, end on -).
fn stalled_origin(start: u64, end: u64, keep: usize, plus: bool) -> (u64, u64) {
    let keep = keep as u64;
    if plus {
        (start, start + keep)
    } else {
        (end - keep, end)
    }
}

/// Bases kept from a single-end read's 5' end when it may stall: the number of G/C-run bases it
/// gets through is geometric with per-bp stop probability `p`; past that many run bases it stops.
/// ponytail: G/C runs only (not G4 motifs or other secondary structure); upgrade: a fitted
/// per-motif stall rate.
fn stall_len(frag: &[u8], plus: bool, (p, run_bp): (f64, usize), rng: &mut Stream) -> usize {
    let budget = (rng.unit_f64().max(f64::MIN_POSITIVE).ln() / (1.0 - p).ln()).floor();
    let in_run = gc_runs(frag, run_bp, 0);
    let mut used = 0.0;
    for k in 0..frag.len() {
        if in_run[if plus { k } else { frag.len() - 1 - k }] {
            if used >= budget {
                return k.max(1);
            }
            used += 1.0;
        }
    }
    frag.len()
}

/// Write reverse complement of uppercase ACGT (anything else becomes `N`) into `out`.
pub(super) fn revcomp_into(s: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(s.len());
    out.extend(s.iter().rev().map(|b| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }));
}

/// Reverse complement of uppercase ACGT (anything else becomes `N`).
pub(super) fn revcomp(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    revcomp_into(s, &mut out);
    out
}

impl ReadSimulator for NativeBasic {
    fn id(&self) -> &str {
        &self.id
    }

    #[expect(
        clippy::too_many_lines,
        reason = "main simulation loop holding precomp, scratch, and reusable mate buffers"
    )]
    fn simulate(&self, job: &HaploidJob<'_>) -> crate::Result<SimReads> {
        let seq = job.sequence;
        if seq.is_empty() {
            return Err(self.sim_err(format!("haplotype {} is empty", job.record)));
        }
        let len = seq.len() as u64;
        let mut budget = self.budget(job.quantity, seq.len())?;
        // Its own stream: the budget's last-draw coin never shifts the reads' draws.
        let mut crng = Stream::new(job.seed, "native/count");
        let paired = self.fragment_mean.is_some();
        let mut rng = Stream::new(job.seed, "native");
        let (mut r1, mut r2, mut origins) = (Vec::new(), Vec::new(), Vec::new());
        let precomp = HapPrecomp::build(
            seq,
            self.needs_repeat_runs(),
            self.repeat_rates.4.reg_sd > 0.0,
        );
        let (mut scratch, mut rc_buf, mut dup_buf) =
            (NativeScratch::default(), Vec::new(), Vec::new());
        let to_usize = |x: u64| usize::try_from(x).unwrap_or(usize::MAX);
        let cov = matches!(job.quantity, Quantity::Coverage(_));
        let (mut i, mut m) = (0, 0u64);
        loop {
            if budget.reads.is_some_and(|n| i >= n) {
                break;
            }
            let draw = self.place(cov, len, &mut rng);
            m += 1;
            if !budget.spend(i, draw.charge, &mut crng) {
                break;
            }
            let Some((mut start, flen)) = draw.span else {
                continue;
            };
            let mut end = start + flen;
            let frag = &seq[to_usize(start)..to_usize(end)];
            let plus = rng.below(2) == 0;
            // Each molecule's read draws (length, stall, errors, duplicates) have their own stream, so a param
            // that only changes those (error or G/C-run rates) leaves every molecule's placement in place.
            let mut rng = Stream::new(job.seed, &format!("native/read/{m}"));
            let (_, rl) = self.read_part(frag, plus, (&mut start, &mut end), &mut rng);
            // a clipped read stops at the window cut, not its molecule end (no fold-back there)
            let whole = end - start == flen && !draw.clipped;
            let (a, b, sr1, sr2) = prepare_mates(
                seq,
                (to_usize(start), to_usize(end), rl),
                (paired, plus),
                precomp.as_ref(),
                &mut rc_buf,
            );
            let mut copy = 0;
            loop {
                i += 1;
                let clipped = self.dup_clip_into((copy, paired), (a, b), &mut dup_buf, &mut rng);
                copy += 1;
                let (r1_seq, r1_sr) = if clipped == Some(false) {
                    (dup_buf.as_slice(), None)
                } else {
                    (a, sr1)
                };
                r1.push(self.record_with_scratch(
                    (i, whole),
                    (r1_seq, r1_sr),
                    &mut scratch,
                    &mut rng,
                ));
                if paired {
                    let (r2_seq, r2_sr) = if clipped == Some(true) {
                        (dup_buf.as_slice(), None)
                    } else {
                        (b, sr2)
                    };
                    r2.push(self.record_with_scratch(
                        (i, whole),
                        (r2_seq, r2_sr),
                        &mut scratch,
                        &mut rng,
                    ));
                }
                origins.push(Some((start, end, if plus { '+' } else { '-' })));
                // A PCR duplicate reads the same molecule again and spends its budget too; no
                // draw at rate 0 (outputs unchanged).
                if budget.reads.is_some_and(|n| i >= n)
                    || self.duplicate_rate == 0.0
                    || rng.unit_f64() >= self.duplicate_rate
                    || !budget.spend(i, draw.charge, &mut crng)
                {
                    break;
                }
            }
        }
        Ok(SimReads {
            r1,
            r2: paired.then_some(r2),
            origins,
            determinism: Determinism::Exact,
            tool_version: concat!("tralala-native/", env!("CARGO_PKG_VERSION")).to_string(),
            argv: Vec::new(),
            post_argv: Vec::new(),
        })
    }

    fn simulate_templates(&self, job: &TemplateJob<'_>) -> crate::Result<SimTemplates> {
        let paired = self.fragment_mean.is_some();
        let (mut r1, mut r2, mut origins, mut templates) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let (mut scratch, mut rc_buf) = (NativeScratch::default(), Vec::new());
        for (idx, &seq) in job.templates.iter().enumerate() {
            if seq.is_empty() {
                return Err(self.sim_err(format!("template t{idx} in {} is empty", job.record)));
            }
            let mut rng = Stream::new(job.seed, &format!("native/t/{idx}"));
            let mut rl = seq.len().min(self.read_len as usize);
            let plus = rng.below(2) == 0;
            let (mut s0, mut e0) = (0u64, seq.len() as u64);
            if self.gc_run_stall > 0.0 {
                // the stall acts on the part the read can reach (read_len caps it), not the whole template
                let part = if plus {
                    &seq[..rl]
                } else {
                    &seq[seq.len() - rl..]
                };
                rl = stall_len(part, plus, (self.gc_run_stall, self.gc_run_bp), &mut rng);
            }
            if !paired && rl < seq.len() {
                (s0, e0) = stalled_origin(s0, e0, rl, plus);
            }
            let (a, b, _, _) =
                prepare_mates(seq, (0, seq.len(), rl), (paired, plus), None, &mut rc_buf);
            let n = (idx + 1) as u64;
            let whole = rl == seq.len();
            r1.push(self.record_with_scratch((n, whole), (a, None), &mut scratch, &mut rng));
            if paired {
                r2.push(self.record_with_scratch((n, whole), (b, None), &mut scratch, &mut rng));
            }
            origins.push(Some((s0, e0, if plus { '+' } else { '-' })));
            templates.push(idx);
        }
        Ok(SimTemplates {
            reads: SimReads {
                r1,
                r2: paired.then_some(r2),
                origins,
                determinism: Determinism::Exact,
                tool_version: concat!("tralala-native/", env!("CARGO_PKG_VERSION")).to_string(),
                argv: Vec::new(),
                post_argv: Vec::new(),
            },
            templates,
        })
    }
}

#[cfg(test)]
#[path = "native_tests.rs"]
mod fragment_tests;
#[cfg(test)]
#[path = "native_repeat_tests.rs"]
mod repeat_tests;
#[cfg(test)]
#[path = "native_slip_tests.rs"]
mod slip_tests;
