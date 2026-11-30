//! `NativeBasic`: the built-in simulator that needs no external tool.

use super::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, SimTemplates, TemplateJob,
};
use crate::rng::Stream;

#[path = "native_context.rs"]
mod context;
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
use context::{gc_runs, tandem_repeats};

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
    /// Deletion and insertion probabilities per base inside tandem repeats of period 2-6 and at least 12 bp (homopolymer
    /// runs of 3+ inside them keep the flank rates), instead of `del_rate` / `ins_rate` (params `repeat_del_rate`,
    /// `repeat_ins_rate`; `None`: the flank rate). Real ONT reads are deletion-prone in flanks and homopolymers but read
    /// such repeats at their true length, with few scattered indels (#162, #257). Sixth entry: per run (spread over its
    /// bases) with `repeat_indel_scale = "run"`: real HG002 ONT non-unit errors stay flat with size (0.026 -> 0.015).
    /// Third entry: deletion probability per base inside homopolymer runs of at least the given length (params
    /// `homopolymer_del_rate`, `homopolymer_min`, default 5), one rate per run length from the min, the last for all
    /// longer runs, taking precedence over the other rates there: real ONT drops a base of a (C)8 run in about a fifth
    /// of reads (#261); real `HiFi` deletions grow with the run length. `repeat_hp_min`: inside repeats only runs of at
    /// least it (AAA in AAAT repeats keeps the repeat rate: real HG002 ONT period-4 non-unit errors 2.7 %, not 9.0 %).
    /// Fourth entry: per-read probability that a tandem repeat run of period 2 / 3 / 4-6 (>= 12 bp) loses one whole
    /// unit (params `repeat_slip_2`, `repeat_slip_3`, `repeat_slip_4plus`): real ONT reads at reference-length STRs are
    /// -1 unit in 6.1-6.4 % (period 2), 1.0-1.4 % (period 3) and 0.3-0.4 % (period 4-6) of reads (#258). The matching
    /// gain of one unit (params `repeat_gain_2`, `repeat_gain_3`, `repeat_gain_4plus`; same draw, so a run never both
    /// loses and gains): real HG002 ONT at hom-ref dinucleotides gains a unit as often as it loses one (+1 7.6 %,
    /// -1 6.8 % of reads vs `HiFi` 1.1 / 1.2 % at the same loci).
    pub repeat_rates: RepeatRates,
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

    /// A molecule's `copy`-th read pair: copies after the first may start one read with `duplicate_clip_bp` random
    /// (soft-clippable) bases, with probability `duplicate_clip`; no draw when it is 0.
    fn dup_copy(
        &self,
        copy: u32,
        (r1, r2): (&[u8], &[u8]),
        paired: bool,
        rng: &mut Stream,
    ) -> (Vec<u8>, Vec<u8>) {
        let (mut one, mut two) = (r1.to_vec(), r2.to_vec());
        if copy > 0 && self.duplicate_clip > 0.0 && rng.unit_f64() < self.duplicate_clip {
            let read = if paired && rng.below(2) == 1 {
                &mut two
            } else {
                &mut one
            };
            let clip = usize::try_from(draw(self.duplicate_clip_bp, rng))
                .unwrap_or(usize::MAX)
                .min(read.len());
            for base in &mut read[..clip] {
                *base = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
            }
        }
        (one, two)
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

    /// Copy `bases`: each is deleted with probability `del_rate`, else substituted with
    /// probability `error_rate` by one of the 3 others, then followed by a random inserted base
    /// with probability `ins_rate` (plus `gc_run_ins` inside G/C runs). With `gc_run_derail`, a G/C-run base may
    /// end the copy: it and every later base become uniform random bases. No draw for a rate of 0. Inside tandem
    /// repeats `repeat_del_rate` / `repeat_ins_rate` replace the flank rates, per base or per run (`repeat_indel_scale`).
    fn with_errors(&self, bases: &[u8], rng: &mut Stream) -> Vec<u8> {
        let slipped = (self.repeat_rates.3.as_ref()).map(|m| context::slip_units(bases, m, rng));
        let bases = slipped.as_deref().unwrap_or(bases);
        let mut out = Vec::with_capacity(bases.len());
        // ponytail: degraded reads share one extra insertion rate in every G/C run; upgrade: a fitted
        // substitution / deletion share
        let degrades = (self.gc_run_ins > 0.0 || self.gc_run_derail > 0.0)
            && (self.gc_run_read_frac >= 1.0 || rng.unit_f64() < self.gc_run_read_frac);
        let runs = degrades.then(|| gc_runs(bases, self.gc_run_bp, self.gc_run_ins_after));
        let &(rep_del, rep_ins, ref hp_del, _, (_, _, _, _, reg_sd, _), per_run) =
            &self.repeat_rates;
        let reps = rep_del
            .or(rep_ins)
            .map(|_| tandem_repeats(bases, hp_del.as_ref()));
        let rep_len = |i: usize| reps.as_ref().map_or(0, |r| r[i]);
        let rep_rate = |r: Option<f64>, i: usize| context::repeat_rate(r, rep_len(i), per_run);
        let reg = (reg_sd > 0.0).then(|| context::region_mults(bases, reg_sd));
        let scale = |r: f64, i: usize| reg.as_ref().map_or(r, |m| r * m[i]);
        let hps = hp_del.as_ref().map(|h| (h, h.runs(bases)));
        let hp_rate = |i: usize| hps.as_ref().and_then(|(h, r)| h.del_at(r[i], rep_len(i)));
        let hp_ins = |i: usize| hps.as_ref().and_then(|(h, r)| h.ins_at(r[i]));
        let in_run = |i: usize| runs.as_ref().is_some_and(|r| r[i]);
        let mut it = bases.iter().enumerate();
        while let Some((i, &b)) = it.next() {
            if self.gc_run_derail > 0.0 && in_run(i) && rng.unit_f64() < self.gc_run_derail {
                // ponytail: uniform ACGT after the derail point; upgrade: a fitted junk composition / length
                out.extend(
                    (i..bases.len()).map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]),
                );
                break;
            }
            // one draw either way: a repeat rate changes the threshold, not the stream
            let in_rep = rep_len(i) > 0;
            let del = hp_rate(i).map_or_else(
                || rep_rate(rep_del, i).unwrap_or_else(|| scale(self.del_rate, i)),
                |r| if in_rep { r } else { scale(r, i) },
            );
            if self.del_rate > 0.0 && rng.unit_f64() < del {
                self.indel_len.delete(&mut it, rng);
                continue;
            }
            if self.error_rate > 0.0 && rng.unit_f64() < scale(self.error_rate, i) {
                self.indel_len.substitute(&mut out, b, &mut it, rng);
            } else {
                out.push(b);
            }
            // a copy of the base extends its run (outside tandem repeats with their own rates); a draw only when set
            if let Some(r) = hp_ins(i).filter(|_| !in_rep)
                && rng.unit_f64() < scale(r, i)
            {
                self.indel_len.insert(&mut out, Some(b), rng);
            }
            if self.ins_rate > 0.0
                && rng.unit_f64() < rep_rate(rep_ins, i).unwrap_or_else(|| scale(self.ins_rate, i))
            {
                self.indel_len.insert(&mut out, None, rng);
            }
            if self.gc_run_ins > 0.0 && in_run(i) && rng.unit_f64() < self.gc_run_ins {
                out.push(b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]);
            }
        }
        out
    }

    /// `whole`: the read reached its molecule's end (a stalled read cannot fold back).
    fn record(&self, n: u64, bases: &[u8], whole: bool, rng: &mut Stream) -> FastqRecord {
        let folded;
        let bases = if whole && self.foldback > 0.0 && rng.unit_f64() < self.foldback {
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
            &folded[..]
        } else {
            bases
        };
        let one = self.per_read(rng); // repeat_rates.4: per-read rate multiplier (None: off, no draw)
        let mut seq = one.as_ref().unwrap_or(self).with_errors(bases, rng);
        if self.end_junk > 0.0 && rng.unit_f64() < self.end_junk {
            // ponytail: uniform random junk at the 3' end; upgrade: real adapter / chimera sequence, 5' ends
            // (3' only: an adaptive-sampling cut keeps a read's first bases, which must stay template)
            let pct = usize::try_from(draw(self.end_junk_pct, rng)).unwrap_or(0);
            let junk_len = (seq.len() * pct).div_euclid(100);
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
            qual: one.as_ref().unwrap_or(self).context_quals(&mut seq, rng),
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

/// The read pair of a fragment: `rl` bases from each end, the second reverse-complemented; R1
/// is the 5' end of the sequenced strand.
fn mates(frag: &[u8], rl: usize, plus: bool) -> (Vec<u8>, Vec<u8>) {
    let (head, tail) = (frag[..rl].to_vec(), revcomp(&frag[frag.len() - rl..]));
    if plus { (head, tail) } else { (tail, head) }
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

/// Reverse complement of uppercase ACGT (anything else becomes `N`).
pub(super) fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

impl ReadSimulator for NativeBasic {
    fn id(&self) -> &str {
        &self.id
    }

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
            let (frag, rl) = self.read_part(frag, plus, (&mut start, &mut end), &mut rng);
            // a clipped read stops at the window cut, not its molecule end (no fold-back there)
            let whole = end - start == flen && !draw.clipped;
            let (a, b) = mates(frag, rl, plus);
            let mut copy = 0;
            loop {
                i += 1;
                let (a, b) = self.dup_copy(copy, (&a, &b), paired, &mut rng);
                copy += 1;
                r1.push(self.record(i, &a, whole, &mut rng));
                if paired {
                    r2.push(self.record(i, &b, whole, &mut rng));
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
                (s0, e0) = stalled_origin(s0, e0, rl, plus);
            }
            let (head, tail) = (&seq[..rl], revcomp(&seq[seq.len() - rl..]));
            let (a, b) = if plus {
                (head.to_vec(), tail)
            } else {
                (tail, head.to_vec())
            };
            let n = (idx + 1) as u64;
            let whole = rl == seq.len();
            r1.push(self.record(n, &a, whole, &mut rng));
            if paired {
                r2.push(self.record(n, &b, whole, &mut rng));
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
