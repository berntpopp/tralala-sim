//! `NativeBasic`: the built-in simulator that needs no external tool.

use super::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, SimTemplates, TemplateJob,
};
use crate::rng::Stream;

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
    /// Per-bp probability that a single-end read stops while crossing a G/C run of at least
    /// `GC_RUN_BP` bases (ONT pore stalls in G4 / `GGGGCC` tracts); 0: off.
    pub gc_run_stall: f64,
    /// Probability that a single-end read carries random non-template sequence (10-25 % of its
    /// length) at one end, which aligners soft-clip (ONT adapter / chimera ends); 0: off.
    pub end_junk: f64,
    /// Probability that a single-end read folds back: after its template it reads the reverse
    /// complement of its own last 50-100 % (ONT hairpin / fold-back chimera); 0: off.
    pub foldback: f64,
    /// Extra substitution probability per base on a fold-back's returning part (a degraded turn and
    /// return, as on real ONT reads inside GC-rich repeats); 0: as accurate as the template.
    pub fold_error: f64,
    /// G/C share of `end_junk` bases (real junk after GC-rich repeats is GC-rich); `None`: uniform ACGT.
    pub junk_gc: Option<f64>,
    /// Probability that a molecule is read once more (a PCR duplicate: same template, own
    /// sequencing errors), repeatedly; the read count is unchanged, so about this share of reads are
    /// duplicates. Capture libraries run 10-30 %.
    pub duplicate_rate: f64,
    /// SAM tags put on every read (tab-joined `XX:T:value`, e.g. `rq:f:0.999` that `TRGT`
    /// needs on `HiFi` reads); empty for none.
    pub tags: String,
}

fn param<T: std::str::FromStr>(def: &AdapterDef, key: &str, p: &mut Vec<String>) -> Option<T> {
    let v = def.params.get(key)?;
    v.parse()
        .map_err(|_| p.push(format!("param {key} = {v:?} is not a valid number")))
        .ok()
}

/// `fragment_shape`: `normal` (default) or `lognormal`, which needs `fragment_mean` and `fragment_sd > 0`.
fn lognormal(def: &AdapterDef, has_moments: bool, p: &mut Vec<String>) -> bool {
    match def.params.get("fragment_shape").map(String::as_str) {
        None | Some("normal") => false,
        Some("lognormal") if has_moments => true,
        Some("lognormal") => {
            p.push(
                "param fragment_shape = \"lognormal\" needs fragment_mean and fragment_sd > 0"
                    .into(),
            );
            false
        }
        Some(v) => {
            p.push(format!(
                "param fragment_shape = {v:?}: expected \"normal\" or \"lognormal\""
            ));
            false
        }
    }
}

/// `(error_rate, ins_rate, del_rate)`, each in [0, 1] and summing to at most 1 (0 if absent).
fn rates(def: &AdapterDef, p: &mut Vec<String>) -> (f64, f64, f64) {
    let mut rate = |key: &str| {
        let r: f64 = param(def, key, p).unwrap_or(0.0);
        if !(0.0..=1.0).contains(&r) {
            p.push(format!("param {key} {r} not in [0, 1]"));
        }
        r
    };
    let out = (rate("error_rate"), rate("ins_rate"), rate("del_rate"));
    if out.0 + out.1 + out.2 > 1.0 {
        p.push("params error_rate + ins_rate + del_rate exceed 1".into());
    }
    out
}

/// The `tags` param: tab-separated SAM tags `XX:T:value` (empty if absent).
fn tags(def: &AdapterDef, p: &mut Vec<String>) -> String {
    let tags = def.params.get("tags").cloned().unwrap_or_default();
    let ok = |t: &str| {
        let b = t.as_bytes();
        b.len() > 5
            && b[2] == b':'
            && b[4] == b':'
            && b[..2].iter().all(u8::is_ascii_alphanumeric)
            && b"AifZHB".contains(&b[3])
    };
    if !tags.is_empty() && tags.split('\t').any(|t| !ok(t)) {
        p.push(format!(
            "param tags {tags:?}: tab-separated SAM tags XX:T:value expected"
        ));
    }
    tags
}

/// Every param a `kind = "native"` adapter may set.
const KNOWN: &[&str] = &[
    "read_len",
    "fragment_mean",
    "fragment_sd",
    "fragment_shape",
    "error_rate",
    "qual",
    "read_len_sd",
    "ins_rate",
    "del_rate",
    "tags",
    "gc_run_stall",
    "end_junk",
    "foldback",
    "fold_error",
    "junk_gc",
    "duplicate_rate",
];

impl NativeBasic {
    /// Build from a `kind = "native"` adapter's params (`read_len`, `fragment_mean`, ...).
    pub fn from_def(def: &AdapterDef) -> crate::Result<Self> {
        let mut p = Vec::new();
        if def.kind != AdapterKind::Native {
            p.push("NativeBasic needs kind = \"native\"".into());
        }
        for k in def.params.keys().filter(|k| !KNOWN.contains(&k.as_str())) {
            p.push(format!("unknown native param {k:?}"));
        }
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
        let tags = tags(def, &mut p);
        let read_len_sd: u32 = param(def, "read_len_sd", &mut p).unwrap_or(0);
        if read_len_sd > 0 && fragment_mean.is_some() {
            p.push("param read_len_sd is for single-end reads (no fragment_mean)".into());
        }
        let se = fragment_mean.is_none() && read_len_sd > 0;
        let (gc_run_stall, end_junk) = probs(def, se, &mut p);
        let foldback = stall_param(def, "foldback", se, &mut p);
        let (fold_error, junk_gc) = degraded(def, se, (foldback, end_junk), &mut p);
        let duplicate_rate = dup_rate(def, &mut p);
        let qual: u8 = param(def, "qual", &mut p).unwrap_or(30);
        if qual > 93 {
            p.push(format!("param qual {qual} > 93 (max printable Phred+33)"));
        }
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
            gc_run_stall,
            end_junk,
            foldback,
            fold_error,
            junk_gc,
            duplicate_rate,
            tags,
        })
    }

    fn sim_err(&self, reason: String) -> crate::Error {
        crate::Error::Simulator {
            id: self.id.clone(),
            reason,
        }
    }

    /// Number of reads (single-end) or pairs (paired-end) for `q` on a sequence of `len`. A
    /// fractional count rounds up with probability equal to its fraction, so the expected count is
    /// exact; rounding every job up gave a somatic copy split into 30 components (each with stutter
    /// jobs) ~15x the reads of the other haplotype.
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "coverage is validated finite and >= 0; lengths fit f64 exactly below 2^53"
    )]
    pub(super) fn count(&self, q: Quantity, len: usize, rng: &mut Stream) -> crate::Result<u64> {
        match q {
            Quantity::Reads(n) => Ok(n),
            Quantity::Coverage(c) if c.is_finite() && c >= 0.0 => {
                // A read is clipped to its template, so a template shorter than a read gets the
                // template length per read; else 30x HiFi on a 5 kb template gave ~4x depth.
                // ponytail: uses the mean read length; with read_len_sd the clipped mean
                // E[min(X, len)] is lower (up to 0.4 sd near len = mean: ONT -23 %, HiFi -11 %);
                // upgrade: the normal partial expectation.
                let per = f64::from(self.read_len).min(len as f64)
                    * if self.fragment_mean.is_some() {
                        2.0
                    } else {
                        1.0
                    };
                let x = c * len as f64 / per;
                Ok(x.floor() as u64 + u64::from(rng.unit_f64() < x.fract()))
            }
            Quantity::Coverage(c) => Err(self.sim_err(format!("invalid coverage {c}"))),
        }
    }

    /// Copy `bases`: each is deleted with probability `del_rate`, else substituted with
    /// probability `error_rate` by one of the 3 others, then followed by a random inserted base
    /// with probability `ins_rate`. No draw for a rate of 0.
    fn with_errors(&self, bases: &[u8], rng: &mut Stream) -> Vec<u8> {
        let mut out = Vec::with_capacity(bases.len());
        for &b in bases {
            if self.del_rate > 0.0 && rng.unit_f64() < self.del_rate {
                continue;
            }
            if self.error_rate > 0.0 && rng.unit_f64() < self.error_rate {
                out.push(substitute(b, rng));
            } else {
                out.push(b);
            }
            if self.ins_rate > 0.0 && rng.unit_f64() < self.ins_rate {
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
            let k =
                (bases.len() * (50 + usize::try_from(rng.below(51)).unwrap_or(0))).div_euclid(100);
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
        let mut seq = self.with_errors(bases, rng);
        if self.end_junk > 0.0 && rng.unit_f64() < self.end_junk {
            // ponytail: uniform random junk at the 3' end; upgrade: real adapter / chimera sequence, 5' ends
            // (3' only: an adaptive-sampling cut keeps a read's first bases, which must stay template)
            let junk_len =
                (seq.len() * (10 + usize::try_from(rng.below(16)).unwrap_or(0))).div_euclid(100); // 10-25 %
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
            qual: vec![self.qual + 33; seq.len()],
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
            let keep = stall_len(frag, plus, self.gc_run_stall, rng);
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

/// `gc_run_stall` and `end_junk` (single-end reads with a length spread only).
fn probs(def: &AdapterDef, se: bool, p: &mut Vec<String>) -> (f64, f64) {
    (
        stall_param(def, "gc_run_stall", se, p),
        stall_param(def, "end_junk", se, p),
    )
}

/// `fold_error` and `junk_gc`, each only with the `foldback` / `end_junk` it modifies.
fn degraded(
    def: &AdapterDef,
    se: bool,
    (foldback, end_junk): (f64, f64),
    p: &mut Vec<String>,
) -> (f64, Option<f64>) {
    let fold_error = stall_param(def, "fold_error", se, p);
    let junk_gc: Option<f64> = param(def, "junk_gc", p);
    if junk_gc.is_some_and(|g| !(0.0..=1.0).contains(&g)) {
        p.push("param junk_gc must be in [0, 1]".into());
    }
    if fold_error > 0.0 && foldback == 0.0 {
        p.push("param fold_error needs foldback".into());
    }
    if junk_gc.is_some() && end_junk == 0.0 {
        p.push("param junk_gc needs end_junk".into());
    }
    (fold_error, junk_gc)
}

/// `duplicate_rate` in [0, 1).
fn dup_rate(def: &AdapterDef, p: &mut Vec<String>) -> f64 {
    let v: f64 = param(def, "duplicate_rate", p).unwrap_or(0.0);
    if !(0.0..1.0).contains(&v) {
        p.push("param duplicate_rate must be in [0, 1)".into());
    }
    v
}

/// A probability param (`gc_run_stall`, `end_junk`, `foldback`) in [0, 1), only for single-end reads with `read_len_sd`.
fn stall_param(def: &AdapterDef, key: &str, single_spread: bool, p: &mut Vec<String>) -> f64 {
    let v: f64 = param(def, key, p).unwrap_or(0.0);
    if !(0.0..1.0).contains(&v) {
        p.push(format!("param {key} must be in [0, 1)"));
    }
    if v > 0.0 && !single_spread {
        p.push(format!(
            "param {key} is for single-end reads with read_len_sd"
        ));
    }
    v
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

/// G/C runs at least this long can stall a read (`gc_run_stall`).
const GC_RUN_BP: usize = 12;

/// Bases kept from a single-end read's 5' end when it may stall: the number of G/C-run bases it
/// gets through is geometric with per-bp stop probability `p`; past that many run bases it stops.
/// ponytail: G/C runs only (not G4 motifs or other secondary structure); upgrade: a fitted
/// per-motif stall rate.
fn stall_len(frag: &[u8], plus: bool, p: f64, rng: &mut Stream) -> usize {
    let budget = (rng.unit_f64().max(f64::MIN_POSITIVE).ln() / (1.0 - p).ln()).floor();
    let gc = |b: &u8| matches!(b, b'G' | b'C' | b'g' | b'c');
    let mut in_run = vec![false; frag.len()];
    let mut i = 0;
    while i < frag.len() {
        let j = i + frag[i..].iter().take_while(|b| gc(b)).count();
        if j - i >= GC_RUN_BP {
            in_run[i..j].iter_mut().for_each(|x| *x = true);
        }
        i = j.max(i + 1);
    }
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

/// One of the 3 other bases, uniformly.
fn substitute(b: u8, rng: &mut Stream) -> u8 {
    let others: Vec<u8> = b"ACGT".iter().copied().filter(|&o| o != b).collect();
    others[usize::try_from(rng.below(others.len() as u64)).unwrap_or(0)]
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
        // Its own stream: the count draw never shifts the reads' draws.
        let n = self.count(
            job.quantity,
            seq.len(),
            &mut Stream::new(job.seed, "native/count"),
        )?;
        let paired = self.fragment_mean.is_some();
        let mut rng = Stream::new(job.seed, "native");
        let (mut r1, mut r2, mut origins) = (Vec::new(), Vec::new(), Vec::new());
        let to_usize = |x: u64| usize::try_from(x).unwrap_or(usize::MAX);
        let mut i = 0;
        while i < n {
            // Uniform start over the positions where the whole fragment fits (no 3' pileup).
            let flen = self.fragment_len(&mut rng, len);
            let mut start = rng.below(len - flen + 1);
            let mut end = start + flen;
            let frag = &seq[to_usize(start)..to_usize(end)];
            let plus = rng.below(2) == 0;
            let (frag, rl) = self.read_part(frag, plus, (&mut start, &mut end), &mut rng);
            let whole = end - start == flen;
            let (head, tail) = (&frag[..rl], revcomp(&frag[frag.len() - rl..]));
            let (a, b) = if plus {
                (head.to_vec(), tail)
            } else {
                (tail, head.to_vec())
            };
            loop {
                i += 1;
                r1.push(self.record(i, &a, whole, &mut rng));
                if paired {
                    r2.push(self.record(i, &b, whole, &mut rng));
                }
                origins.push(Some((start, end, if plus { '+' } else { '-' })));
                // A PCR duplicate reads the same molecule again; no draw at rate 0 (outputs unchanged).
                if i == n || self.duplicate_rate == 0.0 || rng.unit_f64() >= self.duplicate_rate {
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
        let mut rng = Stream::new(job.seed, "native");
        let (mut r1, mut r2, mut origins, mut templates) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (idx, &seq) in job.templates.iter().enumerate() {
            if seq.is_empty() {
                return Err(self.sim_err(format!("template t{idx} in {} is empty", job.record)));
            }
            let mut rl = seq.len().min(self.read_len as usize);
            let plus = rng.below(2) == 0;
            let (mut s0, mut e0) = (0u64, seq.len() as u64);
            if self.gc_run_stall > 0.0 {
                rl = stall_len(seq, plus, self.gc_run_stall, &mut rng);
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
mod fragment_tests {
    use super::*;

    fn nb(shape: &str) -> NativeBasic {
        let def = AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ read_len = \"151\", \
             fragment_mean = \"411\", fragment_sd = \"177\", fragment_shape = \"{shape}\" }}\n"
        ))
        .unwrap();
        NativeBasic::from_def(&def).unwrap()
    }

    #[expect(clippy::cast_precision_loss, reason = "a few thousand lengths")]
    fn moments(a: &NativeBasic) -> (f64, f64, u64) {
        let mut rng = Stream::new(3, "frag");
        let mut v: Vec<u64> = (0..20_000)
            .map(|_| a.fragment_len(&mut rng, 100_000))
            .collect();
        let n = v.len() as f64;
        let mean = v.iter().sum::<u64>() as f64 / n;
        let sd = (v.iter().map(|&x| (x as f64 - mean).powi(2)).sum::<f64>() / n).sqrt();
        v.sort_unstable();
        (mean, sd, v[v.len() >> 1])
    }

    #[test]
    fn lognormal_fragments_keep_mean_and_sd_and_skew_right() {
        // the HG002 NovaSeq PCR-free ReSeq2 profile: mean 411, sd 177, median 373 (#162-style fit)
        let (mean, sd, median) = moments(&nb("lognormal"));
        assert!(
            (400.0..422.0).contains(&mean) && (165.0..190.0).contains(&sd),
            "{mean} {sd}"
        );
        assert!(
            (360..390).contains(&median),
            "median {median} below the mean: right skew"
        );
        let (mean, _, median) = moments(&nb("normal"));
        assert!(
            (405.0..417.0).contains(&mean) && (405..417).contains(&median),
            "{mean} {median}"
        );
    }

    #[test]
    fn duplicate_rate_repeats_molecules_and_keeps_the_read_count() {
        let seq: Vec<u8> = (0..20_000u32)
            .map(|i| b"ACGT"[(i * 7 % 13 % 4) as usize])
            .collect();
        let job = |q| HaploidJob {
            record: "h",
            sequence: &seq,
            quantity: q,
            seed: 5,
            threads: 1,
        };
        let mut a = nb("normal");
        let base = a.simulate(&job(Quantity::Reads(4000))).unwrap();
        a.duplicate_rate = 0.3;
        let dup = a.simulate(&job(Quantity::Reads(4000))).unwrap();
        assert_eq!(dup.origins.len(), 4000);
        let distinct = |o: &[Option<(u64, u64, char)>]| {
            o.iter().collect::<std::collections::BTreeSet<_>>().len()
        };
        let share = 1.0 - f64::from(u32::try_from(distinct(&dup.origins)).unwrap()) / 4000.0;
        assert!((0.27..0.33).contains(&share), "duplicate share {share}");
        assert!(distinct(&base.origins) > 3990, "rate 0 draws no duplicates");
        let names: std::collections::BTreeSet<_> = dup.r1.iter().map(|r| &r.name).collect();
        assert_eq!(names.len(), 4000, "every duplicate is its own read");
    }
}
