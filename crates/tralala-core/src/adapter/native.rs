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
    pub error_rate: f64,
    pub qual: u8,
    /// Single-end read length sd (0: every read is `read_len`).
    pub read_len_sd: u32,
    pub ins_rate: f64,
    pub del_rate: f64,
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

impl NativeBasic {
    /// Build from a `kind = "native"` adapter's params (`read_len`, `fragment_mean`, ...).
    pub fn from_def(def: &AdapterDef) -> crate::Result<Self> {
        let mut p = Vec::new();
        if def.kind != AdapterKind::Native {
            p.push("NativeBasic needs kind = \"native\"".into());
        }
        let known = [
            "read_len",
            "fragment_mean",
            "fragment_sd",
            "error_rate",
            "qual",
            "read_len_sd",
            "ins_rate",
            "del_rate",
            "tags",
        ];
        for k in def.params.keys().filter(|k| !known.contains(&k.as_str())) {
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
        let (error_rate, ins_rate, del_rate) = rates(def, &mut p);
        let tags = tags(def, &mut p);
        let read_len_sd: u32 = param(def, "read_len_sd", &mut p).unwrap_or(0);
        if read_len_sd > 0 && fragment_mean.is_some() {
            p.push("param read_len_sd is for single-end reads (no fragment_mean)".into());
        }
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
            error_rate,
            qual,
            read_len_sd,
            ins_rate,
            del_rate,
            tags,
        })
    }

    fn sim_err(&self, reason: String) -> crate::Error {
        crate::Error::Simulator {
            id: self.id.clone(),
            reason,
        }
    }

    /// Number of reads (single-end) or pairs (paired-end) for `q` on a sequence of `len`.
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "coverage is validated finite and >= 0; lengths fit f64 exactly below 2^53"
    )]
    pub(super) fn count(&self, q: Quantity, len: usize) -> crate::Result<u64> {
        match q {
            Quantity::Reads(n) => Ok(n),
            Quantity::Coverage(c) if c.is_finite() && c >= 0.0 => {
                let per = f64::from(self.read_len)
                    * if self.fragment_mean.is_some() {
                        2.0
                    } else {
                        1.0
                    };
                Ok((c * len as f64 / per).ceil() as u64)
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
                let others: Vec<u8> = b"ACGT".iter().copied().filter(|&o| o != b).collect();
                out.push(others[usize::try_from(rng.below(others.len() as u64)).unwrap_or(0)]);
            } else {
                out.push(b);
            }
            if self.ins_rate > 0.0 && rng.unit_f64() < self.ins_rate {
                out.push(b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]);
            }
        }
        out
    }

    fn record(&self, n: u64, bases: &[u8], rng: &mut Stream) -> FastqRecord {
        let seq = self.with_errors(bases, rng);
        FastqRecord {
            name: format!("nb{n}"),
            qual: vec![self.qual + 33; seq.len()],
            seq,
            tags: self.tags.clone(),
        }
    }

    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "fragment length is rounded and clamped to [1, len] before the cast"
    )]
    fn fragment_len(&self, rng: &mut Stream, len: u64) -> u64 {
        match self.fragment_mean {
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
        let n = self.count(job.quantity, seq.len())?;
        let paired = self.fragment_mean.is_some();
        let mut rng = Stream::new(job.seed, "native");
        let (mut r1, mut r2, mut origins) = (Vec::new(), Vec::new(), Vec::new());
        let to_usize = |x: u64| usize::try_from(x).unwrap_or(usize::MAX);
        for i in 1..=n {
            // Uniform start over the positions where the whole fragment fits (no 3' pileup).
            let flen = self.fragment_len(&mut rng, len);
            let start = rng.below(len - flen + 1);
            let end = start + flen;
            let frag = &seq[to_usize(start)..to_usize(end)];
            let rl = if self.read_len_sd > 0 {
                frag.len()
            } else {
                frag.len().min(self.read_len as usize)
            };
            let plus = rng.below(2) == 0;
            let (head, tail) = (&frag[..rl], revcomp(&frag[frag.len() - rl..]));
            let (a, b) = if plus {
                (head.to_vec(), tail)
            } else {
                (tail, head.to_vec())
            };
            r1.push(self.record(i, &a, &mut rng));
            if paired {
                r2.push(self.record(i, &b, &mut rng));
            }
            origins.push(Some((start, end, if plus { '+' } else { '-' })));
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
            let rl = seq.len().min(self.read_len as usize);
            let plus = rng.below(2) == 0;
            let (head, tail) = (&seq[..rl], revcomp(&seq[seq.len() - rl..]));
            let (a, b) = if plus {
                (head.to_vec(), tail)
            } else {
                (tail, head.to_vec())
            };
            let n = (idx + 1) as u64;
            r1.push(self.record(n, &a, &mut rng));
            if paired {
                r2.push(self.record(n, &b, &mut rng));
            }
            origins.push(Some((0, seq.len() as u64, if plus { '+' } else { '-' })));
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
