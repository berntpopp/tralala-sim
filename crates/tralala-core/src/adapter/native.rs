//! `NativeBasic`: the built-in simulator that needs no external tool.

use super::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, SimTemplates, TemplateJob,
};
use crate::rng::Stream;

/// Native simulator: uniform fragments, paired or single-end reads, substitution errors at
/// `error_rate`, constant quality. Exact origins, `Determinism::Exact`. No external tool.
#[derive(Debug, Clone, PartialEq)]
pub struct NativeBasic {
    pub id: String,
    pub read_len: u32,
    /// `None` = single-end.
    pub fragment_mean: Option<u32>,
    pub fragment_sd: u32,
    pub error_rate: f64,
    pub qual: u8,
}

fn param<T: std::str::FromStr>(def: &AdapterDef, key: &str, p: &mut Vec<String>) -> Option<T> {
    let v = def.params.get(key)?;
    v.parse()
        .map_err(|_| p.push(format!("param {key} = {v:?} is not a valid number")))
        .ok()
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
        let error_rate: f64 = param(def, "error_rate", &mut p).unwrap_or(0.0);
        if !(0.0..=1.0).contains(&error_rate) {
            p.push(format!("param error_rate {error_rate} not in [0, 1]"));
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

    /// Copy `bases`, substituting each with probability `error_rate` by one of the 3 others.
    fn with_errors(&self, bases: &[u8], rng: &mut Stream) -> Vec<u8> {
        bases
            .iter()
            .map(|&b| {
                if self.error_rate > 0.0 && rng.unit_f64() < self.error_rate {
                    let others: Vec<u8> = b"ACGT".iter().copied().filter(|&o| o != b).collect();
                    others[usize::try_from(rng.below(others.len() as u64)).unwrap_or(0)]
                } else {
                    b
                }
            })
            .collect()
    }

    fn record(&self, n: u64, bases: &[u8], rng: &mut Stream) -> FastqRecord {
        FastqRecord {
            name: format!("nb{n}"),
            seq: self.with_errors(bases, rng),
            qual: vec![self.qual + 33; bases.len()],
            tags: String::new(),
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
            let rl = frag.len().min(self.read_len as usize);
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
