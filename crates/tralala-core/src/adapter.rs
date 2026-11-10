//! The read-simulator interface, the command-template model (data only) and the native simulator.
//!
//! A simulator turns ONE haploid sequence into reads. Ploidy, coverage split, seeds, renaming and
//! truth stay in tralala. Process execution lives in the binary crate (`external.rs`).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::rng::Stream;

/// How much to simulate for one haplotype.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Quantity {
    Coverage(f64),
    Reads(u64),
}

/// Declared reproducibility class of a simulator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Determinism {
    /// No reproducibility (e.g. `NanoSim` reseeds from the OS).
    None,
    /// Identical after sorting reads by name.
    SortedExact,
    /// Byte-identical for the same seed.
    Exact,
}

/// One haploid simulation job.
#[derive(Debug, Clone)]
pub struct HaploidJob<'a> {
    /// FASTA record name (the haplotype name).
    pub record: &'a str,
    /// Haplotype sequence, reference orientation, uppercase ACGT.
    pub sequence: &'a [u8],
    pub quantity: Quantity,
    pub seed: u64,
    pub threads: u32,
}

/// A FASTQ record as produced, before tralala renames it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastqRecord {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Simulator output for one haplotype. `origins[i]` belongs to `r1[i]` (and `r2[i]`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimReads {
    pub r1: Vec<FastqRecord>,
    pub r2: Option<Vec<FastqRecord>>,
    /// `(hap_start, hap_end, strand)` of the template, or `None` when unknown.
    pub origins: Vec<Option<(u64, u64, char)>>,
    pub determinism: Determinism,
    pub tool_version: String,
    pub argv: Vec<String>,
}

/// Anything that turns one haploid sequence into reads.
pub trait ReadSimulator {
    fn id(&self) -> &str;
    fn simulate(&self, job: &HaploidJob<'_>) -> crate::Result<SimReads>;
}

/// `adapters/<id>.toml`, specified in `.planning/design/config-schema.md` §3.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdapterDef {
    pub id: String,
    pub platform: String,
    pub kind: AdapterKind,
    #[serde(default)]
    pub executable: Option<String>,
    #[serde(default)]
    pub version_cmd: Vec<String>,
    #[serde(default)]
    pub args: Vec<String>,
    /// `[flag, placeholder]` pairs dropped together when the placeholder is unset.
    #[serde(default)]
    pub optional_pairs: Vec<[String; 2]>,
    #[serde(default)]
    pub quantity: Vec<String>,
    #[serde(default)]
    pub params: BTreeMap<String, String>,
    #[serde(default)]
    pub timeout_s: u64,
    #[serde(default)]
    pub seed: Option<SeedSpec>,
    #[serde(default)]
    pub outputs: Option<OutputSpec>,
    #[serde(default)]
    pub origin: Option<OriginSpec>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdapterKind {
    Command,
    Native,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SeedSpec {
    pub mode: String,
    pub min: u64,
    pub max: u64,
    pub determinism: Determinism,
    #[serde(default)]
    pub thread_sensitive: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OutputSpec {
    pub reads: Vec<String>,
    pub format: String,
    #[serde(default)]
    pub interleaved: bool,
    #[serde(default)]
    pub truth: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OriginSpec {
    pub kind: String,
    #[serde(default)]
    pub regex: Option<String>,
    #[serde(default)]
    pub coord_base: u8,
}

/// Placeholders a command template may use; `{param.<k>}` is checked against `params`.
const PLACEHOLDERS: [&str; 7] = [
    "input", "out_dir", "prefix", "seed", "threads", "coverage", "reads",
];

/// Names inside `{...}` in one argv/output token, in order. `Err` on an unclosed brace.
pub fn placeholders(token: &str) -> Result<Vec<&str>, String> {
    let mut out = Vec::new();
    let mut rest = token;
    while let Some(open) = rest.find('{') {
        let after = &rest[open + 1..];
        let close = after
            .find('}')
            .ok_or_else(|| format!("unclosed '{{' in {token:?}"))?;
        out.push(&after[..close]);
        rest = &after[close + 1..];
    }
    Ok(out)
}

impl AdapterDef {
    /// Parse and validate an adapter TOML (placeholders known, seed range sane, outputs present
    /// for `command`, executable absent for `native`).
    pub fn from_toml(text: &str) -> crate::Result<Self> {
        let def: Self = toml::from_str(text)?;
        let problems = def.problems();
        if problems.is_empty() {
            Ok(def)
        } else {
            Err(crate::Error::InvalidAdapter {
                id: def.id,
                problems,
            })
        }
    }

    fn problems(&self) -> Vec<String> {
        let mut p = Vec::new();
        if !["illumina", "ont", "pacbio"].contains(&self.platform.as_str()) {
            p.push(format!("unknown platform {:?}", self.platform));
        }
        for q in &self.quantity {
            if q != "coverage" && q != "reads" {
                p.push(format!("unknown quantity {q:?}"));
            }
        }
        match self.kind {
            AdapterKind::Native => {
                if self.executable.is_some() {
                    p.push("native adapter must not set executable".into());
                }
            }
            AdapterKind::Command => self.command_problems(&mut p),
        }
        p
    }

    fn command_problems(&self, p: &mut Vec<String>) {
        if self.executable.as_deref().is_none_or(str::is_empty) {
            p.push("command adapter needs executable".into());
        }
        if self.quantity.is_empty() {
            p.push("command adapter needs quantity".into());
        }
        match &self.seed {
            None => p.push("command adapter needs [seed]".into()),
            Some(s) if s.min > s.max => p.push(format!("seed.min {} > seed.max {}", s.min, s.max)),
            Some(s) if s.mode != "flag" && s.mode != "unsupported" => {
                p.push(format!("unknown seed.mode {:?}", s.mode));
            }
            Some(_) => {}
        }
        match &self.outputs {
            None => p.push("command adapter needs [outputs]".into()),
            Some(o) => {
                if o.format != "fastq" {
                    p.push(format!(
                        "outputs.format {:?} unsupported (fastq only)",
                        o.format
                    ));
                }
                if o.reads.is_empty() || o.reads.len() > 2 {
                    p.push("outputs.reads needs 1 (single-end) or 2 (R1, R2) entries".into());
                }
            }
        }
        match &self.origin {
            None => p.push("command adapter needs [origin]".into()),
            Some(o) => origin_problems(o, self.outputs.as_ref(), p),
        }
        let optional: Vec<&str> = self
            .optional_pairs
            .iter()
            .map(|[_, ph]| ph.as_str())
            .collect();
        let outputs = self
            .outputs
            .iter()
            .flat_map(|o| o.reads.iter().chain(&o.truth));
        let tokens = self
            .args
            .iter()
            .chain(outputs)
            .chain(self.optional_pairs.iter().flatten());
        for token in tokens {
            match placeholders(token) {
                Err(e) => p.push(e),
                Ok(names) => {
                    for name in names {
                        self.check_placeholder(name, token, &optional, p);
                    }
                }
            }
        }
    }

    fn check_placeholder(&self, name: &str, token: &str, optional: &[&str], p: &mut Vec<String>) {
        if let Some(k) = name.strip_prefix("param.") {
            if !self.params.contains_key(k) && !optional.contains(&token) {
                p.push(format!("{{param.{k}}} is not in params and not optional"));
            }
        } else if !PLACEHOLDERS.contains(&name) {
            p.push(format!("unknown placeholder {{{name}}} in {token:?}"));
        }
    }

    /// Map a derived u64 seed into this adapter's `[min, max]` range.
    #[must_use]
    pub fn map_seed(&self, seed: u64) -> u64 {
        let Some(s) = &self.seed else { return seed };
        // `None` = the range is all of u64, so every seed is already in range.
        match (s.max - s.min).checked_add(1) {
            Some(span) => s.min + seed % span,
            None => seed,
        }
    }
}

fn origin_problems(o: &OriginSpec, outputs: Option<&OutputSpec>, p: &mut Vec<String>) {
    if o.coord_base > 1 {
        p.push(format!(
            "origin.coord_base must be 0 or 1, not {}",
            o.coord_base
        ));
    }
    match o.kind.as_str() {
        "maf" if outputs.is_some_and(|out| out.truth.is_none()) => {
            p.push("origin maf needs outputs.truth".into());
        }
        "haplotype_only" | "maf" => {}
        "name_regex" => match o.regex.as_deref().map(parse_template) {
            None => p.push("origin name_regex needs regex (a name template)".into()),
            Some(Err(e)) => p.push(e),
            Some(Ok(_)) => {}
        },
        // ponytail: no SAM/BAM origins in v0.1; upgrade: plain SAM parser, then noodles for BAM.
        k => p.push(format!(
            "origin.kind {k:?} unsupported (name_regex, maf, haplotype_only)"
        )),
    }
}

#[derive(Debug, PartialEq, Eq)]
enum Part<'a> {
    Lit(&'a str),
    Field(&'a str),
}

/// Parse an origin name template such as `fake{_}:{start}-{end}:{strand}`.
fn parse_template(t: &str) -> Result<Vec<Part<'_>>, String> {
    let mut parts = Vec::new();
    let mut rest = t;
    while let Some(open) = rest.find('{') {
        if open > 0 {
            parts.push(Part::Lit(&rest[..open]));
        }
        let after = &rest[open + 1..];
        let close = after
            .find('}')
            .ok_or_else(|| format!("unclosed '{{' in template {t:?}"))?;
        let f = &after[..close];
        if !["start", "end", "len", "strand", "_"].contains(&f) {
            return Err(format!("template {t:?}: unknown field {{{f}}}"));
        }
        parts.push(Part::Field(f));
        rest = &after[close + 1..];
    }
    if !rest.is_empty() {
        parts.push(Part::Lit(rest));
    }
    let has = |f| parts.contains(&Part::Field(f));
    if !has("start") || has("end") == has("len") {
        return Err(format!(
            "template {t:?} needs {{start}} and exactly one of {{end}}, {{len}}"
        ));
    }
    Ok(parts)
}

fn field_ok(field: &str, v: &str) -> bool {
    match field {
        "_" => true,
        "strand" => matches!(v, "+" | "-" | "F" | "R"),
        _ => !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()),
    }
}

/// Whole-string match with backtracking; `caps` collects `(field, value)`.
fn match_parts<'a>(parts: &[Part<'_>], s: &'a str, caps: &mut Vec<(String, &'a str)>) -> bool {
    match parts.split_first() {
        None => s.is_empty(),
        Some((Part::Lit(l), rest)) => s
            .strip_prefix(l)
            .is_some_and(|t| match_parts(rest, t, caps)),
        Some((Part::Field(f), rest)) => {
            let ends = s.char_indices().map(|(i, _)| i).skip(1).chain([s.len()]);
            for end in std::iter::once(0).chain(ends) {
                let (v, t) = s.split_at(end);
                if !field_ok(f, v) {
                    continue;
                }
                caps.push(((*f).to_string(), v));
                if match_parts(rest, t, caps) {
                    return true;
                }
                caps.pop();
            }
            false
        }
    }
}

impl OriginSpec {
    /// Origin of one read from its name with the `name_regex` template (`{start}`, `{end}` or
    /// `{len}`, optional `{strand}` in `+ - F R`, `{_}` = anything; whole-name match).
    /// `Ok(None)` for a 1-based start of 0 (no template position, e.g. `ReSeq2` adapter-only pairs).
    /// Unknown strand is `'.'`.
    ///
    /// ponytail: a name template, not a regex (no regex crate); upgrade: `regex` if a tool's
    /// names need alternation or classes.
    pub fn name_origin(&self, name: &str) -> Result<Option<(u64, u64, char)>, String> {
        let t = self.regex.as_deref().ok_or("origin has no name template")?;
        let parts = parse_template(t)?;
        let mut caps = Vec::new();
        if !match_parts(&parts, name, &mut caps) {
            return Err(format!("read name {name:?} does not match template {t:?}"));
        }
        let get = |f: &str| caps.iter().find(|(k, _)| k == f).map(|(_, v)| *v);
        let num = |f: &str| {
            get(f)
                .map(str::parse::<u64>)
                .transpose()
                .map_err(|e| e.to_string())
        };
        let start = num("start")?.ok_or("template has no {start}")?;
        let end = match num("end")? {
            Some(e) => e,
            None => start
                .checked_add(num("len")?.unwrap_or(0))
                .ok_or("start + len overflows")?,
        };
        let strand = match get("strand") {
            Some("+" | "F") => '+',
            Some("-" | "R") => '-',
            _ => '.',
        };
        let start = match (self.coord_base, start) {
            (1, 0) => return Ok(None),
            (1, s) => s - 1,
            (_, s) => s,
        };
        if start > end {
            return Err(format!("read name {name:?}: start {start} > end {end}"));
        }
        Ok(Some((start, end, strand)))
    }
}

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
    fn count(&self, q: Quantity, len: usize) -> crate::Result<u64> {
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
fn revcomp(s: &[u8]) -> Vec<u8> {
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
            let start = rng.below(len);
            let end = (start + self.fragment_len(&mut rng, len)).min(len);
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
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read_adapter(name: &str) -> &'static str {
        match name {
            "native_basic" => include_str!("../../../adapters/native_basic.toml"),
            "fake" => include_str!("../../../adapters/fake.toml"),
            "reseq2" => include_str!("../../../adapters/reseq2.toml"),
            "pbsim3_hifi" => include_str!("../../../adapters/pbsim3_hifi.toml"),
            "nanosim" => include_str!("../../../adapters/nanosim.toml"),
            _ => unreachable!(),
        }
    }

    #[test]
    fn shipped_adapters_parse() {
        for name in ["native_basic", "fake", "reseq2", "pbsim3_hifi", "nanosim"] {
            let def = AdapterDef::from_toml(read_adapter(name)).unwrap();
            assert_eq!(def.id, name);
        }
        let nanosim = AdapterDef::from_toml(read_adapter("nanosim")).unwrap();
        assert_eq!(nanosim.seed.unwrap().determinism, Determinism::None);
        let native = AdapterDef::from_toml(read_adapter("native_basic")).unwrap();
        let nb = NativeBasic::from_def(&native).unwrap();
        assert_eq!(
            (nb.read_len, nb.fragment_mean, nb.qual),
            (150, Some(400), 30)
        );
    }

    const FAKE: &str = r#"
id = "t"
platform = "illumina"
kind = "command"
executable = "x"
args = ["--in", "{input}", "--seed", "{seed}", "-p", "{param.opt}"]
optional_pairs = [["-p", "{param.opt}"]]
quantity = ["coverage"]
[seed]
mode = "flag"
min = 5
max = 9
determinism = "exact"
[outputs]
reads = ["{out_dir}/r.fq"]
format = "fastq"
[origin]
kind = "haplotype_only"
"#;

    fn problems(text: &str) -> Vec<String> {
        match AdapterDef::from_toml(text) {
            Err(crate::Error::InvalidAdapter { problems, .. }) => problems,
            other => panic!("expected InvalidAdapter, got {other:?}"),
        }
    }

    #[test]
    fn validation_rejects_bad_templates() {
        assert!(AdapterDef::from_toml(FAKE).is_ok());
        let p = problems(&FAKE.replace("{seed}\"", "{sed}\""));
        assert!(p[0].contains("unknown placeholder {sed}"), "{p:?}");
        let p = problems(&FAKE.replace("optional_pairs = [[\"-p\", \"{param.opt}\"]]", ""));
        assert!(p[0].contains("{param.opt} is not in params"), "{p:?}");
        let p = problems(&FAKE.replace("min = 5", "min = 10"));
        assert!(p[0].contains("seed.min 10 > seed.max 9"), "{p:?}");
        assert!(
            problems(&FAKE.replace(
                "[seed]\nmode = \"flag\"\nmin = 5\nmax = 9\ndeterminism = \"exact\"\n",
                ""
            ))
            .contains(&"command adapter needs [seed]".to_string())
        );
        let p = problems(&FAKE.replace("executable = \"x\"\n", ""));
        assert!(
            p.contains(&"command adapter needs executable".to_string()),
            "{p:?}"
        );
        let p = problems(&FAKE.replace("haplotype_only", "sam"));
        assert!(p[0].contains("unsupported"), "{p:?}");
        let p = problems("id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nexecutable = \"y\"\n");
        assert_eq!(
            p,
            vec!["native adapter must not set executable".to_string()]
        );
        // Unknown keys are TOML errors, not silently ignored.
        assert!(matches!(
            AdapterDef::from_toml(&format!("bogus = 1\n{FAKE}")),
            Err(crate::Error::Toml(_))
        ));
    }

    #[test]
    fn map_seed_ranges() {
        let mut def = AdapterDef::from_toml(FAKE).unwrap();
        assert_eq!(def.map_seed(0), 5);
        assert_eq!(def.map_seed(4), 9);
        assert_eq!(def.map_seed(u64::MAX), 5); // u64::MAX % 5 == 0
        let s = def.seed.as_mut().unwrap();
        (s.min, s.max) = (0, u64::MAX);
        assert_eq!(def.map_seed(u64::MAX), u64::MAX);
        let s = def.seed.as_mut().unwrap();
        (s.min, s.max) = (1, u64::MAX);
        assert_eq!(def.map_seed(u64::MAX), 1); // u64::MAX % u64::MAX == 0
        assert_eq!(def.map_seed(3), 4);
        let s = def.seed.as_mut().unwrap();
        (s.min, s.max) = (7, 7);
        assert_eq!(def.map_seed(123_456), 7);
    }

    fn origin(t: &str, base: u8) -> OriginSpec {
        OriginSpec {
            kind: "name_regex".into(),
            regex: Some(t.into()),
            coord_base: base,
        }
    }

    #[test]
    fn name_templates() {
        let fake = origin("fake{_}:{start}-{end}:{strand}", 0);
        assert_eq!(
            fake.name_origin("fake12:599-639:-"),
            Ok(Some((599, 639, '-')))
        );
        assert!(fake.name_origin("fake1:5-x:+").is_err());
        assert!(fake.name_origin("other1:5-9:+").is_err());
        let reseq = origin("tll{_}_{_}:{start}:{_}:{end}:{_}", 1);
        let name = "tll0_17:101:hap_1:250:1:1337:1337";
        assert_eq!(reseq.name_origin(name), Ok(Some((100, 250, '.'))));
        assert_eq!(reseq.name_origin("tll0_3:0:hap1:0:1:1337:1337"), Ok(None));
        // Backtracking: `{_}` may contain the delimiter.
        let nano = origin("{_}_{start}_aligned_{_}_{strand}_{_}_{len}_{_}", 0);
        assert_eq!(
            nano.name_origin("hap_1_40_aligned_7_R_0_120_3"),
            Ok(Some((40, 160, '-')))
        );
        assert!(parse_template("{start}").is_err());
        assert!(parse_template("{start}{end}{foo}").is_err());
        assert!(parse_template("{start}-{end}-{len}").is_err());
    }

    fn us(x: u64) -> usize {
        usize::try_from(x).unwrap()
    }

    fn native(fragment_mean: Option<u32>, error_rate: f64) -> NativeBasic {
        NativeBasic {
            id: "nb".into(),
            read_len: 50,
            fragment_mean,
            fragment_sd: 20,
            error_rate,
            qual: 30,
        }
    }

    #[test]
    fn native_from_def_validates() {
        let def = |params: &str| {
            AdapterDef::from_toml(&format!(
                "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ {params} }}\n"
            ))
            .unwrap()
        };
        let nb = NativeBasic::from_def(&def("read_len = \"100\"")).unwrap();
        assert_eq!((nb.fragment_mean, nb.fragment_sd, nb.qual), (None, 0, 30));
        for bad in [
            "read_len = \"0\"",
            "read_len = \"x\"",
            "read_len = \"9\", error_rate = \"2\"",
            "read_len = \"9\", qual = \"94\"",
            "read_len = \"9\", foo = \"1\"",
        ] {
            assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
        }
    }

    #[test]
    fn native_read_counts() {
        assert_eq!(
            native(None, 0.0)
                .count(Quantity::Coverage(10.0), 1000)
                .unwrap(),
            200
        );
        assert_eq!(
            native(Some(300), 0.0)
                .count(Quantity::Coverage(10.0), 1001)
                .unwrap(),
            101
        );
        assert_eq!(
            native(None, 0.0).count(Quantity::Reads(7), 1000).unwrap(),
            7
        );
        assert!(
            native(None, 0.0)
                .count(Quantity::Coverage(f64::NAN), 10)
                .is_err()
        );
        assert_eq!(revcomp(b"AACGT"), b"ACGTT");
    }

    #[test]
    #[ignore = "needs rng (merged later)"]
    fn native_reads_match_origins() {
        let seq: Vec<u8> = (0..2000u32)
            .map(|i| b"ACGT"[(i * 7 % 13 % 4) as usize])
            .collect();
        let job = HaploidJob {
            record: "hap1",
            sequence: &seq,
            quantity: Quantity::Coverage(5.0),
            seed: 42,
            threads: 1,
        };
        let sim = native(Some(120), 0.0);
        let out = sim.simulate(&job).unwrap();
        assert_eq!(out, sim.simulate(&job).unwrap(), "same seed, same reads");
        let r2 = out.r2.as_ref().unwrap();
        assert_eq!(out.r1.len(), 100);
        for ((a, b), o) in out.r1.iter().zip(r2).zip(&out.origins) {
            let (s, e, strand) = o.unwrap();
            let frag = &seq[us(s)..us(e)];
            let rl = frag.len().min(50);
            let (fwd, rev) = (&frag[..rl], revcomp(&frag[frag.len() - rl..]));
            let (x, y) = if strand == '+' {
                (fwd.to_vec(), rev)
            } else {
                (rev, fwd.to_vec())
            };
            assert_eq!((&a.seq, &b.seq), (&x, &y));
            assert_eq!(a.name, b.name);
        }
        let noisy = native(None, 0.5).simulate(&job).unwrap();
        let diffs = noisy.r1.iter().zip(&noisy.origins).filter(|(r, o)| {
            let (s, e, strand) = o.unwrap();
            let t = &seq[us(s)..us(e)];
            let truth = if strand == '+' {
                t.to_vec()
            } else {
                revcomp(t)
            };
            r.seq != truth
        });
        assert!(diffs.count() > 0);
    }
}
