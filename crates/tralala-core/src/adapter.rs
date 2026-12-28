//! The read-simulator interface, the command-template model (data only) and the native simulator.
//!
//! A simulator turns ONE haploid sequence into reads. Ploidy, coverage split, seeds, renaming and
//! truth stay in tralala. Process execution lives in the binary crate (`external.rs`).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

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
    /// SAM tags from the header comment, tab-joined (e.g. ccs `rq:f:0.998`), empty if none;
    /// written back after the name, so `minimap2 -y` copies them into the alignment.
    pub tags: String,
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
    /// The `post` commands as run, in order (empty for adapters without `post`).
    pub post_argv: Vec<Vec<String>>,
}

/// Multi-record template simulation job: 1 read (or pair / ZMW) per excised molecule in `templates`.
#[derive(Debug, Clone)]
pub struct TemplateJob<'a> {
    /// Job directory / FASTA stem; records inside `{record}.fa` are named `t0`, `t1`, ...
    pub record: &'a str,
    /// Excised molecule sequences, reference orientation, uppercase ACGT.
    pub templates: &'a [&'a [u8]],
    pub seed: u64,
    pub threads: u32,
}

/// Output of [`ReadSimulator::simulate_templates`]: `templates[i]` indexes `job.templates` for
/// `reads.r1[i]`, and `reads.origins[i]` lies on `job.templates[templates[i]]`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimTemplates {
    pub reads: SimReads,
    pub templates: Vec<usize>,
}

/// Anything that turns one haploid sequence (or a multi-record template FASTA) into reads.
/// `Sync`: the binary runs one simulator on several haplotypes at once.
pub trait ReadSimulator: Sync {
    fn id(&self) -> &str;
    fn simulate(&self, job: &HaploidJob<'_>) -> crate::Result<SimReads>;
    fn simulate_templates(&self, job: &TemplateJob<'_>) -> crate::Result<SimTemplates> {
        let _ = job;
        Err(crate::Error::Simulator {
            id: self.id().to_owned(),
            reason: "adapter does not support multi-record template jobs".into(),
        })
    }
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
    /// Extra commands run in order in the job directory after `args`, e.g. `ccs` on the
    /// tool's output. Each is a full argv (`argv[0]` resolves like `executable`) with the same
    /// placeholders; every one must exit 0.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub post: Vec<Vec<String>>,
    #[serde(default)]
    pub quantity: Vec<String>,
    #[serde(default)]
    pub params: BTreeMap<String, String>,
    /// Key in `params` holding the mean read length in bases, used to convert reads <-> coverage
    /// when the job's quantity is not in `quantity`. Left out of the fingerprint when unset.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub read_len_param: Option<String>,
    /// Skip (zero reads, tool not run) a job whose coverage rounds to 0 reads with the
    /// `read_len_param` length, for tools that fail on it (ReSeq2). Needs `read_len_param`.
    /// Otherwise only an exactly-zero quantity is skipped. Left out of the fingerprint when false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub skip_rounded_zero: bool,
    #[serde(default)]
    pub timeout_s: u64,
    #[serde(default)]
    pub seed: Option<SeedSpec>,
    #[serde(default)]
    pub outputs: Option<OutputSpec>,
    #[serde(default)]
    pub origin: Option<OriginSpec>,
    /// Multi-record template mode (`cas9` molecules); omitted from the fingerprint when unset.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub template: Option<TemplateSpec>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdapterKind {
    Command,
    Native,
}

fn u64_bound<'de, D: serde::Deserializer<'de>>(d: D) -> Result<u64, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Bound {
        Int(u64),
        Text(String),
    }
    match Bound::deserialize(d)? {
        Bound::Int(n) => Ok(n),
        Bound::Text(s) => s.parse().map_err(|_| {
            serde::de::Error::custom(format!("seed bound {s:?} is not an integer in 0..=2^64-1"))
        }),
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SeedSpec {
    pub mode: String,
    /// An integer, or a decimal string for values above `i64::MAX` (TOML integers are i64).
    #[serde(deserialize_with = "u64_bound")]
    pub min: u64,
    #[serde(deserialize_with = "u64_bound")]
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
    /// `name_regex` without `{strand}`: a name whose start is past its end is a reverse-strand
    /// template with the two positions swapped (`ReSeq2`). Left out of the fingerprint when false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub descending_is_reverse: bool,
}

/// `[template]` in `adapters/<id>.toml`: multi-record template mode (1 molecule per FASTA record).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TemplateSpec {
    pub args: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub post: Vec<Vec<String>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub reads: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub truth: Option<String>,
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
        if let Some(k) = &self.read_len_param {
            let len = self.params.get(k).and_then(|v| v.parse::<u64>().ok());
            if len.is_none_or(|n| n == 0) {
                p.push(format!(
                    "read_len_param {k:?} must name a params entry with a length > 0"
                ));
            }
        }
        if self.skip_rounded_zero && self.read_len_param.is_none() {
            p.push("skip_rounded_zero needs read_len_param".into());
        }
        match self.kind {
            AdapterKind::Native => {
                if self.executable.is_some() {
                    p.push("native adapter must not set executable".into());
                }
                if self.template.is_some() {
                    p.push("native adapter must not set [template]".into());
                }
            }
            AdapterKind::Command => self.command_problems(&mut p),
        }
        p
    }

    /// Whether this adapter can run [`ReadSimulator::simulate_templates`] and map every read back
    /// to its template record (`native`, or `command` with `[template]` and truth origins).
    #[must_use]
    pub const fn supports_templates(&self) -> bool {
        matches!(self.kind, AdapterKind::Native) || self.template.is_some()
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
        if self.post.iter().any(Vec::is_empty) {
            p.push("post commands must not be empty".into());
        }
        let tokens = self
            .args
            .iter()
            .chain(outputs)
            .chain(self.optional_pairs.iter().flatten())
            .chain(self.post.iter().flatten());
        for token in tokens {
            self.check_token(token, &optional, p);
        }
        if let Some(t) = &self.template {
            self.template_problems(t, &optional, p);
        }
    }

    fn check_token(&self, token: &str, optional: &[&str], p: &mut Vec<String>) {
        match placeholders(token) {
            Err(e) => p.push(e),
            Ok(names) => {
                for name in names {
                    self.check_placeholder(name, token, optional, p);
                }
            }
        }
    }

    fn template_problems(&self, t: &TemplateSpec, optional: &[&str], p: &mut Vec<String>) {
        if t.args.is_empty() {
            p.push("template.args must not be empty".into());
        }
        if t.post.iter().any(Vec::is_empty) {
            p.push("template.post commands must not be empty".into());
        }
        if t.reads.len() > 2 {
            p.push("template.reads needs at most 2 (R1, R2) entries".into());
        }
        let ok_origin = self
            .origin
            .as_ref()
            .is_some_and(|o| matches!(o.kind.as_str(), "maf" | "maf_zmw" | "sam"));
        if !ok_origin {
            p.push(
                "[template] needs origin.kind maf, maf_zmw or sam to map reads back to templates"
                    .into(),
            );
        }
        for token in t
            .args
            .iter()
            .chain(t.post.iter().flatten())
            .chain(&t.reads)
            .chain(&t.truth)
        {
            self.check_token(token, optional, p);
            if let Ok(names) = placeholders(token)
                && names.iter().any(|&n| n == "coverage" || n == "reads")
            {
                p.push(format!(
                    "[template] token {token:?} must not use {{coverage}} or {{reads}}"
                ));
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
    if o.descending_is_reverse && o.kind != "name_regex" {
        p.push("origin.descending_is_reverse needs kind name_regex".into());
    }
    match o.kind.as_str() {
        k @ ("maf" | "maf_zmw" | "sam") if outputs.is_some_and(|out| out.truth.is_none()) => {
            p.push(format!("origin {k} needs outputs.truth"));
        }
        // maf_zmw: PacBio consensus reads (`movie/zmw/ccs`) take the span their ZMW's subreads
        // (`movie/zmw/<pass>`) share in the MAF.
        // sam: a plain-text truth SAM (Mason, ART), read through gzip when `.gz`.
        // nanosim: positions from NanoSim genome-mode read names (`nanosim_origin`).
        "haplotype_only" | "maf" | "maf_zmw" | "sam" | "nanosim" => {}
        "name_regex" => match o.regex.as_deref().map(parse_template) {
            None => p.push("origin name_regex needs regex (a name template)".into()),
            Some(Err(e)) => p.push(e),
            Some(Ok(parts))
                if o.descending_is_reverse && parts.contains(&Part::Field("strand")) =>
            {
                p.push("origin.descending_is_reverse conflicts with a {strand} field".into());
            }
            Some(Ok(_)) => {}
        },
        // ponytail: no BAM truth (needs a BGZF/BAM reader); upgrade: noodles behind an ADR.
        k => p.push(format!(
            "origin.kind {k:?} unsupported (name_regex, maf, maf_zmw, sam, nanosim, haplotype_only)"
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
fn match_parts<'p, 'a>(parts: &[Part<'p>], s: &'a str, caps: &mut Vec<(&'p str, &'a str)>) -> bool {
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
                caps.push((f, v));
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
    /// Unknown strand is `'.'`; with `descending_is_reverse`, start > end means `-` (positions swapped).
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
        let get = |f: &str| caps.iter().find(|(k, _)| *k == f).map(|(_, v)| *v);
        let num = |f: &str| {
            get(f)
                .map(str::parse::<u64>)
                .transpose()
                .map_err(|e| e.to_string())
        };
        let to_zero = |s: u64| match (self.coord_base, s) {
            (1, 0) => None,
            (1, x) => Some(x - 1),
            (_, x) => Some(x),
        };
        let start = num("start")?.ok_or("template has no {start}")?;
        let (start, end, strand) = if let Some(e) = num("end")? {
            let (s, e, strand) = match get("strand") {
                Some("+" | "F") => (start, e, '+'),
                Some("-" | "R") => (start, e, '-'),
                _ if self.descending_is_reverse && start > e => (e, start, '-'),
                _ if self.descending_is_reverse => (start, e, '+'),
                _ => (start, e, '.'),
            };
            let Some(s) = to_zero(s) else {
                return Ok(None);
            };
            (s, e, strand)
        } else {
            let Some(s) = to_zero(start) else {
                return Ok(None);
            };
            let e = s
                .checked_add(num("len")?.unwrap_or(0))
                .ok_or("start + len overflows")?;
            let strand = match get("strand") {
                Some("+" | "F") => '+',
                Some("-" | "R") => '-',
                _ if self.descending_is_reverse => '+',
                _ => '.',
            };
            (s, e, strand)
        };
        if start > end {
            return Err(format!("read name {name:?}: start {start} > end {end}"));
        }
        Ok(Some((start, end, strand)))
    }
}

/// Origin of a NanoSim genome-mode read from its name
/// `{ref}_{pos}_{aligned|perfect|unaligned}_{idx}_{F|R}_{head}_{middle}_{tail}` (`simulator.py`
/// `simulation_aligned_genome`, `simulation_unaligned`). Parsed right to left from the fixed
/// suffix, so `{ref}` may hold `_`. `pos` is 0-based on the forward strand and `middle` is the
/// reference span (`middle_ref`, the bases cut from the reference), not the read length, so the
/// template is `[pos, pos + middle)`, clamped to `hap_len`. `R` reads are reverse-complemented.
/// Unaligned reads give `Ok(None)`: their position is not where their bases came from.
pub fn nanosim_origin(name: &str, hap_len: u64) -> Result<Option<(u64, u64, char)>, String> {
    let bad = |why: &str| format!("NanoSim read name {name:?}: {why}");
    if name.contains("_chimeric_") {
        // `;`-joined segments with several origins (`--chimeric`, not in the shipped adapter).
        return Err(bad("chimeric reads are unsupported"));
    }
    let f: Vec<&str> = name.rsplitn(8, '_').collect();
    let [_tail, middle, _head, strand, _idx, kind, pos, _reference] = f[..] else {
        return Err(bad(
            "expected {ref}_{pos}_{kind}_{idx}_{F|R}_{head}_{middle}_{tail}",
        ));
    };
    let strand = match strand {
        "F" => '+',
        "R" => '-',
        _ => return Err(bad("strand is not F or R")),
    };
    let num = |v: &str| {
        v.parse::<u64>()
            .map_err(|_| bad(&format!("{v:?} is not a number")))
    };
    match kind {
        "unaligned" => Ok(None),
        "aligned" | "perfect" => {
            let start = num(pos)?;
            if start >= hap_len {
                return Err(bad(&format!(
                    "position {start} is past the haplotype ({hap_len} bp)"
                )));
            }
            let end = start.saturating_add(num(middle)?).min(hap_len);
            Ok(Some((start, end, strand)))
        }
        k => Err(bad(&format!("unknown read kind {k:?}"))),
    }
}

mod native;
pub use native::{Homopolymer, IndelLen, NativeBasic, SlipModel, slip_model, slip_read};

#[cfg(test)]
mod tests;
