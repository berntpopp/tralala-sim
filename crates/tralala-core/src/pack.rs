//! Locus pack types (`tralala-locus-pack/1`), mirroring `schemas/locus-pack.schema.json`.
//!
//! Coordinates are 0-based half-open. Semantic validation lives in [`Pack::validate`]; its
//! executable specification is `.planning/research/tools/validate_pack.py`.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

/// Weights by symbol; normalised by the sampler, so they need not sum to 1.
pub type Weights = BTreeMap<String, f64>;

/// A complete locus pack.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pack {
    pub schema: String,
    pub id: String,
    pub version: String,
    pub licence: String,
    pub attribution: Vec<String>,
    #[serde(default)]
    pub repeat_class: Option<RepeatClass>,
    pub identity: Identity,
    #[serde(default)]
    pub diseases: Vec<Disease>,
    pub chrom_class: ChromClass,
    pub count_convention: String,
    pub unit_orientation: Orientation,
    pub builds: BTreeMap<String, Build>,
    #[serde(default)]
    pub flank_bp: Option<u64>,
    pub units: BTreeMap<String, String>,
    pub segments: Vec<Segment>,
    #[serde(default)]
    pub allele_classes: Vec<AlleleClass>,
    #[serde(default)]
    pub ranges: Option<Ranges>,
    #[serde(default)]
    pub variants: BTreeMap<String, Variant>,
    #[serde(default)]
    pub variant_rules: Vec<VariantRule>,
    #[serde(default)]
    pub paralogs: Vec<Paralog>,
    #[serde(default)]
    pub assays: Assays,
    #[serde(default)]
    pub modules: BTreeMap<String, Module>,
    pub provenance: BTreeMap<String, Vec<Provenance>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RepeatClass {
    PureStr,
    InterruptedStr,
    MotifReplacement,
    Vntr,
    Complex,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Identity {
    pub gene: String,
    #[serde(default)]
    pub hgnc_id: Option<String>,
    #[serde(default)]
    pub mane_select: Option<String>,
    #[serde(default)]
    pub refseq_select: Option<String>,
    pub strand: Strand,
    #[serde(default)]
    pub region_type: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Strand {
    #[serde(rename = "+")]
    Plus,
    #[serde(rename = "-")]
    Minus,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Disease {
    pub name: String,
    #[serde(default)]
    pub mondo: Option<String>,
    #[serde(default)]
    pub omim: Option<String>,
    pub inheritance: String,
    pub association: String,
}

/// Chromosome class; with the sample's sex chromosomes it sets the copy number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChromClass {
    #[serde(rename = "autosome")]
    Autosome,
    X,
    Y,
    #[serde(rename = "MT")]
    Mt,
}

/// Orientation of `units` sequences. `Gene` on a minus-strand locus is reverse-complemented
/// (and the chain reversed) when assembling in reference orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Orientation {
    Reference,
    Gene,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Build {
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    pub reference_allele: ReferenceAllele,
    #[serde(default)]
    pub patches: Vec<Patch>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceAllele {
    #[serde(default)]
    pub copies: Option<f64>,
    #[serde(default)]
    pub tiles_cleanly: Option<bool>,
    #[serde(default)]
    pub normal: Option<bool>,
    #[serde(default)]
    pub structure: Option<String>,
    #[serde(default)]
    pub note: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Patch {
    pub start0: u64,
    pub end: u64,
    pub sequence: String,
    pub reason: String,
}

/// One ordered piece of the locus region.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Segment {
    Fixed {
        id: String,
        sequence: String,
    },
    Choice {
        id: String,
        options: Vec<ChoiceOption>,
    },
    Repeat {
        id: String,
        chain: Chain,
        length: LengthModel,
    },
}

impl Segment {
    /// The segment id, whatever its kind.
    #[must_use]
    pub fn id(&self) -> &str {
        match self {
            Self::Fixed { id, .. } | Self::Choice { id, .. } | Self::Repeat { id, .. } => id,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ChoiceOption {
    pub sequence: String,
    pub weight: f64,
}

/// First-order Markov chain over unit symbols.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chain {
    pub start: Weights,
    pub transitions: BTreeMap<String, Weights>,
    /// Empty means any state may end the chain.
    #[serde(default)]
    pub end_states: Vec<String>,
}

/// Length of a repeat segment, in units of that segment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum LengthModel {
    Fixed {
        value: u32,
    },
    Uniform {
        min: u32,
        max: u32,
    },
    TruncatedNormal {
        mean: f64,
        sd: f64,
        min: u32,
        max: u32,
    },
    /// Keys are unit counts as decimal strings (JSON object keys).
    Empirical {
        pmf: BTreeMap<String, f64>,
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlleleClass {
    pub id: String,
    /// 0 means "only when requested explicitly".
    pub weight: f64,
    #[serde(default)]
    pub label: Option<String>,
    /// Segments that replace the base segment with the same id.
    pub segments: Vec<Segment>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Ranges {
    #[serde(default)]
    pub note: Option<String>,
    #[serde(default)]
    pub counted_segments: Vec<String>,
    #[serde(default)]
    pub zygosity_rule: Option<String>,
    #[serde(default)]
    pub bands: Vec<Band>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Band {
    pub label: String,
    pub min: u32,
    pub max: Option<u32>,
    #[serde(default)]
    pub phenotype: Option<String>,
}

/// A catalogued variant: ordered edits applied to one unit.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Variant {
    pub segment: String,
    pub allowed_units: Vec<String>,
    /// 1-based unit indices where placement is allowed; empty = anywhere.
    #[serde(default)]
    pub allowed_indices: Vec<u32>,
    pub edits: Vec<Edit>,
    #[serde(default)]
    pub net_len: Option<i64>,
    pub kind: String,
    #[serde(default)]
    pub class: Option<String>,
    #[serde(default)]
    pub citation: Option<String>,
    pub strict: bool,
}

/// Replace `del_len` bases starting at 1-based `start` of the *current* unit with `ins`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Edit {
    pub start: u32,
    pub del_len: u32,
    pub ins: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VariantRule {
    pub id: String,
    pub segment: String,
    #[serde(default)]
    pub net_len_mod3: Option<u8>,
    #[serde(default)]
    pub allowed_indices: Vec<u32>,
    pub class: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Paralog {
    pub build: String,
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    #[serde(default)]
    pub note: Option<String>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Assays {
    #[serde(default)]
    pub amplicon: Vec<Amplicon>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Amplicon {
    pub name: String,
    pub forward_primer: String,
    pub reverse_primer: String,
    #[serde(default)]
    pub pcr_bias: Option<PcrParams>,
}

/// PCR efficiency `E(L) = e_max * exp(-alpha * L)` over `cycles`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PcrParams {
    pub e_max: f64,
    pub alpha: f64,
    pub cycles: u32,
}

/// Optional locus plugin; the core never reads `params`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Module {
    pub module: String,
    pub params: serde_json::Value,
}

/// One provenance source. Only `source` is required; other keys are kept verbatim.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Provenance {
    pub source: String,
    #[serde(flatten)]
    pub detail: BTreeMap<String, serde_json::Value>,
}

/// Validation outcome: errors make a pack unusable, warnings are reported.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Report {
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
}

impl Pack {
    /// Parse a pack from JSON and run [`Pack::validate`]; any error becomes [`crate::Error::InvalidPack`].
    pub fn from_json(text: &str) -> crate::Result<(Self, Report)> {
        let pack: Self = serde_json::from_str(text)?;
        let report = pack.validate();
        if report.errors.is_empty() {
            Ok((pack, report))
        } else {
            Err(crate::Error::InvalidPack {
                id: pack.id,
                problems: report.errors,
            })
        }
    }

    /// Semantic rules of `.planning/design/locus-pack-schema.md` §3 (schema shape is enforced by serde).
    #[must_use]
    pub fn validate(&self) -> Report {
        let mut r = Report::default();
        if self.schema != SCHEMA {
            r.errors.push(format!(
                "schema: expected {SCHEMA:?}, got {:?}",
                self.schema
            ));
        }
        self.check_segment_refs(&mut r);
        self.check_builds(&mut r);
        self.check_sequences_and_weights(&mut r);
        let reach_all = self.check_repeats(&mut r);
        for u in self.units.keys().filter(|u| !reach_all.contains(*u)) {
            r.warnings.push(format!(
                "unit '{u}' is unreachable by any chain (only placeable via explicit structure)"
            ));
        }
        self.check_variants(&reach_all, &mut r);
        self.check_provenance(&mut r);
        r
    }

    fn base_ids(&self) -> BTreeSet<&str> {
        self.segments.iter().map(Segment::id).collect()
    }

    /// Unique base ids; allele classes, rules and counted segments name existing base segments.
    fn check_segment_refs(&self, r: &mut Report) {
        let ids = self.base_ids();
        if ids.len() != self.segments.len() {
            r.errors.push("duplicate segment ids".into());
        }
        for (i, ac) in self.allele_classes.iter().enumerate() {
            for seg in ac.segments.iter().filter(|s| !ids.contains(s.id())) {
                r.errors.push(format!(
                    "allele_classes/{i} ({}): segment {} replaces no base segment",
                    ac.id,
                    seg.id()
                ));
            }
        }
        for rule in self
            .variant_rules
            .iter()
            .filter(|v| !ids.contains(v.segment.as_str()))
        {
            r.errors.push(format!(
                "variant_rule {}: unknown segment {}",
                rule.id, rule.segment
            ));
        }
        let counted = self.ranges.iter().flat_map(|x| &x.counted_segments);
        for s in counted.filter(|s| !ids.contains(s.as_str())) {
            r.errors
                .push(format!("ranges.counted_segments: unknown segment {s}"));
        }
    }

    fn check_builds(&self, r: &mut Report) {
        for (b, c) in &self.builds {
            if c.start0 >= c.end {
                r.errors.push(format!("builds.{b}: start0 >= end"));
            }
            for (i, p) in c.patches.iter().enumerate() {
                if !(c.start0 <= p.start0 && p.start0 <= p.end && p.end <= c.end) {
                    r.errors
                        .push(format!("builds.{b}: patch outside locus interval"));
                }
                dna(
                    &format!("builds/{b}/patches/{i}/sequence"),
                    &p.sequence,
                    true,
                    r,
                );
            }
        }
    }

    /// Checks serde cannot express: ACGT alphabet and weight ranges.
    fn check_sequences_and_weights(&self, r: &mut Report) {
        for (u, seq) in &self.units {
            dna(&format!("units/{u}"), seq, false, r);
        }
        for (i, seg) in self.segments.iter().enumerate() {
            check_segment(&format!("segments/{i}"), seg, r);
        }
        for (i, ac) in self.allele_classes.iter().enumerate() {
            weight(&format!("allele_classes/{i}/weight"), ac.weight, true, r);
            for (j, seg) in ac.segments.iter().enumerate() {
                check_segment(&format!("allele_classes/{i}/segments/{j}"), seg, r);
            }
        }
        for (i, a) in self.assays.amplicon.iter().enumerate() {
            dna(
                &format!("assays/amplicon/{i}/forward_primer"),
                &a.forward_primer,
                false,
                r,
            );
            dna(
                &format!("assays/amplicon/{i}/reverse_primer"),
                &a.reverse_primer,
                false,
                r,
            );
        }
    }

    /// Rules 1-3 for every repeat segment (base and allele class); returns all reachable states.
    fn check_repeats(&self, r: &mut Report) -> BTreeSet<String> {
        let mut reach_all = BTreeSet::new();
        let class_segs = self.allele_classes.iter().flat_map(|ac| &ac.segments);
        for seg in self.segments.iter().chain(class_segs) {
            let Segment::Repeat { id, chain, length } = seg else {
                continue;
            };
            let mut named: BTreeSet<&String> =
                chain.start.keys().chain(&chain.end_states).collect();
            for (s, row) in &chain.transitions {
                named.insert(s);
                named.extend(row.keys());
            }
            for s in named.into_iter().filter(|s| !self.units.contains_key(*s)) {
                r.errors
                    .push(format!("segment {id}: state '{s}' has no unit sequence"));
            }
            let reach = reachable(chain);
            let dead =
                |s: &&String| !chain.transitions.contains_key(*s) && !chain.end_states.contains(s);
            for s in reach.iter().filter(dead) {
                r.errors.push(format!(
                    "segment {id}: reachable state '{s}' has no outgoing row and is not an end state"
                ));
            }
            match length_bounds(length) {
                Err(e) => r.errors.push(format!("segment {id}: {e}")),
                Ok((lo, hi)) if lo > hi => r.errors.push(format!("segment {id}: length min > max")),
                Ok((lo, hi)) if !can_end(chain, lo.max(1), hi) => r.errors.push(format!(
                    "segment {id}: no chain of allowed length reaches an end state"
                )),
                Ok(_) => {}
            }
            reach_all.extend(reach);
        }
        reach_all
    }

    fn check_variants(&self, reach_all: &BTreeSet<String>, r: &mut Report) {
        let ids = self.base_ids();
        for (name, v) in &self.variants {
            if !ids.contains(v.segment.as_str()) {
                r.errors
                    .push(format!("variant {name}: unknown segment {}", v.segment));
            }
            let missing: Vec<&String> = v
                .allowed_units
                .iter()
                .filter(|u| !self.units.contains_key(*u))
                .collect();
            if !missing.is_empty() {
                r.errors
                    .push(format!("variant {name}: unknown units {missing:?}"));
            }
            if !v.allowed_units.iter().any(|u| reach_all.contains(u)) {
                r.warnings.push(format!(
                    "variant {name}: no allowed unit is reachable; random placement impossible"
                ));
            }
            for (i, e) in v.edits.iter().enumerate() {
                dna(&format!("variants/{name}/edits/{i}/ins"), &e.ins, true, r);
                if e.start == 0 {
                    r.errors
                        .push(format!("variants/{name}/edits/{i}/start: must be >= 1"));
                }
            }
            let known: BTreeSet<&String> = v
                .allowed_units
                .iter()
                .filter(|u| self.units.contains_key(*u))
                .collect();
            for u in known {
                check_edit_bounds(name, u, self.units[u].len(), &v.edits, r);
            }
        }
    }

    fn check_provenance(&self, r: &mut Report) {
        let present = [
            ("identity", true),
            ("diseases", !self.diseases.is_empty()),
            ("builds", !self.builds.is_empty()),
            ("units", !self.units.is_empty()),
            ("segments", !self.segments.is_empty()),
            ("allele_classes", !self.allele_classes.is_empty()),
            ("ranges", self.ranges.is_some()),
            ("variants", !self.variants.is_empty()),
            ("variant_rules", !self.variant_rules.is_empty()),
            ("assays", !self.assays.amplicon.is_empty()),
            ("modules", !self.modules.is_empty()),
            ("paralogs", !self.paralogs.is_empty()),
        ];
        for (sec, here) in present {
            let (exact, prefix) = (format!("/{sec}"), format!("/{sec}/"));
            if here
                && !self
                    .provenance
                    .keys()
                    .any(|k| *k == exact || k.starts_with(&prefix))
            {
                r.errors.push(format!(
                    "provenance: section /{sec} has no provenance entry"
                ));
            }
        }
        let tree = match serde_json::to_value(self) {
            Ok(t) => t,
            Err(e) => {
                return r
                    .errors
                    .push(format!("provenance: cannot serialise pack: {e}"));
            }
        };
        for k in self
            .provenance
            .keys()
            .filter(|k| resolve(&tree, k).is_none())
        {
            r.errors
                .push(format!("provenance key {k} points at nothing"));
        }
    }
}

const SCHEMA: &str = "tralala-locus-pack/1";

/// Walk a `/`-separated pointer as the Python spec does (null counts as nothing).
fn resolve<'a>(tree: &'a serde_json::Value, key: &str) -> Option<&'a serde_json::Value> {
    key.trim_matches('/')
        .split('/')
        .try_fold(tree, |node, part| {
            match node {
                serde_json::Value::Array(a) => part.parse::<usize>().ok().and_then(|i| a.get(i)),
                serde_json::Value::Object(o) => o.get(part),
                _ => None,
            }
            .filter(|v| !v.is_null())
        })
}

/// Edits are applied in order; each must stay within the unit as edited so far.
fn check_edit_bounds(name: &str, unit: &str, len: usize, edits: &[Edit], r: &mut Report) {
    let mut n = i64::try_from(len).unwrap_or(i64::MAX);
    for e in edits {
        let (s, d) = (i64::from(e.start) - 1, i64::from(e.del_len));
        if s > n || s + d > n {
            r.errors.push(format!(
                "variant {name}: edit {{start: {}, del_len: {}, ins: {:?}}} exceeds unit {unit} (len {n})",
                e.start, e.del_len, e.ins
            ));
        }
        n += i64::try_from(e.ins.len()).unwrap_or(i64::MAX) - d;
    }
}

fn dna(path: &str, seq: &str, allow_empty: bool, r: &mut Report) {
    if seq.is_empty() && !allow_empty {
        r.errors.push(format!("{path}: empty DNA sequence"));
    } else if let Some(c) = seq.chars().find(|c| !matches!(c, 'A' | 'C' | 'G' | 'T')) {
        r.errors.push(format!("{path}: non-ACGT character {c:?}"));
    }
}

fn weight(path: &str, w: f64, allow_zero: bool, r: &mut Report) {
    if !w.is_finite() || w < 0.0 || (w <= 0.0 && !allow_zero) {
        let bound = if allow_zero { ">= 0" } else { "> 0" };
        r.errors
            .push(format!("{path}: weight {w} must be finite and {bound}"));
    }
}

fn check_segment(path: &str, seg: &Segment, r: &mut Report) {
    match seg {
        Segment::Fixed { sequence, .. } => dna(&format!("{path}/sequence"), sequence, true, r),
        Segment::Choice { options, .. } => {
            for (i, o) in options.iter().enumerate() {
                dna(
                    &format!("{path}/options/{i}/sequence"),
                    &o.sequence,
                    true,
                    r,
                );
                weight(&format!("{path}/options/{i}/weight"), o.weight, false, r);
            }
        }
        Segment::Repeat { chain, length, .. } => {
            for (s, w) in &chain.start {
                weight(&format!("{path}/chain/start/{s}"), *w, false, r);
            }
            for (from, row) in &chain.transitions {
                for (to, w) in row {
                    weight(
                        &format!("{path}/chain/transitions/{from}/{to}"),
                        *w,
                        false,
                        r,
                    );
                }
            }
            match length {
                LengthModel::Empirical { pmf } => {
                    for (k, w) in pmf {
                        weight(&format!("{path}/length/pmf/{k}"), *w, true, r);
                    }
                }
                LengthModel::TruncatedNormal { mean, sd, .. }
                    if !mean.is_finite() || !sd.is_finite() || *sd <= 0.0 =>
                {
                    r.errors.push(format!(
                        "{path}/length: mean must be finite, sd finite and > 0"
                    ));
                }
                _ => {}
            }
        }
    }
}

fn reachable(chain: &Chain) -> BTreeSet<String> {
    let mut seen = BTreeSet::new();
    let mut todo: Vec<&String> = chain.start.keys().collect();
    while let Some(s) = todo.pop() {
        if seen.insert(s.clone()) {
            todo.extend(
                chain
                    .transitions
                    .get(s)
                    .into_iter()
                    .flat_map(BTreeMap::keys),
            );
        }
    }
    seen
}

/// Unit-count support `[lo, hi]` of a length model.
fn length_bounds(length: &LengthModel) -> Result<(u32, u32), String> {
    match length {
        LengthModel::Fixed { value } => Ok((*value, *value)),
        LengthModel::Uniform { min, max } | LengthModel::TruncatedNormal { min, max, .. } => {
            Ok((*min, *max))
        }
        LengthModel::Empirical { pmf } => {
            let ks = pmf
                .keys()
                .map(|k| {
                    k.parse::<u32>()
                        .map_err(|_| format!("length pmf key {k:?} is not a unit count"))
                })
                .collect::<Result<Vec<u32>, String>>()?;
            match (ks.iter().min(), ks.iter().max()) {
                (Some(lo), Some(hi)) => Ok((*lo, *hi)),
                _ => Err("length pmf is empty".into()),
            }
        }
    }
}

/// Is some chain of length L in `[lo, hi]` units ending in an end state possible?
fn can_end(chain: &Chain, lo: u32, hi: u32) -> bool {
    if chain.end_states.is_empty() {
        return true;
    }
    let mut frontier: BTreeSet<&String> = chain.start.keys().collect();
    // Frontiers seen once n >= lo: a repeat means the walk cycles without ever ending.
    let mut seen = BTreeSet::new();
    for n in 1..=hi {
        if n >= lo {
            if frontier.iter().any(|s| chain.end_states.contains(s)) {
                return true;
            }
            if !seen.insert(frontier.clone()) {
                return false;
            }
        }
        frontier = frontier
            .iter()
            .filter_map(|s| chain.transitions.get(*s))
            .flat_map(BTreeMap::keys)
            .collect();
        if frontier.is_empty() {
            return false;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(end: &[&str]) -> Chain {
        // A -> A | B, B -> B; ends as given.
        let w = |ks: &[&str]| {
            ks.iter()
                .map(|k| ((*k).to_string(), 1.0))
                .collect::<Weights>()
        };
        Chain {
            start: w(&["A"]),
            transitions: [
                ("A".to_string(), w(&["A", "B"])),
                ("B".to_string(), w(&["B"])),
            ]
            .into(),
            end_states: end.iter().map(|s| (*s).to_string()).collect(),
        }
    }

    #[test]
    fn can_end_respects_bounds_and_cycles() {
        assert!(can_end(&chain(&[]), 1, 1));
        assert!(can_end(&chain(&["B"]), 2, 2));
        assert!(!can_end(&chain(&["B"]), 1, 1));
        // C is never reachable; the cycle check must stop long before u32::MAX.
        assert!(!can_end(&chain(&["C"]), 1, u32::MAX));
    }

    #[test]
    fn reachable_follows_transitions() {
        let r = reachable(&chain(&[]));
        assert_eq!(r.into_iter().collect::<Vec<_>>(), ["A", "B"]);
    }

    #[test]
    fn length_bounds_of_each_model() {
        assert_eq!(length_bounds(&LengthModel::Fixed { value: 3 }), Ok((3, 3)));
        let pmf = [("7".to_string(), 0.5), ("12".to_string(), 0.5)].into();
        assert_eq!(length_bounds(&LengthModel::Empirical { pmf }), Ok((7, 12)));
        let bad = [("x".to_string(), 1.0)].into();
        assert!(length_bounds(&LengthModel::Empirical { pmf: bad }).is_err());
        assert!(
            length_bounds(&LengthModel::Empirical {
                pmf: BTreeMap::new()
            })
            .is_err()
        );
    }

    #[test]
    fn dna_weight_and_edit_checks() {
        let mut r = Report::default();
        dna("p", "ACGT", false, &mut r);
        dna("p", "", true, &mut r);
        weight("w", 0.0, true, &mut r);
        check_edit_bounds(
            "v",
            "u",
            3,
            &[Edit {
                start: 4,
                del_len: 0,
                ins: "A".into(),
            }],
            &mut r,
        );
        assert!(r.errors.is_empty(), "{:?}", r.errors);
        dna("p", "", false, &mut r);
        dna("p", "ACGN", false, &mut r);
        weight("w", 0.0, false, &mut r);
        weight("w", f64::NAN, true, &mut r);
        check_edit_bounds(
            "v",
            "u",
            3,
            &[Edit {
                start: 3,
                del_len: 2,
                ins: String::new(),
            }],
            &mut r,
        );
        assert_eq!(r.errors.len(), 5, "{:?}", r.errors);
    }

    #[test]
    fn resolve_walks_arrays_and_objects() {
        let t = serde_json::json!({"a": [{"b": 1}], "n": null});
        assert!(resolve(&t, "/a/0/b").is_some());
        assert!(resolve(&t, "/a/1").is_none());
        assert!(resolve(&t, "/n").is_none());
        assert!(resolve(&t, "/x").is_none());
    }
}
