//! Pack parsing and semantic validation (spec: `.planning/research/tools/validate_pack.py`).

use std::collections::{BTreeMap, BTreeSet};

use super::{Chain, Edit, LengthModel, Pack, PcrParams, Report, Segment};
use crate::grammar::length_support;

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
        self.check_patterns(&mut r);
        self.check_segment_refs(&mut r);
        self.check_builds(&mut r);
        self.check_reference_segments(&mut r);
        self.check_arrays(&mut r);
        self.check_sequences_and_weights(&mut r);
        let reach_all = self.check_repeats(&mut r);
        for u in self.units.keys().filter(|u| !reach_all.contains(*u)) {
            r.warnings.push(format!(
                "unit '{u}' is unreachable by any chain (only placeable via explicit structure)"
            ));
        }
        self.check_variants(&reach_all, &mut r);
        self.check_bands(&mut r);
        self.check_provenance(&mut r);
        r
    }

    /// The schema's string `pattern`s that serde cannot express (ACGT ones live in [`dna`]).
    fn check_patterns(&self, r: &mut Report) {
        let id_ok = self
            .id
            .bytes()
            .next()
            .is_some_and(|b| b.is_ascii_alphanumeric())
            && self.id.bytes().all(name_byte);
        pattern("id", &self.id, id_ok, "^[A-Za-z0-9][A-Za-z0-9_.-]*$", r);
        let v: Vec<&str> = self.version.split('.').collect();
        let semver = v.len() == 3 && v.iter().all(|p| digits(p));
        pattern("version", &self.version, semver, "^\\d+\\.\\d+\\.\\d+$", r);
        if let Some(h) = &self.identity.hgnc_id {
            let ok = h.strip_prefix("HGNC:").is_some_and(digits);
            pattern("identity/hgnc_id", h, ok, "^HGNC:\\d+$", r);
        }
        for (i, d) in self.diseases.iter().enumerate() {
            if let Some(m) = &d.mondo {
                let ok = m
                    .strip_prefix("MONDO:")
                    .is_some_and(|n| n.len() == 7 && digits(n));
                pattern(&format!("diseases/{i}/mondo"), m, ok, "^MONDO:\\d{7}$", r);
            }
            if let Some(o) = &d.omim {
                let ok = o.len() == 6 && digits(o);
                pattern(&format!("diseases/{i}/omim"), o, ok, "^\\d{6}$", r);
            }
        }
        self.check_clinvar(r);
        for b in self.builds.keys() {
            let ok = !b.is_empty() && b.bytes().all(name_byte);
            pattern("builds (key)", b, ok, "^[A-Za-z0-9_.-]+$", r);
        }
        for (k, m) in &self.modules {
            let ok = m.module.split_once('/').is_some_and(|(name, n)| {
                !name.is_empty()
                    && name
                        .bytes()
                        .all(|b| matches!(b, b'a'..=b'z' | b'0'..=b'9' | b'-'))
                    && digits(n)
            });
            let path = format!("modules/{k}/module");
            pattern(&path, &m.module, ok, "^[a-z0-9-]+/\\d+$", r);
            if let (true, Err(e)) = (ok, crate::assay::Assay::parse(m)) {
                r.errors.push(format!("modules/{k}: {e}"));
            }
        }
        for k in self.provenance.keys() {
            pattern("provenance (key)", k, k.starts_with('/'), "^/", r);
        }
    }

    /// `ClinVar` records: unique non-zero ids, a P/LP classification, a review status.
    fn check_clinvar(&self, r: &mut Report) {
        let mut seen = BTreeSet::new();
        for (i, c) in self.clinvar.iter().enumerate() {
            let at = format!("clinvar/{i}");
            if c.variation_id == 0 || !seen.insert(c.variation_id) {
                r.errors.push(format!(
                    "{at}: variation_id {} is 0 or repeated",
                    c.variation_id
                ));
            }
            if !super::CLINVAR_CLASSIFICATIONS.contains(&c.classification.as_str()) {
                r.errors.push(format!(
                    "{at}: classification {:?} is not pathogenic / likely pathogenic",
                    c.classification
                ));
            }
            if c.review_status.is_empty() {
                r.errors.push(format!("{at}: empty review_status"));
            }
        }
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
        // "default" is the sampler's name for the unmodified allele (the weight remainder).
        let mut class_ids = BTreeSet::from(["default"]);
        let total: f64 = self.allele_classes.iter().map(|c| c.weight).sum();
        if total > 1.0 + 1e-9 {
            r.errors
                .push(format!("allele_classes: weights sum to {total} > 1"));
        }
        for (i, ac) in self.allele_classes.iter().enumerate() {
            if !class_ids.insert(&ac.id) {
                r.errors.push(format!(
                    "allele_classes/{i}: id {:?} is reserved or repeated",
                    ac.id
                ));
            }
            let seg_ids: BTreeSet<&str> = ac.segments.iter().map(Segment::id).collect();
            if seg_ids.len() != ac.segments.len() {
                r.errors.push(format!(
                    "allele_classes/{i} ({}): duplicate segment ids",
                    ac.id
                ));
            }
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
        if !self.builds.is_empty() && self.builds.values().all(|c| c.reverse) {
            r.errors.push(
                "builds: every build is reverse; write the units in their orientation instead"
                    .into(),
            );
        }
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
        for (i, p) in self.paralogs.iter().enumerate() {
            if p.start0 >= p.end {
                r.errors.push(format!("paralogs/{i}: start0 >= end"));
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
            if let Some(m) = ac.methylation.filter(|m| !(0.0..=1.0).contains(m)) {
                r.errors
                    .push(format!("allele_classes/{i}/methylation: {m} not in [0, 1]"));
            }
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
            // the run falls back to this when the config gives no pcr: check it as the config's is (#83)
            for e in a.pcr_bias.iter().flat_map(PcrParams::check) {
                r.errors.push(format!("assays/amplicon/{i}/pcr_bias: {e}"));
            }
        }
    }

    /// Rules 1-3 for every repeat segment (base and allele class); returns all reachable states.
    fn check_repeats(&self, r: &mut Report) -> BTreeSet<String> {
        let mut reach_all = BTreeSet::new();
        let class_segs = self.allele_classes.iter().flat_map(|ac| &ac.segments);
        for seg in self.segments.iter().chain(class_segs) {
            if let Segment::Array { units, .. } = seg {
                reach_all.extend(units.iter().cloned());
            }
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
            match length_support(length) {
                Err(e) => r.errors.push(format!("segment {id}: {e}")),
                Ok(rs) if rs.iter().any(|(lo, hi)| lo > hi) => {
                    r.errors.push(format!("segment {id}: length min > max"));
                }
                // The sampler emits at least one unit; a 0 would fail mid-run, not here.
                Ok(rs) if rs.iter().any(|(lo, _)| *lo == 0) => r.errors.push(format!(
                    "segment {id}: length model allows 0 units (a repeat has at least 1)"
                )),
                Ok(rs) => {
                    if let Some(n) = unendable(chain, &rs) {
                        r.errors.push(format!(
                            "segment {id}: no chain of length {n} (allowed by the length model) reaches an end state"
                        ));
                    }
                }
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
            ("clinvar", !self.clinvar.is_empty()),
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

pub(super) fn dna(path: &str, seq: &str, allow_empty: bool, r: &mut Report) {
    if seq.is_empty() && !allow_empty {
        r.errors.push(format!("{path}: empty DNA sequence"));
    } else if let Some(c) = seq.chars().find(|c| !matches!(c, 'A' | 'C' | 'G' | 'T')) {
        r.errors.push(format!("{path}: non-ACGT character {c:?}"));
    }
}

/// One string `pattern` of the schema, checked by hand (ECMA semantics: ASCII `\d`, strict `$`).
fn pattern(path: &str, value: &str, ok: bool, pat: &str, r: &mut Report) {
    if !ok {
        r.errors
            .push(format!("{path}: {value:?} does not match {pat}"));
    }
}

/// `^\d+$` with ASCII digits only (Python's `re` would also accept other Unicode digits).
fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

/// `[A-Za-z0-9_.-]`
fn name_byte(b: u8) -> bool {
    b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-')
}

fn weight(path: &str, w: f64, allow_zero: bool, r: &mut Report) {
    if !w.is_finite() || w < 0.0 || (w <= 0.0 && !allow_zero) {
        let bound = if allow_zero { ">= 0" } else { "> 0" };
        r.errors
            .push(format!("{path}: weight {w} must be finite and {bound}"));
    }
}

/// `unit_bp` (when given) is > 0 and divides the fixed sequence.
fn check_unit_bp(path: &str, sequence: &str, unit_bp: Option<u32>, r: &mut Report) {
    if let Some(k) = unit_bp
        && (k == 0 || !sequence.len().is_multiple_of(k as usize))
    {
        r.errors.push(format!(
            "{path}/unit_bp: {k} must be > 0 and divide the sequence length {}",
            sequence.len()
        ));
    }
}

fn check_segment(path: &str, seg: &Segment, r: &mut Report) {
    match seg {
        Segment::Fixed {
            sequence, unit_bp, ..
        } => {
            dna(&format!("{path}/sequence"), sequence, true, r);
            check_unit_bp(path, sequence, *unit_bp, r);
        }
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
                        pattern(
                            &format!("{path}/length/pmf (key)"),
                            k,
                            digits(k),
                            "^\\d+$",
                            r,
                        );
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
        Segment::Reference { .. } | Segment::Array { .. } => {}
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

/// Whether a chain of `n` units can end, for `n` in `1..=hi`: `ok[n - 1]` up to `ok.len()`,
/// then repeating the last `period` entries (`period` 0: no chain is longer than `ok.len()`).
/// The set of states reachable in exactly `n` steps is eventually periodic, so this stops at the
/// first repeated set long before `hi` = `u32::MAX`.
fn end_lengths<'a>(chain: &'a Chain, hi: u32) -> (Vec<bool>, usize) {
    let mut frontier: BTreeSet<&'a String> = chain.start.keys().collect();
    let mut seen: BTreeMap<BTreeSet<&'a String>, usize> = BTreeMap::new();
    let mut ok = Vec::new();
    while ok.len() < hi as usize && !frontier.is_empty() {
        if let Some(m) = seen.insert(frontier.clone(), ok.len()) {
            let period = ok.len() - m;
            return (ok, period);
        }
        ok.push(frontier.iter().any(|s| chain.end_states.contains(*s)));
        frontier = frontier
            .iter()
            .filter_map(|s| chain.transitions.get(*s))
            .flat_map(BTreeMap::keys)
            .collect();
    }
    (ok, 0)
}

/// The first length of positive probability (`support` from [`length_support`]) at which no
/// chain ends in an end state; the runtime sampler would fail on it.
fn unendable(chain: &Chain, support: &[(u32, u32)]) -> Option<u32> {
    if chain.end_states.is_empty() {
        return None;
    }
    let (ok, period) = end_lengths(chain, support.iter().map(|r| r.1).max()?);
    let at = |n: u32| {
        let j = n as usize - 1;
        match (ok.get(j), period) {
            (Some(b), _) => *b,
            (None, 0) => false,
            (None, p) => ok[ok.len() - p + (j - ok.len()) % p],
        }
    };
    // Past `ok.len()` one full period decides every remaining length of a range.
    let (len, step) = (
        u32::try_from(ok.len()).unwrap_or(u32::MAX),
        u32::try_from(period.max(1)).unwrap_or(u32::MAX),
    );
    support
        .iter()
        .flat_map(|&(lo, hi)| lo..=hi.min(lo.max(len).saturating_add(step)))
        .find(|&n| !at(n))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::Weights;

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
    fn every_allowed_length_must_end() {
        assert_eq!(unendable(&chain(&[]), &[(1, 1)]), None);
        assert_eq!(unendable(&chain(&["B"]), &[(2, 2)]), None);
        assert_eq!(unendable(&chain(&["B"]), &[(1, 1)]), Some(1));
        assert_eq!(unendable(&chain(&["B"]), &[(2, u32::MAX)]), None);
        // C is never reachable; the cycle check must stop long before u32::MAX.
        assert_eq!(unendable(&chain(&["C"]), &[(1, u32::MAX)]), Some(1));
        // A <-> B from A ends in B only at even lengths.
        let mut alt = chain(&["B"]);
        alt.transitions = [("A", "B"), ("B", "A")]
            .map(|(f, t)| (f.to_string(), [(t.to_string(), 1.0)].into()))
            .into();
        assert_eq!(unendable(&alt, &[(2, 10)]), Some(3));
        assert_eq!(unendable(&alt, &[(2, 2), (8, 8), (1000, 1000)]), None);
        assert_eq!(unendable(&alt, &[(2, 2), (1001, 1001)]), Some(1001));
        assert_eq!(unendable(&alt, &[(1000, u32::MAX)]), Some(1001));
    }

    #[test]
    fn reachable_follows_transitions() {
        let r = reachable(&chain(&[]));
        assert_eq!(r.into_iter().collect::<Vec<_>>(), ["A", "B"]);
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
    fn fixed_unit_bp_must_divide_the_sequence() {
        let fixed = |unit_bp| Segment::Fixed {
            id: "f".into(),
            sequence: "CAGCAA".into(),
            unit_bp,
        };
        let mut r = Report::default();
        check_segment("s", &fixed(None), &mut r);
        check_segment("s", &fixed(Some(3)), &mut r);
        assert!(r.errors.is_empty(), "{:?}", r.errors);
        check_segment("s", &fixed(Some(4)), &mut r);
        check_segment("s", &fixed(Some(0)), &mut r);
        assert_eq!(r.errors.len(), 2, "{:?}", r.errors);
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
