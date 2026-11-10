//! Validation of `reference` segments (reference-genome intervals inside a region pack).

use std::collections::BTreeMap;

use super::{Orientation, Pack, Report, Segment, Span, Strand};

impl Pack {
    /// `reference` segments: base segments only, one non-empty span per build inside its
    /// interval, in reference order without overlap; no variant, rule or count names one.
    pub(super) fn check_reference_segments(&self, r: &mut Report) {
        let refs: Vec<(&str, &BTreeMap<String, Span>)> = self
            .segments
            .iter()
            .filter_map(|s| match s {
                Segment::Reference { id, builds } => Some((id.as_str(), builds)),
                _ => None,
            })
            .collect();
        for (i, ac) in self.allele_classes.iter().enumerate() {
            for seg in &ac.segments {
                if matches!(seg, Segment::Reference { .. }) || refs.iter().any(|x| x.0 == seg.id())
                {
                    r.errors.push(format!(
                        "allele_classes/{i} ({}): segment {} is or replaces a reference segment",
                        ac.id,
                        seg.id()
                    ));
                }
            }
        }
        let named = self.variants.values().map(|v| ("variant", &v.segment));
        let named = named
            .chain(
                self.variant_rules
                    .iter()
                    .map(|v| ("variant_rule", &v.segment)),
            )
            .chain(
                self.ranges
                    .iter()
                    .flat_map(|x| &x.counted_segments)
                    .map(|s| ("ranges.counted_segments", s)),
            );
        for (what, s) in named.filter(|(_, s)| refs.iter().any(|x| x.0 == s.as_str())) {
            r.errors.push(format!(
                "{what}: {s} is a reference segment (it has no units)"
            ));
        }
        self.check_reference_spans(&refs, r);
    }

    /// Per build: every reference segment has a non-empty span inside the locus interval, and the
    /// spans follow reference order without overlap.
    fn check_reference_spans(&self, refs: &[(&str, &BTreeMap<String, Span>)], r: &mut Report) {
        for (id, builds) in refs {
            for b in builds.keys().filter(|b| !self.builds.contains_key(*b)) {
                r.errors
                    .push(format!("segment {id}: interval for unknown build {b}"));
            }
        }
        let gene_minus =
            self.unit_orientation == Orientation::Gene && self.identity.strand == Strand::Minus;
        for (b, c) in &self.builds {
            let mut spans = Vec::new();
            for (id, builds) in refs {
                match builds.get(b) {
                    None => r
                        .errors
                        .push(format!("segment {id}: no interval for build {b}")),
                    Some(sp)
                        if !(c.start0 <= sp.start0 && sp.start0 < sp.end && sp.end <= c.end) =>
                    {
                        r.errors.push(format!(
                            "segment {id}: builds.{b} [{}, {}) is empty or outside the locus interval [{}, {})",
                            sp.start0, sp.end, c.start0, c.end
                        ));
                    }
                    Some(sp) => spans.push(sp),
                }
            }
            // A reference segment copies the FASTA as is, so a patch there would be ignored.
            for p in &c.patches {
                if spans.iter().any(|s| p.start0 < s.end && s.start0 < p.end) {
                    r.errors.push(format!(
                        "builds.{b}: patch [{}, {}) overlaps a reference segment",
                        p.start0, p.end
                    ));
                }
            }
            // Assembly flips the segment order for gene-minus packs and reverse builds.
            if gene_minus != c.reverse {
                spans.reverse();
            }
            if spans.windows(2).any(|w| w[0].end > w[1].start0) {
                r.errors.push(format!(
                    "builds.{b}: reference segments overlap or are not in reference order"
                ));
            }
        }
    }
}
