//! Validation of `reference` segments (reference-genome intervals inside a region pack).

use std::collections::BTreeMap;

use super::{Orientation, Pack, Report, Segment, Span, Strand};

type Ref<'a> = (&'a str, &'a BTreeMap<String, Span>);

fn refs(segments: &[Segment]) -> Vec<Ref<'_>> {
    segments
        .iter()
        .filter_map(|s| match s {
            Segment::Reference { id, builds } => Some((id.as_str(), builds)),
            _ => None,
        })
        .collect()
}

impl Pack {
    /// `reference` segments (base or allele class): one non-empty span per build inside its
    /// interval; base ones in reference order without overlap, and no two overlapping on one
    /// class's haplotype; no variant, rule or count names a base one.
    pub(super) fn check_reference_segments(&self, r: &mut Report) {
        let base = refs(&self.segments);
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
        for (what, s) in named.filter(|(_, s)| base.iter().any(|x| x.0 == s.as_str())) {
            r.errors.push(format!(
                "{what}: {s} is a reference segment (it has no units)"
            ));
        }
        let class_refs = self.allele_classes.iter().flat_map(|c| refs(&c.segments));
        for x in base.iter().copied().chain(class_refs) {
            self.check_reference_span(x, r);
        }
        self.check_reference_order(&base, r);
        self.check_class_overlap(r);
    }

    /// Every build has a non-empty span inside the locus interval that no patch overlaps.
    fn check_reference_span(&self, (id, builds): Ref<'_>, r: &mut Report) {
        for b in builds.keys().filter(|b| !self.builds.contains_key(*b)) {
            r.errors
                .push(format!("segment {id}: interval for unknown build {b}"));
        }
        for (b, c) in &self.builds {
            match builds.get(b) {
                None => r
                    .errors
                    .push(format!("segment {id}: no interval for build {b}")),
                Some(sp) if !(c.start0 <= sp.start0 && sp.start0 < sp.end && sp.end <= c.end) => {
                    r.errors.push(format!(
                        "segment {id}: builds.{b} [{}, {}) is empty or outside the locus interval [{}, {})",
                        sp.start0, sp.end, c.start0, c.end
                    ));
                }
                // A reference segment copies the FASTA as is, so a patch there would be ignored.
                Some(sp) => {
                    for p in c
                        .patches
                        .iter()
                        .filter(|p| p.start0 < sp.end && sp.start0 < p.end)
                    {
                        r.errors.push(format!(
                            "builds.{b}: patch [{}, {}) overlaps a reference segment",
                            p.start0, p.end
                        ));
                    }
                }
            }
        }
    }

    /// Per build, the base reference segments follow reference order without overlap.
    fn check_reference_order(&self, base: &[Ref<'_>], r: &mut Report) {
        let gene_minus =
            self.unit_orientation == Orientation::Gene && self.identity.strand == Strand::Minus;
        for (b, c) in &self.builds {
            let mut spans: Vec<&Span> = base.iter().filter_map(|x| x.1.get(b)).collect();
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

    /// A class may copy any interval (a paralog, out of order), but not one base twice: a SNP's
    /// reference-position target must name one haplotype base.
    fn check_class_overlap(&self, r: &mut Report) {
        for (i, ac) in self.allele_classes.iter().enumerate() {
            if refs(&ac.segments).is_empty() {
                continue;
            }
            let segs: Vec<Segment> = self
                .segments
                .iter()
                .map(|s| ac.segments.iter().find(|c| c.id() == s.id()).unwrap_or(s))
                .cloned()
                .collect();
            let effective = refs(&segs);
            for b in self.builds.keys() {
                let mut spans: Vec<&Span> = effective.iter().filter_map(|x| x.1.get(b)).collect();
                spans.sort_by_key(|s| s.start0);
                if spans.windows(2).any(|w| w[0].end > w[1].start0) {
                    r.errors.push(format!(
                        "allele_classes/{i} ({}): builds.{b}: reference segments overlap",
                        ac.id
                    ));
                }
            }
        }
    }
}
