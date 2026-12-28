//! ExpansionHunter catalogue helper: does a run's allele class edit a base literal (#81).

use super::LocusTruth;
use crate::pack::{AlleleClass, Segment};

/// A class used in this run changes a non-empty base literal (e.g. a class that empties an interruption): no
/// per-segment structure describes that allele, so the locus gets the single interval (#81).
pub(super) fn class_edits_literal(l: &LocusTruth<'_>) -> bool {
    let p = l.pack;
    let literal = |id: &str| {
        p.segments
            .iter()
            .find(|s| s.id() == id)
            .and_then(|s| match s {
                Segment::Fixed { sequence, .. } if !sequence.is_empty() => Some(sequence.as_str()),
                _ => None,
            })
    };
    let changes = |c: &AlleleClass| {
        c.segments.iter().any(|s| match (s, literal(s.id())) {
            (Segment::Fixed { sequence, .. }, Some(base)) => sequence != base,
            (_, base) => base.is_some(),
        })
    };
    p.allele_classes
        .iter()
        .filter(|c| l.haps.iter().any(|(h, _)| h.class == c.id))
        .any(changes)
}
