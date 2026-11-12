//! Validation of `array` segments and allele-class block duplications.

use super::{Pack, Report, Segment};

impl Pack {
    /// Every `array` segment is non-empty and names known units; a class `duplicate` names an
    /// `array` segment of that class (its own replacement, else the base one), a block inside it
    /// and at least one copy.
    pub(super) fn check_arrays(&self, r: &mut Report) {
        let class_segs = self.allele_classes.iter().flat_map(|c| &c.segments);
        for seg in self.segments.iter().chain(class_segs) {
            let Segment::Array { id, units } = seg else {
                continue;
            };
            if units.is_empty() {
                r.errors.push(format!("segment {id}: empty unit array"));
            }
            for u in units.iter().filter(|u| !self.units.contains_key(*u)) {
                r.errors
                    .push(format!("segment {id}: unit '{u}' has no unit sequence"));
            }
        }
        for (i, ac) in self.allele_classes.iter().enumerate() {
            let Some(d) = &ac.duplicate else { continue };
            let at = format!("allele_classes/{i} ({}): duplicate", ac.id);
            let seg = ac
                .segments
                .iter()
                .chain(&self.segments)
                .find(|s| s.id() == d.segment);
            let Some(Segment::Array { units, .. }) = seg else {
                r.errors.push(format!(
                    "{at}: segment {} is not an array segment",
                    d.segment
                ));
                continue;
            };
            if !(1 <= d.start && d.start <= d.end && d.end as usize <= units.len()) {
                r.errors.push(format!(
                    "{at}: units {}..={} outside 1..={} of {}",
                    d.start,
                    d.end,
                    units.len(),
                    d.segment
                ));
            }
            // Each copy is materialised in every haplotype, so bound it like somatic components.
            if !(1..=1000).contains(&d.copies) {
                r.errors.push(format!("{at}: copies must be in 1..=1000"));
            }
        }
    }
}
