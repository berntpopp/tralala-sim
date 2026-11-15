//! Classification data the schema cannot check alone: band lists (`ranges.bands` and every
//! `allele_classes[].bands`) and `decoy_sequences`.

use super::validate::dna;
use super::{Band, Pack, Report};

/// The schema's band label enum.
const LABELS: [&str; 8] = [
    "normal",
    "intermediate",
    "premutation",
    "reduced_penetrance",
    "uncertain",
    "pathogenic",
    "risk",
    "contraction_pathogenic",
];

impl Pack {
    /// Every band list is ordered by `min`, never overlaps, and only its last band is open-ended.
    pub(super) fn check_bands(&self, r: &mut Report) {
        if let Some(ranges) = &self.ranges {
            check_list("ranges/bands", &ranges.bands, r);
        }
        for (i, ac) in self.allele_classes.iter().enumerate() {
            check_list(&format!("allele_classes/{i}/bands"), &ac.bands, r);
        }
        for (i, seq) in self.decoy_sequences.iter().enumerate() {
            dna(&format!("decoy_sequences/{i}"), seq, false, r);
        }
    }
}

fn check_list(path: &str, bands: &[Band], r: &mut Report) {
    for (j, b) in bands.iter().enumerate() {
        if !LABELS.contains(&b.label.as_str()) {
            r.errors.push(format!(
                "{path}/{j}/label: unknown band label {:?}",
                b.label
            ));
        }
        if b.max.is_some_and(|max| max < b.min) {
            r.errors.push(format!("{path}/{j}: max < min"));
        }
    }
    for (j, pair) in bands.windows(2).enumerate() {
        match pair[0].max {
            None => r
                .errors
                .push(format!("{path}/{j}: an open-ended band must be the last")),
            Some(max) if max >= pair[1].min => r.errors.push(format!(
                "{path}/{}: min {} not above the previous band's max {max}",
                j + 1,
                pair[1].min
            )),
            Some(_) => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn band(label: &str, min: u32, max: Option<u32>) -> Band {
        Band {
            label: label.into(),
            min,
            max,
            phenotype: None,
        }
    }

    #[test]
    fn band_lists() {
        let mut r = Report::default();
        check_list(
            "b",
            &[band("normal", 6, Some(35)), band("pathogenic", 39, None)],
            &mut r,
        );
        assert!(r.errors.is_empty(), "{:?}", r.errors);
        check_list(
            "b",
            &[
                band("normal", 6, Some(36)),
                band("intermediate", 36, Some(38)),
                band("pathogenic", 39, None),
                band("risk", 50, None),
                band("benign", 60, Some(50)),
            ],
            &mut r,
        );
        assert_eq!(
            r.errors,
            [
                "b/4/label: unknown band label \"benign\"",
                "b/4: max < min",
                "b/1: min 36 not above the previous band's max 36",
                "b/2: an open-ended band must be the last",
                "b/3: an open-ended band must be the last",
            ]
        );
    }
}
