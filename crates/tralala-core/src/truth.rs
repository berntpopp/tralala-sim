//! Truth outputs: per-haplotype structure and per-read manifest rows.

use std::fmt::Write as _;

use serde::Serialize;

use crate::allele::{Assembled, MapKind};

/// One row of `reads/{adapter}.manifest.tsv`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ManifestRow {
    pub read_id: String,
    pub hap: String,
    pub orig_name: String,
    /// 0-based half-open on the haplotype; `None` when the adapter only knows the haplotype.
    pub hap_start: Option<u64>,
    pub hap_end: Option<u64>,
    pub strand: Option<char>,
    pub first_unit: Option<String>,
    pub last_unit: Option<String>,
    /// Variant names overlapped, comma-joined in TSV.
    pub variants: Vec<String>,
    /// One read (or one mate) covers every unit of every segment plus one flank base each side.
    pub spans_repeat: bool,
    /// The artefact molecule the read came from (`artefact::Molecule::label`); `None` for a
    /// clean template. `hap` is then the parent haplotype and the coordinates are on the molecule.
    pub molecule: Option<String>,
}

/// Annotate one read (template `span`) against a haplotype's coordinate map. `mates` = the R1
/// and R2 lengths of a pair: only `[start, start + head)` and `[end - tail, end)` are sequenced
/// (R1 at the start on `+`, at the end on `-`), so units, variants and `spans_repeat` come from
/// those intervals while `hap_start`/`hap_end` stay the template span.
///
/// Every non-flank map record counts as a unit (the map has no segment kinds; `reference`
/// segments of a region pack are flank records), so `spans_repeat` means one read or mate covers
/// `[first unit start - 1, last unit end + 1)`, every tract and the reference between them.
///
/// ponytail: mate lengths in bases stand in for bp, ignoring simulated indels; upgrade: per-mate
/// origins from the adapter.
#[must_use]
pub fn annotate(
    hap: &Assembled,
    read_id: &str,
    orig_name: &str,
    span: Option<(u64, u64, char)>,
    mates: Option<(u64, u64)>,
) -> ManifestRow {
    let mut row = ManifestRow {
        read_id: read_id.to_string(),
        hap: hap.name.clone(),
        orig_name: orig_name.to_string(),
        hap_start: span.map(|s| s.0),
        hap_end: span.map(|s| s.1),
        strand: span.map(|s| s.2).filter(|&c| c != '.'),
        first_unit: None,
        last_unit: None,
        variants: Vec::new(),
        spans_repeat: false,
        molecule: None,
    };
    let Some((start, end, strand)) = span else {
        return row;
    };
    let (buf, len) = match mates {
        None => ([(start, end), (0, 0)], 1),
        Some((l1, l2)) => {
            let (head, tail) = if strand == '-' { (l2, l1) } else { (l1, l2) };
            (
                [
                    (start, start.saturating_add(head).min(end)),
                    (end.saturating_sub(tail).max(start), end),
                ],
                2,
            )
        }
    };
    let seqd = &buf[..len];
    scan_units(hap, seqd, &mut row);
    let is_unit = |r: &&crate::allele::MapRecord| matches!(r.kind, MapKind::Unit { .. });
    let (u0, u1) = (hap.map.iter().find(is_unit), hap.map.iter().rfind(is_unit));
    row.spans_repeat = matches!((u0, u1), (Some(f), Some(l))
        if seqd.iter().any(|&(s, e)| s < f.hap_start && e > l.hap_end));
    row
}

/// Binary-search `hap.map` for units overlapped by sorted intervals `seqd` without revisiting
/// records shared across overlapping or unit-straddling mates.
fn scan_units(hap: &Assembled, seqd: &[(u64, u64)], row: &mut ManifestRow) {
    let (mut first, mut last, mut next_idx) = (None, None, 0usize);
    for &(s, e) in seqd {
        if s >= e {
            continue;
        }
        let mut idx = hap.map.partition_point(|r| r.hap_end <= s).max(next_idx);
        while let Some(r) = hap.map.get(idx).filter(|r| r.hap_start < e) {
            if let MapKind::Unit {
                segment,
                index,
                symbol,
                variant,
            } = &r.kind
            {
                let u = (segment.as_str(), *index, symbol.as_str());
                first = first.or(Some(u));
                last = Some(u);
                if let Some(v) = variant
                    && !row.variants.contains(v)
                {
                    row.variants.push(v.clone());
                }
            }
            idx += 1;
        }
        next_idx = idx;
    }
    let label = |(seg, idx, sym): (&str, u32, &str)| format!("{seg}:{idx}:{sym}");
    row.first_unit = first.map(label);
    row.last_unit = last.map(label);
}

/// TSV header and rows (tab-separated, `.` for missing values).
#[must_use]
pub fn manifest_tsv(rows: &[ManifestRow]) -> String {
    let opt = |v: Option<String>| v.unwrap_or_else(|| ".".into());
    let mut out = String::from(
        "read_id\thap\torig_name\thap_start\thap_end\tstrand\tfirst_unit\tlast_unit\tvariants\tspans_repeat\tmolecule\n",
    );
    for r in rows {
        let variants = if r.variants.is_empty() {
            ".".into()
        } else {
            r.variants.join(",")
        };
        // Writing to a String cannot fail.
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.read_id,
            r.hap,
            r.orig_name,
            opt(r.hap_start.map(|v| v.to_string())),
            opt(r.hap_end.map(|v| v.to_string())),
            opt(r.strand.map(String::from)),
            opt(r.first_unit.clone()),
            opt(r.last_unit.clone()),
            variants,
            r.spans_repeat,
            opt(r.molecule.clone()),
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::allele::MapRecord;

    /// flank [0,10) + 3 units of 3 bp [10,19) (unit 2 carries variant v1) + flank [19,30).
    fn hap() -> Assembled {
        let unit = |i: u32, s: u64, variant: Option<&str>| MapRecord {
            hap_start: s,
            hap_end: s + 3,
            kind: MapKind::Unit {
                segment: "rep".into(),
                index: i,
                symbol: "CAG".into(),
                variant: variant.map(String::from),
            },
        };
        Assembled {
            name: "hap1".into(),
            sequence: vec![b'A'; 30],
            map: vec![
                MapRecord {
                    hap_start: 0,
                    hap_end: 10,
                    kind: MapKind::Flank { ref_start0: 100 },
                },
                unit(1, 10, None),
                unit(2, 13, Some("v1")),
                unit(3, 16, None),
                MapRecord {
                    hap_start: 19,
                    hap_end: 30,
                    kind: MapKind::Flank { ref_start0: 110 },
                },
            ],
        }
    }

    #[test]
    fn annotate_units_variants_span() {
        let h = hap();
        let r = annotate(&h, "tll:x:hap1:1", "orig", Some((9, 20, '+')), None);
        assert_eq!(r.first_unit.as_deref(), Some("rep:1:CAG"));
        assert_eq!(r.last_unit.as_deref(), Some("rep:3:CAG"));
        assert_eq!(r.variants, vec!["v1".to_string()]);
        assert!(r.spans_repeat);
        // Exactly the units, no flank base on either side: not spanning.
        assert!(!annotate(&h, "a", "o", Some((10, 19, '+')), None).spans_repeat);
        assert!(!annotate(&h, "a", "o", Some((9, 19, '+')), None).spans_repeat);
        let r = annotate(&h, "a", "o", Some((14, 15, '-')), None);
        assert_eq!(
            (r.first_unit.as_deref(), r.last_unit.as_deref()),
            (Some("rep:2:CAG"), Some("rep:2:CAG"))
        );
        let r = annotate(&h, "a", "o", Some((0, 10, '.')), None);
        assert_eq!((r.first_unit, r.strand, r.variants.len()), (None, None, 0));
        let r = annotate(&h, "a", "o", None, None);
        assert_eq!(
            (r.hap_start, r.first_unit, r.spans_repeat),
            (None, None, false)
        );
    }

    #[test]
    fn annotate_pairs_use_sequenced_mates() {
        let h = hap();
        // Template [0, 30) whose 8 bp mates leave the units [10, 19) in the unsequenced gap.
        let r = annotate(&h, "a", "o", Some((0, 30, '+')), Some((8, 8)));
        assert_eq!((r.hap_start, r.hap_end), (Some(0), Some(30)));
        assert_eq!(
            (r.first_unit, r.variants.len(), r.spans_repeat),
            (None, 0, false)
        );
        // R2 (20 bp, at the start on '-') spans the repeat on its own; R1 only touches flank.
        let r = annotate(&h, "a", "o", Some((5, 30, '-')), Some((4, 20)));
        assert_eq!(r.last_unit.as_deref(), Some("rep:3:CAG"));
        assert!(r.spans_repeat);
        // Each mate covers one end of the repeat, none spans it.
        let r = annotate(&h, "a", "o", Some((5, 25, '+')), Some((10, 10)));
        assert_eq!(r.variants, vec!["v1".to_string()]);
        assert!(!r.spans_repeat);
        // Overlapping mates both touching the edited unit [13, 16) do not duplicate variants.
        let r = annotate(&h, "a", "o", Some((10, 19, '+')), Some((6, 6)));
        assert_eq!(
            (r.first_unit.as_deref(), r.last_unit.as_deref()),
            (Some("rep:1:CAG"), Some("rep:3:CAG"))
        );
        assert_eq!(r.variants, vec!["v1".to_string()]);
    }

    #[test]
    fn tsv_layout() {
        let h = hap();
        let rows = [
            annotate(&h, "r1", "o1", Some((9, 20, '+')), None),
            annotate(&h, "r2", "o2", None, None),
        ];
        let tsv = manifest_tsv(&rows);
        let lines: Vec<&str> = tsv.lines().collect();
        assert_eq!(lines.len(), 3);
        assert_eq!(lines[0].split('\t').count(), 11);
        assert_eq!(
            lines[1],
            "r1\thap1\to1\t9\t20\t+\trep:1:CAG\trep:3:CAG\tv1\ttrue\t."
        );
        assert_eq!(lines[2], "r2\thap1\to2\t.\t.\t.\t.\t.\t.\tfalse\t.");
    }
}
