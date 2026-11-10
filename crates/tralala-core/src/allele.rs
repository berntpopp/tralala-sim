//! Variant edits and haplotype assembly with an exact coordinate map.

use crate::pack::{Edit, Orientation, Pack, Strand};
use crate::sample::Haplotype;

/// Apply edits in order to one unit (positions refer to the current, already-edited unit).
/// Errors name the variant `?`; callers that know the variant replace it.
pub fn apply_edits(unit: &str, edits: &[Edit]) -> crate::Result<String> {
    let mut seq = unit.to_owned();
    for (i, e) in edits.iter().enumerate() {
        let s0 = e.start.checked_sub(1).map(|s| s as usize);
        let end = s0.and_then(|s| s.checked_add(e.del_len as usize));
        match (s0, end) {
            (Some(s0), Some(end))
                if end <= seq.len() && seq.is_char_boundary(s0) && seq.is_char_boundary(end) =>
            {
                seq.replace_range(s0..end, &e.ins);
            }
            _ => {
                return Err(crate::Error::Variant {
                    variant: "?".into(),
                    reason: format!(
                        "edit {} (start {}, del_len {}) out of bounds for unit of {} bp",
                        i + 1,
                        e.start,
                        e.del_len,
                        seq.len()
                    ),
                });
            }
        }
    }
    Ok(seq)
}

/// What a stretch of the assembled haplotype is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MapKind {
    /// Reference flank; `ref_start0` is its reference coordinate.
    Flank { ref_start0: u64 },
    /// A unit of a segment (1-based `index` within the segment).
    Unit {
        segment: String,
        index: u32,
        symbol: String,
        variant: Option<String>,
    },
}

/// `[hap_start, hap_end)` on the assembled haplotype (reference orientation).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MapRecord {
    pub hap_start: u64,
    pub hap_end: u64,
    pub kind: MapKind,
}

/// An assembled haplotype in reference orientation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Assembled {
    pub name: String,
    pub sequence: Vec<u8>,
    /// Sorted, gap-free, covering the whole sequence.
    pub map: Vec<MapRecord>,
}

pub(crate) fn revcomp(seq: &[u8]) -> crate::Result<Vec<u8>> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => Ok(b'T'),
            b'C' => Ok(b'G'),
            b'G' => Ok(b'C'),
            b'T' => Ok(b'A'),
            b'N' => Ok(b'N'),
            b'a' => Ok(b't'),
            b'c' => Ok(b'g'),
            b'g' => Ok(b'c'),
            b't' => Ok(b'a'),
            b'n' => Ok(b'n'),
            other => Err(crate::Error::Variant {
                variant: "assembly".into(),
                reason: format!("cannot reverse-complement base {:?}", char::from(other)),
            }),
        })
        .collect()
}

/// Reference coordinates `(flank5[0], flank3[0])` and the `reverse` flag for `build`.
fn flank_starts(pack: &Pack, build: &str, flank5_len: usize) -> crate::Result<(u64, u64, bool)> {
    let bad = |problem: String| crate::Error::InvalidPack {
        id: pack.id.clone(),
        problems: vec![problem],
    };
    let b = pack
        .builds
        .get(build)
        .ok_or_else(|| bad(format!("no build {build:?}")))?;
    let start = b.start0.checked_sub(flank5_len as u64).ok_or_else(|| {
        bad(format!(
            "builds.{build}: flank5 of {flank5_len} bp runs past position 0"
        ))
    })?;
    Ok((start, b.end, b.reverse))
}

/// Assemble flank5 + segments + flank3 in reference orientation. With
/// `unit_orientation = gene` on a minus-strand pack, the unit chain is reversed and each unit
/// reverse-complemented; `builds[build].reverse` flips that once more (this build's reference reads
/// the other strand). `flank5` ends at `builds[build].start0`, `flank3` starts at its `end`.
pub fn assemble(
    pack: &Pack,
    haplotype: &Haplotype,
    build: &str,
    flank5: &[u8],
    flank3: &[u8],
) -> crate::Result<Assembled> {
    let (flank5_start0, flank3_start0, reverse) = flank_starts(pack, build, flank5.len())?;
    let mut parts: Vec<(Vec<u8>, MapKind)> = Vec::new();
    for seg in &haplotype.segments {
        for (i, u) in seg.units.iter().enumerate() {
            let kind = MapKind::Unit {
                segment: seg.id.clone(),
                index: u32::try_from(i + 1).unwrap_or(u32::MAX),
                symbol: u.symbol.clone(),
                variant: u.variant.clone(),
            };
            parts.push((u.sequence.as_bytes().to_vec(), kind));
        }
    }
    let gene_minus =
        pack.unit_orientation == Orientation::Gene && pack.identity.strand == Strand::Minus;
    if gene_minus != reverse {
        parts.reverse();
        for (seq, _) in &mut parts {
            *seq = revcomp(seq)?;
        }
    }
    if !flank5.is_empty() {
        parts.insert(
            0,
            (
                flank5.to_vec(),
                MapKind::Flank {
                    ref_start0: flank5_start0,
                },
            ),
        );
    }
    if !flank3.is_empty() {
        parts.push((
            flank3.to_vec(),
            MapKind::Flank {
                ref_start0: flank3_start0,
            },
        ));
    }

    let mut sequence = Vec::new();
    let mut map = Vec::with_capacity(parts.len());
    for (seq, kind) in parts {
        let hap_start = sequence.len() as u64;
        sequence.extend_from_slice(&seq);
        map.push(MapRecord {
            hap_start,
            hap_end: sequence.len() as u64,
            kind,
        });
    }
    Ok(Assembled {
        name: haplotype.name.clone(),
        sequence,
        map,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sample::{SegmentInstance, UnitInstance};

    fn edit(start: u32, del_len: u32, ins: &str) -> Edit {
        Edit {
            start,
            del_len,
            ins: ins.into(),
        }
    }

    #[test]
    fn edits_and_bounds() {
        assert_eq!(
            apply_edits("ACGT", &[edit(1, 0, "C")]).ok().as_deref(),
            Some("CACGT")
        );
        assert_eq!(
            apply_edits("ACGT", &[edit(5, 0, "G")]).ok().as_deref(),
            Some("ACGTG")
        );
        assert_eq!(
            apply_edits("ACGT", &[edit(2, 2, "")]).ok().as_deref(),
            Some("AT")
        );
        // Second edit sees the already-edited unit.
        assert_eq!(
            apply_edits("ACGT", &[edit(1, 1, ""), edit(3, 1, "AA")])
                .ok()
                .as_deref(),
            Some("CGAA")
        );
        assert!(apply_edits("ACGT", &[edit(0, 0, "C")]).is_err());
        assert!(apply_edits("ACGT", &[edit(6, 0, "C")]).is_err());
        assert!(apply_edits("ACGT", &[edit(3, 3, "")]).is_err());
    }

    fn pack(strand: &str, orientation: &str) -> Pack {
        let json = format!(
            r#"{{"schema":"tralala-locus-pack/1","id":"T","version":"0","licence":"MIT",
            "attribution":[],"identity":{{"gene":"G","strand":"{strand}"}},
            "chrom_class":"autosome","count_convention":"x","unit_orientation":"{orientation}",
            "builds":{{"b":{{"chrom":"c","start0":100,"end":108,"reference_allele":{{}}}}}},
            "units":{{"A":"AAC","B":"GGT"}},"segments":[],"provenance":{{}}}}"#
        );
        serde_json::from_str(&json).expect("pack")
    }

    fn hap() -> Haplotype {
        let u = |s: &str, q: &str| UnitInstance {
            symbol: s.into(),
            sequence: q.into(),
            variant: None,
        };
        Haplotype {
            name: "T.c1.1".into(),
            copy: 1,
            fraction: 1.0,
            class: "default".into(),
            segments: vec![
                SegmentInstance {
                    id: "r".into(),
                    repeat: true,
                    units: vec![u("A", "AAC"), u("B", "GGT")],
                },
                SegmentInstance {
                    id: "f".into(),
                    repeat: false,
                    units: vec![u("f", "TT")],
                },
            ],

            methylation: None,
            somatic: None,
        }
    }

    fn check_map(a: &Assembled) {
        let mut pos = 0;
        for r in &a.map {
            assert_eq!(r.hap_start, pos);
            pos = r.hap_end;
        }
        assert_eq!(pos, a.sequence.len() as u64);
    }

    #[test]
    fn plus_strand_with_flanks() {
        let a = assemble(&pack("+", "reference"), &hap(), "b", b"GGGG", b"CC").expect("asm");
        assert_eq!(a.sequence, b"GGGGAACGGTTTCC");
        check_map(&a);
        assert_eq!(a.map[0].kind, MapKind::Flank { ref_start0: 96 });
        assert_eq!(
            a.map.last().map(|r| &r.kind),
            Some(&MapKind::Flank { ref_start0: 108 })
        );
        assert!(matches!(&a.map[2].kind, MapKind::Unit { index: 2, symbol, .. } if symbol == "B"));
    }

    #[test]
    fn minus_strand_round_trip() {
        let a = assemble(&pack("-", "gene"), &hap(), "b", b"", b"").expect("asm");
        check_map(&a);
        // Reverse-complement back to gene orientation gives the plain concatenation.
        assert_eq!(revcomp(&a.sequence).expect("rc"), b"AACGGTTT");
        assert!(matches!(&a.map[0].kind, MapKind::Unit { segment, .. } if segment == "f"));
        assert!(matches!(&a.map[2].kind, MapKind::Unit { index: 1, symbol, .. } if symbol == "A"));
        assert_eq!(&a.sequence[5..8], b"GTT");
        // Gene orientation on a plus strand is not flipped.
        let p = assemble(&pack("+", "gene"), &hap(), "b", b"", b"").expect("asm");
        assert_eq!(p.sequence, b"AACGGTTT");
    }

    #[test]
    fn reversed_build() {
        let mut p = pack("+", "reference");
        p.builds.get_mut("b").expect("build").reverse = true;
        let a = assemble(&p, &hap(), "b", b"GGGG", b"CC").expect("asm");
        check_map(&a);
        // Body = revcomp(AAC GGT TT) between the untouched reference flanks.
        assert_eq!(a.sequence, b"GGGGAAACCGTTCC");
        assert_eq!(a.map[0].kind, MapKind::Flank { ref_start0: 96 });
        assert!(matches!(&a.map[1].kind, MapKind::Unit { segment, .. } if segment == "f"));
        assert!(matches!(&a.map[2].kind, MapKind::Unit { index: 2, symbol, .. } if symbol == "B"));
        assert_eq!(&a.sequence[6..9], b"ACC"); // revcomp(GGT)
        assert!(matches!(&a.map[3].kind, MapKind::Unit { index: 1, symbol, .. } if symbol == "A"));
        assert_eq!(&a.sequence[9..12], b"GTT"); // revcomp(AAC)
        assert_eq!(a.map[4].kind, MapKind::Flank { ref_start0: 108 });
    }

    #[test]
    fn reversed_build_of_gene_minus_pack_cancels_out() {
        let mut g = pack("-", "gene");
        g.builds.get_mut("b").expect("build").reverse = true;
        let a = assemble(&g, &hap(), "b", b"", b"").expect("asm");
        assert_eq!(a.sequence, b"AACGGTTT");
    }

    #[test]
    fn build_must_exist_and_fit_flank5() {
        assert!(assemble(&pack("+", "reference"), &hap(), "nope", b"G", b"C").is_err());
        assert!(assemble(&pack("+", "reference"), &hap(), "b", &[b'G'; 101], b"C").is_err());
    }
}
