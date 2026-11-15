//! Variant edits and haplotype assembly with an exact coordinate map.

use std::collections::BTreeMap;

use crate::config::{FlankDeletion, FlankSide};
use crate::pack::{Edit, Orientation, Pack, Segment, Span, Strand};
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

impl Assembled {
    /// `[start, end)` of the pack interval, assembled from `h` with reference flanks of
    /// `(left, right)` bases: the flanks less `h`'s `flank_deletion`.
    #[must_use]
    pub fn body(&self, h: &Haplotype, (left, right): (usize, usize)) -> (usize, usize) {
        let cut = |side| {
            h.flank_deletion
                .filter(|d| d.side == side)
                .map_or(0, |d| usize::try_from(d.length).unwrap_or(0))
        };
        let end = self.sequence.len() - (right - cut(FlankSide::Right));
        (left - cut(FlankSide::Left), end)
    }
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

/// Reference bases around and inside the pack interval of one build.
#[derive(Debug, Clone, Copy, Default)]
pub struct RefSlices<'a> {
    /// Ends at `builds[build].start0`.
    pub flank5: &'a [u8],
    /// The pack interval `[start0, end)`; `reference` segments are cut from it.
    pub body: &'a [u8],
    /// Starts at `builds[build].end`.
    pub flank3: &'a [u8],
}

fn bad(pack: &Pack, problem: String) -> crate::Error {
    crate::Error::InvalidPack {
        id: pack.id.clone(),
        problems: vec![problem],
    }
}

/// The bases of `reference` segment `id` (`builds` is its per-build interval), cut from `body`.
fn reference_bytes(
    pack: &Pack,
    build: &str,
    id: &str,
    builds: &BTreeMap<String, Span>,
    body: &[u8],
) -> crate::Result<(Vec<u8>, MapKind)> {
    let start0 = pack.builds.get(build).map_or(0, |b| b.start0);
    let sp = builds
        .get(build)
        .ok_or_else(|| bad(pack, format!("segment {id}: no interval for {build}")))?;
    let at = |p: u64| usize::try_from(p.saturating_sub(start0)).unwrap_or(usize::MAX);
    let bytes = body.get(at(sp.start0)..at(sp.end)).ok_or_else(|| {
        bad(
            pack,
            format!(
                "segment {id}: the reference body ({} bp) does not cover [{}, {})",
                body.len(),
                sp.start0,
                sp.end
            ),
        )
    })?;
    let kind = MapKind::Flank {
        ref_start0: sp.start0,
    };
    Ok((bytes.to_vec(), kind))
}

/// Assemble flank5 + segments + flank3 in reference orientation. With
/// `unit_orientation = gene` on a minus-strand pack, the segment order is reversed and each unit
/// reverse-complemented; `builds[build].reverse` flips that once more (this build's reference reads
/// the other strand). `reference` segments are genome sequence: cut from `refs.body`, they move
/// with the segment order but are never reverse-complemented.
pub fn assemble(
    pack: &Pack,
    haplotype: &Haplotype,
    build: &str,
    refs: &RefSlices<'_>,
) -> crate::Result<Assembled> {
    let b = pack
        .builds
        .get(build)
        .ok_or_else(|| bad(pack, format!("no build {build:?}")))?;
    let (flank5, flank3) = (refs.flank5, refs.flank3);
    let flank5_start0 = b.start0.checked_sub(flank5.len() as u64).ok_or_else(|| {
        bad(
            pack,
            format!(
                "builds.{build}: flank5 of {} bp runs past position 0",
                flank5.len()
            ),
        )
    })?;
    // (sequence, map kind, genomic: copied from the reference, never reverse-complemented)
    let mut parts: Vec<(Vec<u8>, MapKind, bool)> = Vec::new();
    let class = pack.allele_classes.iter().find(|c| c.id == haplotype.class);
    for seg in &haplotype.segments {
        // The class's replacement, else the base segment (a class may copy a paralog interval).
        let def = class
            .and_then(|c| c.segments.iter().find(|s| s.id() == seg.id))
            .or_else(|| pack.segments.iter().find(|s| s.id() == seg.id));
        if let Some(Segment::Reference { builds, .. }) = def {
            let (bytes, kind) = reference_bytes(pack, build, &seg.id, builds, refs.body)?;
            parts.push((bytes, kind, true));
            continue;
        }
        for (i, u) in seg.units.iter().enumerate() {
            let kind = MapKind::Unit {
                segment: seg.id.clone(),
                index: u32::try_from(i + 1).unwrap_or(u32::MAX),
                symbol: u.symbol.clone(),
                variant: u.variant.clone(),
            };
            parts.push((u.sequence.as_bytes().to_vec(), kind, false));
        }
    }
    let gene_minus =
        pack.unit_orientation == Orientation::Gene && pack.identity.strand == Strand::Minus;
    if gene_minus != b.reverse {
        parts.reverse();
        for (seq, _, genomic) in &mut parts {
            if !*genomic {
                *seq = revcomp(seq)?;
            }
        }
    }
    let del = haplotype.flank_deletion;
    let mut left = flank_parts(flank5, flank5_start0, del, FlankSide::Left)?;
    left.append(&mut parts);
    left.extend(flank_parts(flank3, b.end, del, FlankSide::Right)?);
    Ok(concat(&haplotype.name, left))
}

/// A flank as map parts: one, or two around a `side` deletion with a `ref_start0` jump.
fn flank_parts(
    flank: &[u8],
    start0: u64,
    del: Option<FlankDeletion>,
    side: FlankSide,
) -> crate::Result<Vec<(Vec<u8>, MapKind, bool)>> {
    let del = del.filter(|d| d.side == side).map(|d| d.span(flank.len()));
    let (lo, hi) = del.transpose()?.unwrap_or((flank.len(), flank.len()));
    let part = |a: usize, b: usize| {
        let kind = MapKind::Flank {
            ref_start0: start0 + a as u64,
        };
        (flank[a..b].to_vec(), kind, true)
    };
    Ok([part(0, lo), part(hi, flank.len())]
        .into_iter()
        .filter(|p| !p.0.is_empty())
        .collect())
}

/// Join the parts into one sequence with its gap-free coordinate map.
fn concat(name: &str, parts: Vec<(Vec<u8>, MapKind, bool)>) -> Assembled {
    let mut sequence = Vec::new();
    let mut map = Vec::with_capacity(parts.len());
    for (seq, kind, _) in parts {
        let hap_start = sequence.len() as u64;
        sequence.extend_from_slice(&seq);
        map.push(MapRecord {
            hap_start,
            hap_end: sequence.len() as u64,
            kind,
        });
    }
    Assembled {
        name: name.to_owned(),
        sequence,
        map,
    }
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
            flank_deletion: None,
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

    fn sl<'a>(flank5: &'a [u8], body: &'a [u8], flank3: &'a [u8]) -> RefSlices<'a> {
        RefSlices {
            flank5,
            body,
            flank3,
        }
    }

    #[test]
    fn plus_strand_with_flanks() {
        let a = assemble(
            &pack("+", "reference"),
            &hap(),
            "b",
            &sl(b"GGGG", b"", b"CC"),
        )
        .expect("asm");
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
        let none = RefSlices::default();
        let a = assemble(&pack("-", "gene"), &hap(), "b", &none).expect("asm");
        check_map(&a);
        // Reverse-complement back to gene orientation gives the plain concatenation.
        assert_eq!(revcomp(&a.sequence).expect("rc"), b"AACGGTTT");
        assert!(matches!(&a.map[0].kind, MapKind::Unit { segment, .. } if segment == "f"));
        assert!(matches!(&a.map[2].kind, MapKind::Unit { index: 1, symbol, .. } if symbol == "A"));
        assert_eq!(&a.sequence[5..8], b"GTT");
        // Gene orientation on a plus strand is not flipped.
        let p = assemble(&pack("+", "gene"), &hap(), "b", &none).expect("asm");
        assert_eq!(p.sequence, b"AACGGTTT");
    }

    #[test]
    fn reversed_build() {
        let mut p = pack("+", "reference");
        p.builds.get_mut("b").expect("build").reverse = true;
        let a = assemble(&p, &hap(), "b", &sl(b"GGGG", b"", b"CC")).expect("asm");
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
        let a = assemble(&g, &hap(), "b", &RefSlices::default()).expect("asm");
        assert_eq!(a.sequence, b"AACGGTTT");
    }

    #[test]
    fn build_must_exist_and_fit_flank5() {
        let p = pack("+", "reference");
        assert!(assemble(&p, &hap(), "nope", &sl(b"G", b"", b"C")).is_err());
        assert!(assemble(&p, &hap(), "b", &sl(&[b'G'; 101], b"", b"C")).is_err());
    }

    /// `hap()` with a `reference` segment `g` over `[102, 105)` between the repeat and `f`.
    fn with_reference(strand: &str, orientation: &str) -> (Pack, Haplotype) {
        let mut p = pack(strand, orientation);
        p.segments.push(Segment::Reference {
            id: "g".into(),
            builds: BTreeMap::from([(
                "b".into(),
                Span {
                    start0: 102,
                    end: 105,
                },
            )]),
        });
        let mut h = hap();
        h.segments.insert(
            1,
            SegmentInstance {
                id: "g".into(),
                repeat: false,
                units: Vec::new(),
            },
        );
        (p, h)
    }

    // The pack interval [100, 108) of the reference; `g` is its bases 2..5, "GTA".
    const BODY: &[u8] = b"ACGTACGT";

    #[test]
    fn reference_segment_is_copied_from_the_body() {
        let (p, h) = with_reference("+", "reference");
        let a = assemble(&p, &h, "b", &sl(b"GG", BODY, b"CC")).expect("asm");
        check_map(&a);
        assert_eq!(a.sequence, b"GGAACGGTGTATTCC");
        assert_eq!(a.map[3].kind, MapKind::Flank { ref_start0: 102 });
        assert_eq!(&a.sequence[8..11], b"GTA");
    }

    #[test]
    fn reference_segment_keeps_reference_orientation_when_flipped() {
        let (g, h) = with_reference("-", "gene");
        let mut r = with_reference("+", "reference").0;
        r.builds.get_mut("b").expect("build").reverse = true;
        for p in [g, r] {
            let a = assemble(&p, &h, "b", &sl(b"", BODY, b"")).expect("asm");
            check_map(&a);
            // revcomp(TT) GTA revcomp(GGT) revcomp(AAC): the units flip, the genome does not.
            assert_eq!(a.sequence, b"AAGTAACCGTT");
            assert_eq!(a.map[1].kind, MapKind::Flank { ref_start0: 102 });
            assert_eq!(&a.sequence[2..5], &BODY[2..5]);
        }
    }

    #[test]
    fn reference_segment_needs_its_bases() {
        let (p, h) = with_reference("+", "reference");
        assert!(assemble(&p, &h, "b", &sl(b"", b"ACGT", b"")).is_err());
        let mut q = p.clone();
        q.builds.insert("c".into(), q.builds["b"].clone());
        assert!(assemble(&q, &h, "c", &sl(b"", BODY, b"")).is_err());
    }
}
