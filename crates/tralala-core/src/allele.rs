//! Variant edits and haplotype assembly with an exact coordinate map.

use crate::pack::{Edit, Pack};
use crate::sample::Haplotype;

/// Apply edits in order to one unit (positions refer to the current, already-edited unit).
pub fn apply_edits(unit: &str, edits: &[Edit]) -> crate::Result<String> {
    let _ = (unit, edits);
    todo!("agent core-engine")
}

/// What a stretch of the assembled haplotype is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MapKind {
    /// Reference flank; `ref_start0` is its reference coordinate.
    Flank { ref_start0: u64 },
    /// A unit of a segment (1-based `index` within the segment).
    Unit { segment: String, index: u32, symbol: String, variant: Option<String> },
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

/// Assemble flank5 + segments + flank3 in reference orientation. With
/// `unit_orientation = gene` on a minus-strand pack, the unit chain is reversed and each unit
/// reverse-complemented. `flank5_start0` is the reference coordinate of `flank5[0]`.
pub fn assemble(
    pack: &Pack,
    haplotype: &Haplotype,
    flank5: &[u8],
    flank5_start0: u64,
    flank3: &[u8],
) -> crate::Result<Assembled> {
    let _ = (pack, haplotype, flank5, flank5_start0, flank3);
    todo!("agent core-engine")
}
