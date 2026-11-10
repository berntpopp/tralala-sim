//! Genotype resolution: config + pack → concrete haplotype structures.
//!
//! Copy number comes from `pack.chrom_class` and `sample.sex` (autosome 2; X = count of `X`;
//! Y = count of `Y`; MT = 1). Unspecified fields are sampled with streams
//! `hap/{copy}/{component}/class|len/{seg}|chain/{seg}|var/{name}`.

use crate::config::{HaplotypeSpec, Sample};
use crate::pack::Pack;

/// One unit of a sampled repeat segment (or the single "unit" of a fixed/choice segment).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnitInstance {
    /// Unit symbol; for fixed/choice segments the segment id.
    pub symbol: String,
    /// Sequence in pack `unit_orientation`, after variant edits.
    pub sequence: String,
    /// Variant name if this unit was edited.
    pub variant: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SegmentInstance {
    pub id: String,
    /// `true` for repeat segments (units are counted).
    pub repeat: bool,
    pub units: Vec<UnitInstance>,
}

/// One haplotype component, ready for assembly.
#[derive(Debug, Clone, PartialEq)]
pub struct Haplotype {
    /// Stable name `{pack id}.c{copy}.{component}` (component 1-based).
    pub name: String,
    pub copy: u32,
    pub fraction: f64,
    /// Allele class id, `default` for base segments.
    pub class: String,
    /// Segments in pack (unit) orientation.
    pub segments: Vec<SegmentInstance>,
}

/// Number of copies of this locus in the sample.
pub fn copy_number(pack: &Pack, sample: &Sample) -> crate::Result<u32> {
    let _ = (pack, sample);
    todo!("agent core-engine")
}

/// Resolve every haplotype component of one locus. Validates the specs against the pack
/// (copies, fractions per copy sum to 1 ± 1e-9, lengths feasible, variants placeable and strict).
pub fn resolve(
    pack: &Pack,
    sample: &Sample,
    specs: &[HaplotypeSpec],
    master_seed: u64,
) -> crate::Result<Vec<Haplotype>> {
    let _ = (pack, sample, specs, master_seed);
    todo!("agent core-engine")
}

/// Same haplotypes with every variant removed (the "wildtype twin").
#[must_use]
pub fn wildtype_twin(pack: &Pack, haplotypes: &[Haplotype]) -> Vec<Haplotype> {
    let _ = (pack, haplotypes);
    todo!("agent core-engine")
}
