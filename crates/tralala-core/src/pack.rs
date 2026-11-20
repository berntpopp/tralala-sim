//! Locus pack types (`tralala-locus-pack/1`), mirroring `schemas/locus-pack.schema.json`.
//!
//! Coordinates are 0-based half-open. Semantic validation lives in [`Pack::validate`]; its
//! executable specification is `.planning/research/tools/validate_pack.py`.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// Weights by symbol; normalised by the sampler, so they need not sum to 1.
pub type Weights = BTreeMap<String, f64>;

/// A complete locus pack.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pack {
    pub schema: String,
    pub id: String,
    pub version: String,
    pub licence: String,
    pub attribution: Vec<String>,
    #[serde(default)]
    pub repeat_class: Option<RepeatClass>,
    pub identity: Identity,
    #[serde(default)]
    pub diseases: Vec<Disease>,
    /// Real `ClinVar` pathogenic / likely pathogenic records: metadata, never read by the engine.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub clinvar: Vec<ClinvarRecord>,
    pub chrom_class: ChromClass,
    pub count_convention: String,
    pub unit_orientation: Orientation,
    pub builds: BTreeMap<String, Build>,
    #[serde(default)]
    pub flank_bp: Option<u64>,
    pub units: BTreeMap<String, String>,
    pub segments: Vec<Segment>,
    #[serde(default)]
    pub allele_classes: Vec<AlleleClass>,
    #[serde(default)]
    pub ranges: Option<Ranges>,
    #[serde(default)]
    pub variants: BTreeMap<String, Variant>,
    #[serde(default)]
    pub variant_rules: Vec<VariantRule>,
    #[serde(default)]
    pub paralogs: Vec<Paralog>,
    /// Paralog or pseudogene sequences a caller masks (`k`-mers); data only, never read by the simulator.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub decoy_sequences: Vec<String>,
    #[serde(default)]
    pub assays: Assays,
    #[serde(default)]
    pub modules: BTreeMap<String, Module>,
    pub provenance: BTreeMap<String, Vec<Provenance>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RepeatClass {
    PureStr,
    InterruptedStr,
    MotifReplacement,
    Vntr,
    Complex,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Identity {
    pub gene: String,
    #[serde(default)]
    pub hgnc_id: Option<String>,
    #[serde(default)]
    pub mane_select: Option<String>,
    #[serde(default)]
    pub refseq_select: Option<String>,
    pub strand: Strand,
    #[serde(default)]
    pub region_type: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Strand {
    #[serde(rename = "+")]
    Plus,
    #[serde(rename = "-")]
    Minus,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Disease {
    pub name: String,
    #[serde(default)]
    pub mondo: Option<String>,
    #[serde(default)]
    pub omim: Option<String>,
    pub inheritance: String,
    pub association: String,
}

/// One `ClinVar` record (pathogenic or likely pathogenic only; see [`CLINVAR_CLASSIFICATIONS`]).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClinvarRecord {
    pub variation_id: u64,
    pub classification: String,
    pub review_status: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
}

/// The `ClinVar` classifications a pack may carry (the schema's enum).
pub const CLINVAR_CLASSIFICATIONS: [&str; 5] = [
    "Pathogenic",
    "Likely pathogenic",
    "Pathogenic/Likely pathogenic",
    "Pathogenic; risk factor",
    "Likely pathogenic; risk factor",
];

/// Chromosome class; with the sample's sex chromosomes it sets the copy number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChromClass {
    #[serde(rename = "autosome")]
    Autosome,
    X,
    Y,
    #[serde(rename = "MT")]
    Mt,
}

/// Orientation of `units` sequences. `Gene` on a minus-strand locus is reverse-complemented
/// (and the chain reversed) when assembling in reference orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Orientation {
    Reference,
    Gene,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Build {
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    pub reference_allele: ReferenceAllele,
    #[serde(default)]
    pub patches: Vec<Patch>,
    /// This build's reference is the reverse complement of the orientation the units are written
    /// in (e.g. a locus on an assembly segment inverted between builds): the body is inserted
    /// reverse-complemented with its unit order reversed.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub reverse: bool,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceAllele {
    #[serde(default)]
    pub copies: Option<f64>,
    #[serde(default)]
    pub tiles_cleanly: Option<bool>,
    #[serde(default)]
    pub normal: Option<bool>,
    #[serde(default)]
    pub structure: Option<String>,
    #[serde(default)]
    pub note: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Patch {
    pub start0: u64,
    pub end: u64,
    pub sequence: String,
    pub reason: String,
}

/// One ordered piece of the locus region.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Segment {
    Fixed {
        id: String,
        sequence: String,
        /// Split `sequence` into units of this many bp (counted, one map entry each, symbol = the
        /// unit sequence); absent = the whole sequence is one unit.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        unit_bp: Option<u32>,
    },
    Choice {
        id: String,
        options: Vec<ChoiceOption>,
    },
    Repeat {
        id: String,
        chain: Chain,
        length: LengthModel,
    },
    /// A fixed array of (mostly distinct) unit symbols, e.g. a VNTR whose reference units differ:
    /// a counted repeat segment that is never sampled. An allele class `duplicate` can repeat a
    /// block of it.
    Array { id: String, units: Vec<String> },
    /// A reference-genome interval, copied verbatim from the reference at run time (per build,
    /// inside that build's `[start0, end)`). Never counted and never a unit: in the coordinate map
    /// it is a [`crate::allele::MapKind::Flank`] record, always in reference orientation.
    Reference {
        id: String,
        builds: BTreeMap<String, Span>,
    },
}

/// A 0-based half-open reference interval of one build.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Span {
    pub start0: u64,
    pub end: u64,
}

impl Segment {
    /// The segment id, whatever its kind.
    #[must_use]
    pub fn id(&self) -> &str {
        match self {
            Self::Fixed { id, .. }
            | Self::Choice { id, .. }
            | Self::Repeat { id, .. }
            | Self::Array { id, .. }
            | Self::Reference { id, .. } => id,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ChoiceOption {
    pub sequence: String,
    pub weight: f64,
}

/// First-order Markov chain over unit symbols.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chain {
    pub start: Weights,
    pub transitions: BTreeMap<String, Weights>,
    /// Empty means any state may end the chain.
    #[serde(default)]
    pub end_states: Vec<String>,
}

/// Length of a repeat segment, in units of that segment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum LengthModel {
    Fixed {
        value: u32,
    },
    Uniform {
        min: u32,
        max: u32,
    },
    TruncatedNormal {
        mean: f64,
        sd: f64,
        min: u32,
        max: u32,
    },
    /// Keys are unit counts as decimal strings (JSON object keys).
    Empirical {
        pmf: BTreeMap<String, f64>,
        /// Fraction of all source alleles below the normal band's min, cut from `pmf`, in [0, 1].
        /// Metadata only, like the two below.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        below_band_mass: Option<f64>,
        /// Fraction of all source alleles above the normal band's max, cut from `pmf`, in [0, 1].
        /// Metadata only: never sampled (the pmf is also the genotyping prior).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        above_band_mass: Option<f64>,
        /// Fraction of all source alleles inside the band dropped with bins under 5 alleles, in [0, 1].
        #[serde(default, skip_serializing_if = "Option::is_none")]
        dropped_mass: Option<f64>,
        /// `true` when curation judged most of `above_band_mass` a source genotyping artefact (not
        /// real long alleles): consumers should not read it as a population tail. Needs `above_band_mass`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        above_band_artefact: Option<bool>,
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlleleClass {
    pub id: String,
    /// 0 means "only when requested explicitly".
    pub weight: f64,
    #[serde(default)]
    pub label: Option<String>,
    /// Default fraction of `CpG` sites methylated for haplotypes of this class, in [0, 1].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub methylation: Option<f64>,
    /// Segments that replace the base segment with the same id.
    pub segments: Vec<Segment>,
    /// A block duplication applied when the structure is resolved (before variants and SNPs).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub duplicate: Option<Duplicate>,
    /// Classification bands for alleles of this class; they replace `ranges.bands` (precedence:
    /// `docs/locus-pack.md`). Truth labels only, never sampling.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bands: Vec<Band>,
}

/// `copies` extra copies of units `start..=end` (1-based, of the source array) of the `array`
/// segment `segment`, inserted right after unit `end`.
///
/// ponytail: one block per class, `array` segments only; upgrade: a list of blocks, and sampled
/// repeats with a run-time bounds check, when a locus needs them.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Duplicate {
    pub segment: String,
    pub start: u32,
    pub end: u32,
    pub copies: u32,
}

/// How many alleles in a band make the genotype affected (`ranges.zygosity_rule`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Zygosity {
    Monoallelic,
    Biallelic,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Ranges {
    #[serde(default)]
    pub note: Option<String>,
    #[serde(default)]
    pub counted_segments: Vec<String>,
    #[serde(default)]
    pub zygosity_rule: Option<Zygosity>,
    /// Zygosity for `risk` and `reduced_penetrance` bands (e.g. a dominant risk on an AR locus);
    /// absent means `zygosity_rule`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub risk_zygosity_rule: Option<Zygosity>,
    #[serde(default)]
    pub bands: Vec<Band>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Band {
    pub label: String,
    pub min: u32,
    pub max: Option<u32>,
    #[serde(default)]
    pub phenotype: Option<String>,
}

/// A catalogued variant: ordered edits applied to one unit.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Variant {
    pub segment: String,
    pub allowed_units: Vec<String>,
    /// 1-based unit indices where placement is allowed; empty = anywhere.
    #[serde(default)]
    pub allowed_indices: Vec<u32>,
    pub edits: Vec<Edit>,
    #[serde(default)]
    pub net_len: Option<i64>,
    pub kind: String,
    #[serde(default)]
    pub class: Option<String>,
    #[serde(default)]
    pub citation: Option<String>,
    pub strict: bool,
}

/// Replace `del_len` bases starting at 1-based `start` of the *current* unit with `ins`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Edit {
    pub start: u32,
    pub del_len: u32,
    pub ins: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VariantRule {
    pub id: String,
    pub segment: String,
    #[serde(default)]
    pub net_len_mod3: Option<u8>,
    #[serde(default)]
    pub allowed_indices: Vec<u32>,
    pub class: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Paralog {
    pub build: String,
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    #[serde(default)]
    pub note: Option<String>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Assays {
    #[serde(default)]
    pub amplicon: Vec<Amplicon>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Amplicon {
    pub name: String,
    pub forward_primer: String,
    pub reverse_primer: String,
    #[serde(default)]
    pub pcr_bias: Option<PcrParams>,
}

/// PCR efficiency `E(L) = e_max * exp(-alpha * L)` over `cycles`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PcrParams {
    pub e_max: f64,
    pub alpha: f64,
    pub cycles: u32,
}

impl PcrParams {
    /// Problems: `e_max` in [0, 1] and `alpha` >= 0, both finite (else `E(L)` is NaN or grows).
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let ok = (0.0..=1.0).contains(&self.e_max) && self.alpha.is_finite() && self.alpha >= 0.0;
        if ok {
            Vec::new()
        } else {
            vec![format!(
                "pcr: need e_max in [0, 1] and finite alpha >= 0, got {self:?}"
            )]
        }
    }
}

/// Optional locus plugin; the core never reads `params`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Module {
    pub module: String,
    pub params: serde_json::Value,
}

/// One provenance source. Only `source` is required; other keys are kept verbatim.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Provenance {
    pub source: String,
    #[serde(flatten)]
    pub detail: BTreeMap<String, serde_json::Value>,
}

/// Validation outcome: errors make a pack unusable, warnings are reported.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Report {
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
}

mod classify;
mod reference;
mod structure;
mod validate;
