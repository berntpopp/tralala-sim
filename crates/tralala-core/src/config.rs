//! Run configuration (`run.toml`), specified in `.planning/design/config-schema.md`.
//!
//! Unknown keys are errors. There is exactly one seed; every stream derives from it.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::pack::PcrParams;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RunConfig {
    pub run: Run,
    pub reference: BTreeMap<String, Reference>,
    pub sample: Sample,
    pub locus: Vec<LocusSpec>,
    #[serde(default)]
    pub library: Vec<Library>,
    #[serde(default)]
    pub emit: Emit,
    /// Dotted config path → values; expanded as a Cartesian product of child runs.
    #[serde(default)]
    pub sweep: BTreeMap<String, Vec<serde_json::Value>>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Run {
    pub seed: u64,
    pub out_dir: String,
    /// Parallelism only; never changes output bytes.
    #[serde(default = "one")]
    pub threads: u32,
    /// Write `reads/*.fastq.gz` instead of plain `.fastq`; decoded bytes are identical.
    #[serde(default)]
    pub gzip: bool,
}

const fn one() -> u32 {
    1
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reference {
    /// FASTA path; a `.fai` index next to it is required.
    pub fasta: String,
    #[serde(default)]
    pub chrom_alias: BTreeMap<String, String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sample {
    pub build: String,
    /// Sex-chromosome complement, e.g. `XX`, `XY`, `X0`, `XXY`.
    pub sex: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LocusSpec {
    pub pack: String,
    #[serde(default)]
    pub flank_bp: Option<u64>,
    #[serde(default)]
    pub haplotype: Vec<HaplotypeSpec>,
}

/// One haplotype component. Fields left out are sampled from the pack.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HaplotypeSpec {
    /// 1-based copy number index (1 or 2 for autosomes).
    pub copy: u32,
    #[serde(default)]
    pub class: Option<String>,
    /// Repeat segment id → unit count.
    #[serde(default)]
    pub lengths: BTreeMap<String, u32>,
    /// Repeat segment id → explicit unit chain (overrides `lengths`).
    #[serde(default)]
    pub chain: BTreeMap<String, Vec<String>>,
    #[serde(default)]
    pub variants: Vec<VariantPlacement>,
    /// Mosaic fraction of this component within its copy; components of a copy sum to 1.
    #[serde(default = "full")]
    pub fraction: f64,
}

const fn full() -> f64 {
    1.0
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VariantPlacement {
    pub name: String,
    /// 1-based unit index within the variant's segment; `None` = sample an allowed position.
    #[serde(default)]
    pub unit: Option<u32>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Library {
    Wgs {
        coverage: f64,
        adapters: Vec<String>,
    },
    Amplicon {
        assay: String,
        reads: u64,
        #[serde(default)]
        pcr: Option<PcrParams>,
        adapters: Vec<String>,
    },
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Emit {
    /// Also emit the same run without variants (paired negative control).
    #[serde(default)]
    pub wildtype_twin: bool,
}

impl RunConfig {
    /// Parse TOML; structural errors only. Cross-checks against packs live in [`crate::sample`].
    pub fn from_toml(text: &str) -> crate::Result<Self> {
        Ok(toml::from_str(text)?)
    }
}
