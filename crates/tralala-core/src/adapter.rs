//! The read-simulator interface, the command-template model (data only) and the native simulator.
//!
//! A simulator turns ONE haploid sequence into reads. Ploidy, coverage split, seeds, renaming and
//! truth stay in tralala. Process execution lives in the binary crate (`external.rs`).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// How much to simulate for one haplotype.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Quantity {
    Coverage(f64),
    Reads(u64),
}

/// Declared reproducibility class of a simulator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Determinism {
    /// No reproducibility (e.g. NanoSim reseeds from the OS).
    None,
    /// Identical after sorting reads by name.
    SortedExact,
    /// Byte-identical for the same seed.
    Exact,
}

/// One haploid simulation job.
#[derive(Debug, Clone)]
pub struct HaploidJob<'a> {
    /// FASTA record name (the haplotype name).
    pub record: &'a str,
    /// Haplotype sequence, reference orientation, uppercase ACGT.
    pub sequence: &'a [u8],
    pub quantity: Quantity,
    pub seed: u64,
    pub threads: u32,
}

/// A FASTQ record as produced, before tralala renames it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastqRecord {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Simulator output for one haplotype. `origins[i]` belongs to `r1[i]` (and `r2[i]`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimReads {
    pub r1: Vec<FastqRecord>,
    pub r2: Option<Vec<FastqRecord>>,
    /// `(hap_start, hap_end, strand)` of the template, or `None` when unknown.
    pub origins: Vec<Option<(u64, u64, char)>>,
    pub determinism: Determinism,
    pub tool_version: String,
    pub argv: Vec<String>,
}

/// Anything that turns one haploid sequence into reads.
pub trait ReadSimulator {
    fn id(&self) -> &str;
    fn simulate(&self, job: &HaploidJob<'_>) -> crate::Result<SimReads>;
}

/// `adapters/<id>.toml`, specified in `.planning/design/config-schema.md` §3.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdapterDef {
    pub id: String,
    pub platform: String,
    pub kind: AdapterKind,
    #[serde(default)]
    pub executable: Option<String>,
    #[serde(default)]
    pub version_cmd: Vec<String>,
    #[serde(default)]
    pub args: Vec<String>,
    /// `[flag, placeholder]` pairs dropped together when the placeholder is unset.
    #[serde(default)]
    pub optional_pairs: Vec<[String; 2]>,
    #[serde(default)]
    pub quantity: Vec<String>,
    #[serde(default)]
    pub params: BTreeMap<String, String>,
    #[serde(default)]
    pub timeout_s: u64,
    #[serde(default)]
    pub seed: Option<SeedSpec>,
    #[serde(default)]
    pub outputs: Option<OutputSpec>,
    #[serde(default)]
    pub origin: Option<OriginSpec>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdapterKind {
    Command,
    Native,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SeedSpec {
    pub mode: String,
    pub min: u64,
    pub max: u64,
    pub determinism: Determinism,
    #[serde(default)]
    pub thread_sensitive: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OutputSpec {
    pub reads: Vec<String>,
    pub format: String,
    #[serde(default)]
    pub interleaved: bool,
    #[serde(default)]
    pub truth: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OriginSpec {
    pub kind: String,
    #[serde(default)]
    pub regex: Option<String>,
    #[serde(default)]
    pub coord_base: u8,
}

impl AdapterDef {
    /// Parse and validate an adapter TOML (placeholders known, seed range sane, outputs present
    /// for `command`, executable absent for `native`).
    pub fn from_toml(text: &str) -> crate::Result<Self> {
        let _ = text;
        todo!("agent bin-adapters")
    }

    /// Map a derived u64 seed into this adapter's `[min, max]` range.
    #[must_use]
    pub fn map_seed(&self, seed: u64) -> u64 {
        let _ = seed;
        todo!("agent bin-adapters")
    }
}

/// Native simulator: uniform fragments, paired or single-end reads, substitution errors at
/// `error_rate`, constant quality. Exact origins, `Determinism::Exact`. No external tool.
#[derive(Debug, Clone, PartialEq)]
pub struct NativeBasic {
    pub id: String,
    pub read_len: u32,
    /// `None` = single-end.
    pub fragment_mean: Option<u32>,
    pub fragment_sd: u32,
    pub error_rate: f64,
    pub qual: u8,
}

impl NativeBasic {
    /// Build from a `kind = "native"` adapter's params (`read_len`, `fragment_mean`, ...).
    pub fn from_def(def: &AdapterDef) -> crate::Result<Self> {
        let _ = def;
        todo!("agent bin-adapters")
    }
}

impl ReadSimulator for NativeBasic {
    fn id(&self) -> &str {
        &self.id
    }

    fn simulate(&self, job: &HaploidJob<'_>) -> crate::Result<SimReads> {
        let _ = job;
        todo!("agent bin-adapters")
    }
}
