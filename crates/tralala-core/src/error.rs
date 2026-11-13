//! One error type for the core. Every failure is explicit: no sentinel strings, no silent fallback.

/// Core result alias.
pub type Result<T, E = Error> = std::result::Result<T, E>;

/// Every way the core can refuse to produce output.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A locus pack failed schema or semantic validation.
    #[error("invalid pack {id}: {}", .problems.join("; "))]
    InvalidPack { id: String, problems: Vec<String> },
    /// The run configuration failed validation.
    #[error("invalid config: {}", .0.join("; "))]
    InvalidConfig(Vec<String>),
    /// An adapter definition failed validation.
    #[error("invalid adapter {id}: {}", .problems.join("; "))]
    InvalidAdapter { id: String, problems: Vec<String> },
    /// No unit chain of the requested length can end in an end state.
    #[error("segment {segment}: no chain of length {length} reaches an end state")]
    NoChainOfLength { segment: String, length: u32 },
    /// A variant cannot be placed or applied.
    #[error("variant {variant}: {reason}")]
    Variant { variant: String, reason: String },
    /// An amplicon assay cannot be applied to a haplotype.
    #[error("amplicon {assay}: {reason}")]
    Amplicon { assay: String, reason: String },
    /// A Cas9 guide cannot be applied to a haplotype.
    #[error("cas9 guide {guide}: {reason}")]
    Cas9 { guide: String, reason: String },
    /// A read simulator failed or produced untraceable output.
    #[error("simulator {id}: {reason}")]
    Simulator { id: String, reason: String },
    /// Chains cannot be fitted (bad symbol, untileable sequence, empty input, bad pseudocount).
    #[error("fit-transitions: {0}")]
    Fit(String),
    /// Malformed JSON input.
    #[error("json: {0}")]
    Json(#[from] serde_json::Error),
    /// Malformed TOML input.
    #[error("toml: {0}")]
    Toml(#[from] toml::de::Error),
}
