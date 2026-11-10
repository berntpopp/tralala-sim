//! Truth outputs: per-haplotype structure and per-read manifest rows.

use serde::Serialize;

use crate::allele::Assembled;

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
    /// The read covers every repeat unit of every repeat segment plus one flank base each side.
    pub spans_repeat: bool,
}

/// Annotate one read interval against a haplotype's coordinate map.
#[must_use]
pub fn annotate(
    hap: &Assembled,
    read_id: &str,
    orig_name: &str,
    span: Option<(u64, u64, char)>,
) -> ManifestRow {
    let _ = (hap, read_id, orig_name, span);
    todo!("agent bin-adapters")
}

/// TSV header and rows (tab-separated, `.` for missing values).
#[must_use]
pub fn manifest_tsv(rows: &[ManifestRow]) -> String {
    let _ = rows;
    todo!("agent bin-adapters")
}
