//! Assay modules (`pack.modules`), run on assembled haplotypes by `tralala assay`.
//!
//! Each module reads the haplotype in gene orientation (reverse-complemented when the gene is on
//! the minus strand of the build) and reports coordinates on the haplotype as written to
//! `haplotypes.fa`. Ports of MucOneUp's toxic-protein detector and `SNaPshot` validator; the
//! differences are listed in `docs/assays.md`.

use std::collections::BTreeMap;

use serde::Serialize;

use crate::pack::{Module, Pack, Strand};

pub mod orf;
pub mod snapshot;

/// A parsed, validated module.
#[derive(Debug, Clone, PartialEq)]
pub enum Assay {
    /// `orf-motif-score/0`
    OrfMotifScore(orf::Params),
    /// `pcr-digest-snapshot/0`: one assay per name (e.g. per variant it detects).
    PcrDigestSnapshot(BTreeMap<String, snapshot::Params>),
}

/// The known module ids.
pub const MODULES: [&str; 2] = ["orf-motif-score/0", "pcr-digest-snapshot/0"];

impl Assay {
    /// Parse and validate a pack module; unknown ids and bad params are errors.
    pub fn parse(m: &Module) -> Result<Self, String> {
        let p = m.params.clone();
        match m.module.as_str() {
            "orf-motif-score/0" => {
                let p: orf::Params = serde_json::from_value(p).map_err(|e| e.to_string())?;
                p.check()?;
                Ok(Self::OrfMotifScore(p))
            }
            "pcr-digest-snapshot/0" => {
                let p: BTreeMap<String, snapshot::Params> =
                    serde_json::from_value(p).map_err(|e| e.to_string())?;
                if p.is_empty() {
                    return Err("no assays".into());
                }
                for (k, a) in &p {
                    a.check().map_err(|e| format!("{k}: {e}"))?;
                }
                Ok(Self::PcrDigestSnapshot(p))
            }
            other => Err(format!(
                "unknown module {other:?} (known: {})",
                MODULES.join(", ")
            )),
        }
    }

    /// Run on one haplotype.
    #[must_use]
    pub fn run(&self, t: &Target) -> Output {
        match self {
            Self::OrfMotifScore(p) => Output::Orf(orf::run(p, t)),
            Self::PcrDigestSnapshot(p) => Output::Snapshot(
                p.iter()
                    .map(|(k, a)| (k.clone(), snapshot::run(a, t)))
                    .collect(),
            ),
        }
    }
}

/// One module's result for one haplotype.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(untagged)]
pub enum Output {
    Orf(orf::HapResult),
    Snapshot(BTreeMap<String, snapshot::HapResult>),
}

/// A haplotype in gene orientation, upper case, non-ACGT bases as `N`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Target {
    pub seq: Vec<u8>,
    /// The repeat (first unit start to last unit end), gene-orientation coordinates.
    pub repeat: (usize, usize),
    /// `seq` is the reverse complement of the haplotype as written.
    pub flipped: bool,
}

impl Target {
    /// Orient a haplotype (as written, reference orientation of `build`) and its repeat span.
    pub fn new(
        pack: &Pack,
        build: &str,
        hap: &[u8],
        repeat: (usize, usize),
    ) -> Result<Self, String> {
        let b = pack
            .builds
            .get(build)
            .ok_or_else(|| format!("pack {} has no build {build:?}", pack.id))?;
        if repeat.0 >= repeat.1 || repeat.1 > hap.len() {
            return Err(format!("repeat span {repeat:?} outside the haplotype"));
        }
        let flipped = (pack.identity.strand == Strand::Minus) != b.reverse;
        let up = |c: u8| match c.to_ascii_uppercase() {
            c @ (b'A' | b'C' | b'G' | b'T') => c,
            _ => b'N',
        };
        let seq: Vec<u8> = hap.iter().map(|&c| up(c)).collect();
        Ok(if flipped {
            Self {
                seq: revcomp(&seq),
                repeat: (hap.len() - repeat.1, hap.len() - repeat.0),
                flipped,
            }
        } else {
            Self {
                seq,
                repeat,
                flipped,
            }
        })
    }

    /// `[start, end)` on `seq` back to the haplotype as written.
    #[must_use]
    pub fn hap_span(&self, start: usize, end: usize) -> (usize, usize) {
        if self.flipped {
            (self.seq.len() - end, self.seq.len() - start)
        } else {
            (start, end)
        }
    }
}

/// Reverse complement of upper-case IUPAC DNA (other bytes become `N`).
pub(crate) fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'R' => b'Y',
            b'Y' => b'R',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            b'S' => b'S',
            b'W' => b'W',
            _ => b'N',
        })
        .collect()
}
