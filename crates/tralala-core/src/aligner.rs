//! Aligner command templates (`adapters/aligners/<id>.toml`): data only, validated here.
//!
//! An aligner turns one (library, adapter) FASTQ set into a coordinate-sorted, indexed BAM. The
//! process runner lives in the binary crate (`align.rs`), shared with the command adapters.

use serde::{Deserialize, Serialize};

use crate::adapter::{Determinism, placeholders};

/// Which prebuilt whole-genome index `reference = "genome"` needs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IndexFormat {
    /// `<fasta>.{amb,ann,bwt,pac,sa}`.
    Bwa,
    /// A `.mmi` built with the aligner's `preset`.
    Minimap2,
}

/// One version probe: `cmd` (argv, `cmd[0]` resolves like `executable`) and its recorded line.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VersionProbe {
    pub cmd: Vec<String>,
    /// Record the first output line containing this text, whatever the exit status (bwa has no
    /// version flag and exits 1 on its usage). Unset: the first line, and the probe must exit 0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub line: Option<String>,
}

/// `adapters/aligners/<id>.toml`, specified in `.planning/design/config-schema.md` §3a.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlignerDef {
    pub id: String,
    pub executable: String,
    pub index_format: IndexFormat,
    /// minimap2 `-x` preset, rendered as `{preset}` and checked against a `.mmi` header.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preset: Option<String>,
    pub determinism: Determinism,
    #[serde(default)]
    pub versions: Vec<VersionProbe>,
    /// Commands that index the small region FASTA (`reference = "region"` only), e.g. `bwa index`.
    #[serde(default)]
    pub index: Vec<Vec<String>>,
    /// The aligner's argv after `executable`; must write SAM to `{sam}`.
    pub args: Vec<String>,
    /// Commands run after tralala rewrote `{sam}`; must write `{output}` (sorted BAM) and its `.bai`.
    pub post: Vec<Vec<String>>,
    #[serde(default)]
    pub timeout_s: u64,
}

/// Placeholders an aligner template may use.
pub const ALIGNER_PLACEHOLDERS: [&str; 9] = [
    "reference",
    "r1",
    "r2",
    "threads",
    "read_group",
    "sam",
    "output",
    "out_dir",
    "preset",
];

/// Placeholders an `index` step may use (the reads do not exist for it).
const INDEX_PLACEHOLDERS: [&str; 4] = ["reference", "out_dir", "threads", "preset"];

/// `(k, w, homopolymer-compressed)` of a minimap2 2.30 preset's index (checked against `.mmi`
/// headers built with `minimap2 -x <preset> -d`). `None` for presets tralala does not know.
#[must_use]
pub fn minimap2_preset(name: &str) -> Option<(u32, u32, bool)> {
    match name {
        "sr" => Some((21, 11, false)),
        "map-ont" => Some((15, 10, false)),
        "map-hifi" => Some((19, 19, false)),
        "map-pb" => Some((19, 10, true)),
        _ => None,
    }
}

impl AlignerDef {
    /// Parse and validate an aligner TOML.
    pub fn from_toml(text: &str) -> crate::Result<Self> {
        let def: Self = toml::from_str(text)?;
        let problems = def.problems();
        if problems.is_empty() {
            Ok(def)
        } else {
            Err(crate::Error::InvalidAdapter {
                id: def.id,
                problems,
            })
        }
    }

    fn problems(&self) -> Vec<String> {
        let mut p = Vec::new();
        if self.executable.is_empty() {
            p.push("aligner needs executable".into());
        }
        match (self.index_format, self.preset.as_deref()) {
            (IndexFormat::Minimap2, None) => p.push("minimap2 aligner needs preset".into()),
            (IndexFormat::Minimap2, Some(x)) if minimap2_preset(x).is_none() => p.push(format!(
                "unknown minimap2 preset {x:?} (sr, map-ont, map-hifi, map-pb)"
            )),
            (IndexFormat::Bwa, Some(_)) => p.push("bwa aligner must not set preset".into()),
            _ => {}
        }
        let cmds = || {
            self.index
                .iter()
                .chain(&self.post)
                .chain(self.versions.iter().map(|v| &v.cmd))
        };
        if cmds().any(Vec::is_empty) {
            p.push("index, post and version commands must not be empty".into());
        }
        let uses = |tokens: &[String], name: &str| {
            tokens
                .iter()
                .any(|t| placeholders(t).is_ok_and(|n| n.contains(&name)))
        };
        for (what, name) in [("r1", "r1"), ("reference", "reference"), ("sam", "sam")] {
            if !uses(&self.args, name) {
                p.push(format!("args must use {{{what}}}"));
            }
        }
        if !self.post.iter().any(|c| uses(c, "output")) {
            p.push("no post command writes {output}".into());
        }
        for t in self.args.iter().chain(self.post.iter().flatten()) {
            if t != "{r2}" && placeholders(t).is_ok_and(|n| n.contains(&"r2")) {
                p.push(format!(
                    "{{r2}} must be a whole token (dropped for single-end), not {t:?}"
                ));
            }
        }
        self.placeholder_problems(&mut p);
        p
    }

    fn placeholder_problems(&self, p: &mut Vec<String>) {
        let steps = self
            .index
            .iter()
            .flatten()
            .map(|t| (t, &INDEX_PLACEHOLDERS[..]))
            .chain(
                self.args
                    .iter()
                    .chain(self.post.iter().flatten())
                    .map(|t| (t, &ALIGNER_PLACEHOLDERS[..])),
            );
        for (token, allowed) in steps {
            match placeholders(token) {
                Err(e) => p.push(e),
                Ok(names) => {
                    for n in names {
                        if !allowed.contains(&n) {
                            p.push(format!("unknown placeholder {{{n}}} in {token:?}"));
                        } else if n == "preset" && self.preset.is_none() {
                            p.push("{preset} used but no preset set".into());
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests;
