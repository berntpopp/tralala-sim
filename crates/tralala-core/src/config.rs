//! Run configuration (`run.toml`), specified in `.planning/design/config-schema.md`.
//!
//! Unknown keys are errors. There is exactly one seed; every stream derives from it.

use std::collections::BTreeMap;

use serde::de::{DeserializeOwned, Deserializer, Error as _};
use serde::{Deserialize, Serialize};

use crate::artefact::{Artefacts, LengthBias, Stutter};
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
    /// What libraries with `align` are aligned against. Left out of the fingerprint when default.
    #[serde(default, skip_serializing_if = "AlignTo::is_region")]
    pub align: AlignTo,
    /// Region mode: bases kept on each side of a locus; default `flank_bp + 10000`, must be
    /// at least the locus `flank_bp`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub align_pad_bp: Option<u64>,
    /// Genome mode, minimap2: a prebuilt `.mmi`; otherwise `<fasta>.<preset>.mmi` or
    /// `<fasta>.mmi` is used when its header matches the preset.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mmi: Option<String>,
}

/// Alignment target.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AlignTo {
    /// The loci ± `align_pad_bp`, extracted and indexed per job; BAM files are lifted to the genome.
    #[default]
    Region,
    /// The whole FASTA through its prebuilt index (bwa files or a matching `.mmi`).
    Genome,
}

impl AlignTo {
    #[must_use]
    #[expect(
        clippy::trivially_copy_pass_by_ref,
        reason = "serde skip_serializing_if passes &T"
    )]
    pub fn is_region(&self) -> bool {
        *self == Self::Region
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sample {
    pub build: String,
    /// Sex-chromosome complement, e.g. `XX`, `XY`, `X0`, `XXY`.
    pub sex: String,
    /// Sample name, the `@RG` `SM` tag; required when a library aligns.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LocusSpec {
    pub pack: String,
    #[serde(default)]
    pub flank_bp: Option<u64>,
    /// Copies of the locus when fewer than the `chrom_class`/sex default (e.g. 1 for a heterozygous
    /// deletion of an autosomal region); each copy still reads at coverage / 2. Not serialised when
    /// unset, so the config fingerprint (read names) of older configs is unchanged.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub copies: Option<u32>,
    /// Copies of the pack's paralog background (`paralogs = true`) when a deletion also spans the
    /// paralog (GOLGA8A-B): 0..=default; the background coverage scales by `paralog_copies / default`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paralog_copies: Option<u32>,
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
    /// Fraction of `CpG` sites methylated, in [0, 1]; default the allele class's `methylation`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub methylation: Option<f64>,
    /// Expand this spec into a somatic length distribution of mosaic components.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub somatic: Option<Somatic>,
    /// Delete `length` reference bases from one flank, `distance` bp from the repeat edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flank_deletion: Option<FlankDeletion>,
}

/// `flank_deletion = { side, distance, length }`: a flank deletion on this haplotype (truth.vcf
/// gets it as its own record, so the repeat record is unchanged).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FlankDeletion {
    pub side: FlankSide,
    /// Bases kept between the repeat edge and the deletion, >= 1.
    pub distance: u64,
    /// Deleted bases, 1..=200.
    pub length: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FlankSide {
    Left,
    Right,
}

impl FlankDeletion {
    /// The deleted `[lo, hi)` within a flank of `flank_len` bases. The left flank keeps one base
    /// before the deletion for the VCF padding base.
    pub fn span(&self, flank_len: usize) -> crate::Result<(usize, usize)> {
        let (d, n) = (
            usize::try_from(self.distance).unwrap_or(usize::MAX),
            usize::try_from(self.length).unwrap_or(usize::MAX),
        );
        let room = match self.side {
            FlankSide::Left => flank_len.saturating_sub(1),
            FlankSide::Right => flank_len,
        };
        if !(1..=200).contains(&n) || d == 0 || d.saturating_add(n) > room {
            return Err(crate::Error::InvalidConfig(vec![format!(
                "flank_deletion {self:?}: need length 1..=200, distance >= 1 and distance + \
                 length within the {flank_len} bp flank (left: {room})"
            )]));
        }
        Ok(match self.side {
            FlankSide::Left => (flank_len - d - n, flank_len - d),
            FlankSide::Right => (d, d + n),
        })
    }
}

/// `somatic = { segment, sd, components, shift }`: `components` equal-fraction components whose
/// `segment` lengths are `max(1, round(normal(lengths[segment] + shift, sd)))`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Somatic {
    pub segment: String,
    pub sd: f64,
    pub components: u32,
    /// Mean expansion bias in units.
    #[serde(default)]
    pub shift: f64,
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
        /// Adapter id → aligner id (`adapters/aligners/<id>.toml`).
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        align: BTreeMap<String, String>,
        /// Relative capture weight per segment id, or `flank` (flanks and `reference` segments);
        /// unlisted parts weigh 1. Reads are thinned by it (`library::Thinning`).
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        capture: BTreeMap<String, f64>,
        /// GC curve `[[gc_fraction, weight], ...]`, piecewise linear, clamped at the ends, or a
        /// preset name (`library::gc_preset`).
        #[serde(
            default,
            skip_serializing_if = "Vec::is_empty",
            deserialize_with = "gc_form"
        )]
        gc: Vec<[f64; 2]>,
        /// Insert-length curve `[[template_length_bp, weight], ...]`, piecewise linear, clamped
        /// at the ends; multiplies the thinning weight (`library::Thinning`).
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        insert: Vec<[f64; 2]>,
        /// Weight per segment id (or `tract`, the locus interval between the flanks) of a
        /// template containing a whole instance of it; multiplies the thinning weight.
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        span_weight: BTreeMap<String, f64>,
        /// Stutter variants of each haplotype (`artefact::Stutter` or a preset name); library
        /// stage only, never in the truth.
        #[serde(
            default,
            skip_serializing_if = "Option::is_none",
            deserialize_with = "stutter_form"
        )]
        stutter: Option<Stutter>,
        /// Per-read multi-unit repeat-length shifts (`artefact::LengthBias`); library stage
        /// only, never in the truth.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length_bias: Option<LengthBias>,
        /// Also simulate background reads from the packs' `paralogs[]` of the sample build.
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        paralogs: bool,
        /// ONT adaptive sampling: off-target reads ejected early (`library::Adaptive`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        adaptive: Option<crate::library::Adaptive>,
        /// Probe-based hybrid capture (`crate::capture::Probes`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        probes: Option<crate::capture::Probes>,
        /// BED of genome background intervals, each simulated as a reference haplotype
        /// `background{k}` at the library coverage (off-target sinks for exomes and panels).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        background: Option<String>,
        /// TSV `chrom  pos  ref  alt` (1-based genomic) of SNVs applied to the `background`
        /// haplotypes: homozygous, since each interval is one haplotype at the library coverage.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        background_snps: Option<String>,
    },
    Amplicon {
        assay: String,
        reads: u64,
        #[serde(default)]
        pcr: Option<PcrParams>,
        /// Post-PCR size selection (`library::SizeSelect`); absent = none.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        size_select: Option<crate::library::SizeSelect>,
        adapters: Vec<String>,
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        align: BTreeMap<String, String>,
        /// PCR stutter products (`artefact::Stutter` or a preset name); library stage only,
        /// never in the truth.
        #[serde(
            default,
            skip_serializing_if = "Option::is_none",
            deserialize_with = "stutter_form"
        )]
        stutter: Option<Stutter>,
        /// Per-read multi-unit repeat-length shifts (`artefact::LengthBias`); library stage
        /// only, never in the truth.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length_bias: Option<LengthBias>,
        /// Fraction of each parent's reads on a chimera with a template of the same locus.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        chimera_rate: Option<f64>,
    },
    /// Cas9-targeted, no PCR (`crate::cas9`): `PureTarget` / No-Amp or nCATS molecules.
    Cas9 {
        /// Two 20-nt protospacers, each 5'->3' on either strand, NGG following on that strand.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        guides: Option<[String; 2]>,
        /// BED of per-locus cut coordinates (`chrom start end [name]`) in the sample build.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cuts: Option<String>,
        mode: crate::cas9::Cas9Mode,
        /// Molecule length of `one_end` (from the cut into the target); not for `both_ends`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length: Option<crate::cas9::MoleculeLength>,
        reads: u64,
        /// Share of reads from random genome-wide intervals of the sample build's reference.
        #[serde(default, skip_serializing_if = "is_zero")]
        off_target_fraction: f64,
        /// Molecule length `{ mean, sd }` of genome-wide off-target fragments (required when
        /// `off_target_fraction > 0`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        off_target_length: Option<crate::cas9::MoleculeLength>,
        adapters: Vec<String>,
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        align: BTreeMap<String, String>,
        /// Stutter variants of each haplotype's molecules (`artefact::Stutter` or a preset name),
        /// as in `wgs`; library stage only, never in the truth.
        #[serde(
            default,
            skip_serializing_if = "Option::is_none",
            deserialize_with = "stutter_form"
        )]
        stutter: Option<Stutter>,
        /// Per-read multi-unit repeat-length shifts (`artefact::LengthBias`); library stage
        /// only, never in the truth.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length_bias: Option<LengthBias>,
    },
}

/// A preset name (`expected` lists them) resolved by `named`, or the explicit form. The resolved
/// values are what serialize, so the fingerprint records the numbers.
fn preset<'de, D, T>(
    d: D,
    key: &str,
    expected: &str,
    named: impl Fn(&str) -> Option<T>,
) -> Result<T, D::Error>
where
    D: Deserializer<'de>,
    T: DeserializeOwned,
{
    match serde_json::Value::deserialize(d)? {
        serde_json::Value::String(s) => named(&s).ok_or_else(|| {
            D::Error::custom(format!("unknown {key} preset {s:?}; expected {expected}"))
        }),
        v => serde_json::from_value(v).map_err(D::Error::custom),
    }
}

fn stutter_form<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Stutter>, D::Error> {
    preset(d, "stutter", "\"pcr_free\" or \"pcr\"", Stutter::preset).map(Some)
}

fn gc_form<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<[f64; 2]>, D::Error> {
    preset(d, "gc", "\"pcr_free\", \"pcr\" or \"hifi_revio\"", |n| {
        crate::library::gc_preset(n).map(<[_]>::to_vec)
    })
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde's skip_serializing_if signature"
)]
fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Emit {
    /// Also emit the same run without variants (paired negative control).
    #[serde(default)]
    pub wildtype_twin: bool,
    /// SNPs on the haplotypes; left out of the fingerprint when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub snps: Option<Snps>,
}

/// `[emit.snps]`: SNPs from a file and/or drawn at random (`crate::snp`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Snps {
    /// TSV `haplotype pos ref alt` (pos 1-based on the haplotype in `haplotypes.fa`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file: Option<String>,
    /// Expected random SNPs per kb of `region`, per haplotype component.
    #[serde(default)]
    pub random_per_kb: f64,
    #[serde(default)]
    pub region: SnpRegion,
}

/// Where random SNPs may fall.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SnpRegion {
    /// Bases copied from the reference: the flanks and any `reference` segments.
    #[default]
    Flanks,
    /// The units of every segment (between the flanks).
    Repeat,
    All,
}

impl Library {
    /// The library's adapter ids and its adapter → aligner map.
    #[must_use]
    pub fn adapters(&self) -> (&[String], &BTreeMap<String, String>) {
        match self {
            Self::Wgs {
                adapters, align, ..
            }
            | Self::Amplicon {
                adapters, align, ..
            }
            | Self::Cas9 {
                adapters, align, ..
            } => (adapters, align),
        }
    }

    /// Capture/GC/insert/span/probe read thinning, when a WGS library sets `capture`, `gc`,
    /// `insert`, `span_weight` or `probes`.
    #[must_use]
    pub fn thinning(&self) -> Option<crate::library::Thinning<'_>> {
        match self {
            Self::Wgs {
                capture,
                gc,
                insert,
                span_weight,
                probes,
                ..
            } if !capture.is_empty()
                || !gc.is_empty()
                || !insert.is_empty()
                || !span_weight.is_empty()
                || probes.is_some() =>
            {
                Some(crate::library::Thinning {
                    capture,
                    gc,
                    insert,
                    span_weight,
                    probes: probes.as_ref(),
                })
            }
            _ => None,
        }
    }

    /// Molecule artefacts, when a library sets `stutter` or `length_bias`, or an amplicon
    /// library sets `chimera_rate`.
    #[must_use]
    pub fn artefacts(&self) -> Option<Artefacts> {
        match self {
            Self::Wgs {
                stutter,
                length_bias,
                ..
            }
            | Self::Cas9 {
                stutter,
                length_bias,
                ..
            } if stutter.is_some() || length_bias.is_some() => Some(Artefacts {
                stutter: *stutter,
                chimera_rate: 0.0,
                length_bias: *length_bias,
            }),
            Self::Amplicon {
                stutter,
                chimera_rate,
                length_bias,
                ..
            } if stutter.is_some() || chimera_rate.is_some() || length_bias.is_some() => {
                Some(Artefacts {
                    stutter: *stutter,
                    chimera_rate: chimera_rate.unwrap_or(0.0),
                    length_bias: *length_bias,
                })
            }
            _ => None,
        }
    }

    /// Adaptive sampling, when a WGS library sets `adaptive`.
    #[must_use]
    pub const fn adaptive(&self) -> Option<crate::library::Adaptive> {
        match self {
            Self::Wgs { adaptive, .. } => *adaptive,
            _ => None,
        }
    }

    /// Whether the library simulates paralog background reads.
    #[must_use]
    pub const fn paralogs(&self) -> bool {
        matches!(self, Self::Wgs { paralogs: true, .. })
    }

    /// The library's genome background BED, when a WGS library sets `background`.
    #[must_use]
    pub fn background(&self) -> Option<&str> {
        match self {
            Self::Wgs { background, .. } => background.as_deref(),
            _ => None,
        }
    }

    /// The library's `background_snps` TSV, when a WGS library sets it.
    #[must_use]
    pub fn background_snps(&self) -> Option<&str> {
        match self {
            Self::Wgs {
                background_snps, ..
            } => background_snps.as_deref(),
            _ => None,
        }
    }
}

impl RunConfig {
    /// Parse TOML; structural errors and [`RunConfig::problems`]. Cross-checks against packs
    /// live in [`crate::sample`].
    pub fn from_toml(text: &str) -> crate::Result<Self> {
        let cfg: Self = toml::from_str(text)?;
        let problems = cfg.problems();
        if problems.is_empty() {
            Ok(cfg)
        } else {
            Err(crate::Error::InvalidConfig(problems))
        }
    }

    /// Pack-independent value checks: [`RunConfig::artefact_problems`], `run.threads` >= 1,
    /// `sample.sex`, WGS coverage, PCR parameters and `emit.snps.random_per_kb`.
    #[must_use]
    pub fn problems(&self) -> Vec<String> {
        let mut p = self.artefact_problems();
        if self.run.threads == 0 {
            p.push("run.threads: must be >= 1".into());
        }
        if !crate::sample::sex_ok(&self.sample.sex) {
            p.push(format!(
                "sample.sex {:?}: use X, Y and 0 only",
                self.sample.sex
            ));
        }
        for (i, l) in self.library.iter().enumerate() {
            match l {
                Library::Wgs { coverage, .. } if !(coverage.is_finite() && *coverage > 0.0) => {
                    p.push(format!(
                        "library {i}: coverage {coverage} must be finite and > 0"
                    ));
                }
                Library::Amplicon {
                    pcr, size_select, ..
                } => {
                    let errs = pcr.iter().flat_map(PcrParams::check);
                    let errs = errs.chain(
                        size_select
                            .iter()
                            .flat_map(crate::library::SizeSelect::check),
                    );
                    p.extend(errs.map(|e| format!("library {i}: {e}")));
                }
                _ => {}
            }
        }
        if let Some(r) = self.emit.snps.as_ref().map(|s| s.random_per_kb)
            && !(r.is_finite() && r >= 0.0)
        {
            p.push(format!(
                "emit.snps.random_per_kb {r} must be finite and >= 0"
            ));
        }
        p
    }

    /// Molecule-artefact rates outside [0, 1] and bad cas9 settings, as `library {i}: ...`.
    #[must_use]
    pub fn artefact_problems(&self) -> Vec<String> {
        let each = |(i, l): (usize, &Library)| {
            let mut p = l.artefacts().map(|a| a.check()).unwrap_or_default();
            p.extend(l.adaptive().map(|a| a.check()).unwrap_or_default());
            if let Library::Cas9 {
                guides,
                cuts,
                mode,
                length,
                off_target_fraction,
                off_target_length,
                ..
            } = l
            {
                let d = crate::cas9::Design {
                    mode: *mode,
                    length: *length,
                    off_target_fraction: *off_target_fraction,
                    off_target_length: *off_target_length,
                };
                p.extend(crate::cas9::check(guides.as_ref(), cuts.as_deref(), &d));
            }
            p.into_iter().map(move |p| format!("library {i}: {p}"))
        };
        self.library.iter().enumerate().flat_map(each).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bad_values_are_config_errors() {
        let base = "[run]\nseed = 1\nout_dir = \"o\"\nTHREADS\n[reference.b]\nfasta = \"f\"\n\
            [sample]\nbuild = \"b\"\nsex = \"SEX\"\n[[locus]]\npack = \"p\"\n";
        let wgs = "[[library]]\nkind = \"wgs\"\nadapters = [\"a\"]\ncoverage = ";
        let amp = "[[library]]\nkind = \"amplicon\"\nassay = \"x\"\nreads = 9\n\
            adapters = [\"a\"]\npcr = { cycles = 30, alpha = 0.001, e_max = ";
        let cfg = |threads: &str, sex: &str, extra: &str| {
            RunConfig::from_toml(&format!(
                "{}{extra}",
                base.replace("THREADS", threads).replace("SEX", sex)
            ))
        };
        cfg("", "X0", &format!("{wgs}30.0\n{amp}0.9 }}\n")).expect("valid");
        for (threads, sex, extra, needle) in [
            ("threads = 0", "XY", String::new(), "run.threads"),
            ("", "male", String::new(), "sample.sex"),
            ("", "XX", format!("{wgs}-1.0\n"), "coverage -1"),
            ("", "XX", format!("{wgs}nan\n"), "coverage NaN"),
            ("", "XX", format!("{amp}1.5 }}\n"), "pcr: need e_max"),
            (
                "",
                "XX",
                format!("{amp}0.9 }}\nsize_select = {{ min_bp = 0, below = 0.1 }}\n"),
                "size_select: min_bp must be > 0",
            ),
            (
                "",
                "XX",
                format!("{amp}0.9 }}\nsize_select = {{ min_bp = 9, below = 1.5 }}\n"),
                "size_select: below 1.5 must be in (0, 1]",
            ),
            (
                "",
                "XX",
                format!("{amp}0.9 }}\nsize_select = {{ min_bp = 9, below = 0.0 }}\n"),
                "size_select: below 0 must be in (0, 1]",
            ),
            (
                "",
                "XX",
                format!("{amp}0.9 }}\nsize_select = {{ min_bp = 9, below = nan }}\n"),
                "size_select: below NaN",
            ),
            (
                "",
                "XX",
                "[emit.snps]\nrandom_per_kb = -0.5\n".into(),
                "random_per_kb",
            ),
        ] {
            let e = cfg(threads, sex, &extra).expect_err(needle).to_string();
            assert!(e.contains(needle), "{needle:?} not in {e}");
        }
    }

    #[test]
    fn wgs_background_parses_and_round_trips() {
        let base = "[run]\nseed = 1\nout_dir = \"o\"\n[reference.b]\nfasta = \"f\"\n\
            [sample]\nbuild = \"b\"\nsex = \"XX\"\n[[locus]]\npack = \"p\"\n\
            [[library]]\nkind = \"wgs\"\nadapters = [\"a\"]\ncoverage = 30.0\n";
        let plain = RunConfig::from_toml(base).expect("valid");
        assert_eq!(plain.library[0].background(), None);
        let text = toml::to_string(&plain).expect("serialise");
        assert!(!text.contains("background"), "{text}");
        let cfg =
            RunConfig::from_toml(&format!("{base}background = \"sinks.bed\"\n")).expect("valid");
        assert_eq!(cfg.library[0].background(), Some("sinks.bed"));
        let again = RunConfig::from_toml(&toml::to_string(&cfg).expect("serialise"));
        assert_eq!(again.expect("round trip"), cfg);
    }
}
