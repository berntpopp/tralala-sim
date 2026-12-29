//! `[pedigree]` configuration and topological validation for deterministic family simulation.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::config::{HaplotypeSpec, RunConfig};

/// Nuclear family or multi-generation pedigree specification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pedigree {
    /// Pedigree members (founders and children); founders have `mother = None, father = None`.
    pub member: Vec<MemberSpec>,
    /// Optional meiotic transmission and instability rules.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub transmission: Vec<TransmissionSpec>,
}

/// One individual in a pedigree.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MemberSpec {
    /// Unique member id (also the output subdirectory name and `@RG SM` sample name).
    pub id: String,
    /// Sex-chromosome complement (`XX`, `XY`, `X0`, `XXY`, ...).
    pub sex: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mother: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub father: Option<String>,
    /// Founder-only per-locus overrides (copies / haplotype specs).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub locus: Vec<MemberLocusSpec>,
}

impl MemberSpec {
    /// `true` when both parents are absent.
    #[must_use]
    pub const fn is_founder(&self) -> bool {
        self.mother.is_none() && self.father.is_none()
    }
}

/// Founder override for one base `[[locus]]` (matched by pack id or pack path).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MemberLocusSpec {
    /// Matches a base `[[locus]]` by pack id or pack path.
    pub pack: String,
    /// Optional copy-count override (e.g. `1` for an autosomal heterozygous deletion carrier).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub copies: Option<u32>,
    #[serde(default)]
    pub haplotype: Vec<HaplotypeSpec>,
}

/// Which parent a gamete comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ParentSide {
    Maternal,
    Paternal,
}

impl ParentSide {
    /// Lowercase label for stream paths and `pedigree_truth.tsv`.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Maternal => "maternal",
            Self::Paternal => "paternal",
        }
    }
}

/// Meiotic segregation, repeat instability, interruption loss, and methylation reprogramming rule.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TransmissionSpec {
    /// Target child member id (`None` matches any child).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub child: Option<String>,
    /// Target locus pack id (`None` matches any locus).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub locus: Option<String>,
    /// Target parental side (`None` matches either parent).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub parent: Option<ParentSide>,
    /// Explicit 1-based parental copy to transmit (`0` selects a deleted/null copy).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub parental_copy: Option<u32>,
    /// Target repeat segment id for in-place length mutation (`None` = last counted repeat segment).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub segment: Option<String>,
    /// Deterministic unit-count delta (overrides `step_mean` / `step_sd` when set).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta: Option<i32>,
    /// Mean meiotic unit step when `delta` is unset.
    #[serde(default)]
    pub step_mean: f64,
    /// SD of meiotic unit step when `delta` is unset.
    #[serde(default)]
    pub step_sd: f64,
    /// Number of interruption blocks (e.g. `AGG`) to drop during meiosis (default 0: preserve all).
    #[serde(default)]
    pub drop_interruptions: u32,
    /// Post-meiotic `CpG` methylation level when the transmitted allele enters the pathogenic band.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub full_mutation_methylation: Option<f64>,
}

impl Pedigree {
    /// Pack-independent validation of `[pedigree]`.
    #[must_use]
    pub fn problems(&self, cfg: &RunConfig) -> Vec<String> {
        let mut p = Vec::new();
        if !cfg.sweep.is_empty() {
            p.push("pedigree: cannot combine [pedigree] with [sweep]".into());
        }
        if self.member.is_empty() {
            p.push("pedigree: at least one [[pedigree.member]] is required".into());
            return p;
        }
        let ids = self.check_members(&mut p);
        if p.is_empty()
            && let Err(e) = self.topo_order()
        {
            p.push(format!("pedigree: {e}"));
        }
        self.check_transmissions(&ids, &mut p);
        p
    }

    fn check_members(&self, p: &mut Vec<String>) -> BTreeMap<&str, bool> {
        let mut ids = BTreeMap::new();
        for m in &self.member {
            if !valid_id(&m.id) {
                p.push(format!("pedigree: invalid member id {:?}", m.id));
            } else if ids.insert(m.id.as_str(), m.is_founder()).is_some() {
                p.push(format!("pedigree: duplicate member id {:?}", m.id));
            }
            if !crate::sample::sex_ok(&m.sex) {
                p.push(format!(
                    "pedigree.{}: sex {:?} must use X, Y and 0 only",
                    m.id, m.sex
                ));
            }
            if m.mother.is_some() != m.father.is_some() {
                p.push(format!(
                    "pedigree.{}: specify both mother and father, or neither (founder)",
                    m.id
                ));
            }
            if !m.is_founder() && !m.locus.is_empty() {
                p.push(format!(
                    "pedigree.{}: non-founder cannot set locus overrides (alleles come from parents)",
                    m.id
                ));
            }
        }
        for m in &self.member {
            for (role, parent) in [("mother", &m.mother), ("father", &m.father)] {
                if let Some(pid) = parent {
                    if pid == &m.id {
                        p.push(format!("pedigree.{}: {role} cannot be self", m.id));
                    } else if !ids.contains_key(pid.as_str()) {
                        p.push(format!("pedigree.{}: unknown {role} {pid:?}", m.id));
                    }
                }
            }
        }
        ids
    }

    fn check_transmissions(&self, ids: &BTreeMap<&str, bool>, p: &mut Vec<String>) {
        for (i, t) in self.transmission.iter().enumerate() {
            if let Some(c) = &t.child {
                match ids.get(c.as_str()) {
                    None => p.push(format!("pedigree.transmission[{i}]: unknown child {c:?}")),
                    Some(true) => p.push(format!(
                        "pedigree.transmission[{i}]: {c:?} is a founder, not a child"
                    )),
                    Some(false) => {}
                }
            }
            if !(t.step_mean.is_finite() && t.step_sd.is_finite() && t.step_sd >= 0.0) {
                p.push(format!(
                    "pedigree.transmission[{i}]: step_mean/step_sd must be finite with step_sd >= 0"
                ));
            }
            if let Some(m) = t.full_mutation_methylation
                && !(0.0..=1.0).contains(&m)
            {
                p.push(format!(
                    "pedigree.transmission[{i}]: full_mutation_methylation {m} not in [0, 1]"
                ));
            }
        }
    }

    /// Member indices in deterministic parent-before-child topological order.
    pub fn topo_order(&self) -> Result<Vec<usize>, String> {
        let mut resolved = BTreeSet::new();
        let mut order = Vec::with_capacity(self.member.len());
        while order.len() < self.member.len() {
            let mut progressed = false;
            for (i, m) in self.member.iter().enumerate() {
                if resolved.contains(m.id.as_str()) {
                    continue;
                }
                let ready = m.mother.as_deref().is_none_or(|id| resolved.contains(id))
                    && m.father.as_deref().is_none_or(|id| resolved.contains(id));
                if ready {
                    resolved.insert(m.id.as_str());
                    order.push(i);
                    progressed = true;
                }
            }
            if !progressed {
                return Err("cycle detected in parent relationships".into());
            }
        }
        Ok(order)
    }

    /// Most specific transmission rule matching `(child, locus, side)`.
    #[must_use]
    pub fn matching_rule(
        &self,
        child: &str,
        locus: &str,
        side: ParentSide,
    ) -> Option<&TransmissionSpec> {
        self.transmission
            .iter()
            .filter(|t| {
                t.child.as_deref().is_none_or(|c| c == child)
                    && t.locus.as_deref().is_none_or(|l| l == locus)
                    && t.parent.is_none_or(|p| p == side)
            })
            .max_by_key(|t| {
                usize::from(t.child.is_some())
                    + usize::from(t.locus.is_some())
                    + usize::from(t.parent.is_some())
            })
    }
}

fn valid_id(id: &str) -> bool {
    !id.is_empty()
        && id != "."
        && id != ".."
        && !id.contains(['/', '\\', '\0'])
        && !id.chars().any(char::is_whitespace)
}
