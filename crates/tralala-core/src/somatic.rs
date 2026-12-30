//! Opt-in skewed, interruption-aware somatic repeat instability (`sim#88`).
//!
//! When `skew == 0` and `interruption_attenuation == 0` (the default), somatic expansion uses the
//! exact v0.8.0 rounded normal draw (`max(1, round(normal(base + shift, sd)))`) with zero extra
//! RNG consumption, preserving 100% SHA-256 bit-identity on all existing configs.
//!
//! When `skew > 0`, lengths are drawn from an exponentially modified Gaussian (EMG):
//! `max(1, round(normal(base + shift, sd) + Exp(mean = eff_skew)))`, where
//! `eff_skew = skew * (1 - interruption_attenuation)^k` and `k` is the interruption count
//! inferred generically from the pack and haplotype structure.

use serde::{Deserialize, Serialize};

use crate::Error;
use crate::config::HaplotypeSpec;
use crate::pack::{Chain, LengthModel, Pack, Segment};
use crate::rng::Stream;

/// Upper bound on `somatic.components`.
pub const MAX_SOMATIC: u32 = 1000;

/// Maximum length (bp) of an adjacent fixed linker segment scanned for motif interruptions.
const MAX_FIXED_INTERRUPTION_BP: usize = 64;

/// `somatic = { segment, sd, components, shift, skew, interruption_attenuation }`: `components`
/// equal-fraction components whose `segment` lengths are drawn from a rounded normal
/// `max(1, round(normal(lengths[segment] + shift, sd)))`, or—when `skew > 0`—an exponentially
/// modified Gaussian with optional per-interruption attenuation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Somatic {
    pub segment: String,
    pub sd: f64,
    pub components: u32,
    /// Mean expansion bias in units.
    #[serde(default)]
    pub shift: f64,
    /// Opt-in right-skewed somatic expansion tail scale in units (exponential mean; 0 = off).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub skew: f64,
    /// Opt-in per-interruption attenuation in `[0, 1]` (`eff_skew = skew * (1 - att)^k`; 0 = off).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub interruption_attenuation: f64,
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde's skip_serializing_if signature"
)]
fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

impl Somatic {
    /// `true` when any opt-in skewed/interruption-attenuated parameter is active.
    #[must_use]
    pub fn is_skewed(&self) -> bool {
        self.skew > 0.0 || self.interruption_attenuation > 0.0
    }

    /// Validate all numeric parameters.
    pub fn validate(&self, pack_id: &str, copy: u32) -> crate::Result<()> {
        let ok = (1..=MAX_SOMATIC).contains(&self.components)
            && self.sd.is_finite()
            && self.sd >= 0.0
            && self.shift.is_finite()
            && self.skew.is_finite()
            && self.skew >= 0.0
            && self.interruption_attenuation.is_finite()
            && (0.0..=1.0).contains(&self.interruption_attenuation);
        if ok {
            return Ok(());
        }
        Err(Error::InvalidConfig(vec![format!(
            "{pack_id}: copy {copy} somatic: need 1..={MAX_SOMATIC} components, finite sd >= 0, \
             finite shift, finite skew >= 0, and interruption_attenuation in [0, 1], got {self:?}"
        )]))
    }
}

/// Expand each `somatic` spec into `components` equal-fraction components of its copy, with
/// lengths drawn from the stream `somatic/{copy}/{spec index}`; other specs pass through.
pub fn expand(
    pack: &Pack,
    specs: &[HaplotypeSpec],
    master: u64,
) -> crate::Result<Vec<HaplotypeSpec>> {
    let mut out = Vec::with_capacity(specs.len());
    for (i, spec) in specs.iter().enumerate() {
        let Some(so) = &spec.somatic else {
            out.push(spec.clone());
            continue;
        };
        let mut rng = Stream::new(master, &format!("somatic/{}/{i}", spec.copy));
        expand_one(pack, spec, so, &mut rng, &mut out)?;
    }
    Ok(out)
}

fn expand_one(
    pack: &Pack,
    spec: &HaplotypeSpec,
    so: &Somatic,
    rng: &mut Stream,
    out: &mut Vec<HaplotypeSpec>,
) -> crate::Result<()> {
    let bad = |m: String| {
        Error::InvalidConfig(vec![format!(
            "{}: copy {} somatic: {m}",
            pack.id, spec.copy
        )])
    };
    so.validate(&pack.id, spec.copy)?;
    if spec.chain.contains_key(&so.segment) {
        return Err(bad(format!("chain.{} fixes the length", so.segment)));
    }
    let base = *spec.lengths.get(&so.segment).ok_or_else(|| {
        bad(format!(
            "lengths.{} (the base length) is required",
            so.segment
        ))
    })?;
    let eff_skew = if so.is_skewed() {
        effective_skew(pack, spec, so, base)
    } else {
        0.0
    };
    // ponytail: every component is a full simulated haplotype;
    // upgrade: shared simulation of components when benchmarks need >1000 components.
    for _ in 0..so.components {
        let len = draw_length(rng, base, so.shift, so.sd, eff_skew);
        let mut c = spec.clone();
        c.lengths.insert(so.segment.clone(), len);
        c.fraction = spec.fraction / f64::from(so.components);
        out.push(c);
    }
    Ok(())
}

/// Draw one somatic repeat length in units (`>= 1`).
///
/// When `eff_skew == 0.0`, draws only `rng.normal(base + shift, sd)` (exact v0.8.0 stream).
/// When `eff_skew > 0.0`, adds an exponential right tail `-eff_skew * ln(1 - U)`.
#[must_use]
pub fn draw_length(rng: &mut Stream, base: u32, shift: f64, sd: f64, eff_skew: f64) -> u32 {
    let core = rng.normal(f64::from(base) + shift, sd);
    let tail = if eff_skew > 0.0 {
        let u = 1.0 - rng.unit_f64(); // (0, 1], so ln is finite and <= 0
        -eff_skew * u.ln()
    } else {
        0.0
    };
    let draw = (core + tail).round().max(1.0);
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "draw >= 1; `as` saturates at u32::MAX"
    )]
    let units = draw as u32;
    units
}

/// Effective right-tail skew after per-interruption attenuation.
#[must_use]
pub fn effective_skew(pack: &Pack, spec: &HaplotypeSpec, so: &Somatic, base: u32) -> f64 {
    if so.skew <= 0.0 {
        return 0.0;
    }
    if so.interruption_attenuation <= 0.0 {
        return so.skew;
    }
    let k = count_interruptions(pack, spec, &so.segment, base);
    so.skew * (1.0 - so.interruption_attenuation).powf(k)
}

/// Count interrupting units/motifs generically from the pack and haplotype spec.
#[must_use]
pub fn count_interruptions(pack: &Pack, spec: &HaplotypeSpec, segment_id: &str, base: u32) -> f64 {
    let segs = active_segments(pack, spec);
    let Some(target_idx) = segs.iter().position(|s| s.id() == segment_id) else {
        return 0.0;
    };
    let Segment::Repeat { chain, .. } = segs[target_idx] else {
        return 0.0;
    };
    let Some(dom_sym) = dominant_symbol(chain) else {
        return 0.0;
    };
    let dom_seq = pack.units.get(dom_sym).map(String::as_str);

    let chain_k = expected_chain_interruptions(chain, dom_sym, base);
    let sibling_k = sibling_repeat_interruptions(pack, spec, &segs, segment_id, dom_sym);
    let fixed_k = adjacent_fixed_interruptions(&segs, target_idx, dom_seq);
    chain_k + sibling_k + fixed_k
}

fn active_segments<'a>(pack: &'a Pack, spec: &HaplotypeSpec) -> Vec<&'a Segment> {
    let Some(class) = spec.class.as_deref().filter(|&c| c != "default") else {
        return pack.segments.iter().collect();
    };
    let Some(ac) = pack.allele_classes.iter().find(|c| c.id == class) else {
        return pack.segments.iter().collect();
    };
    let mut segs: Vec<&'a Segment> = pack
        .segments
        .iter()
        .map(|s| ac.segments.iter().find(|r| r.id() == s.id()).unwrap_or(s))
        .collect();
    segs.extend(
        ac.segments
            .iter()
            .filter(|r| !pack.segments.iter().any(|s| s.id() == r.id())),
    );
    segs
}

fn dominant_symbol(chain: &Chain) -> Option<&str> {
    chain
        .start
        .iter()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(sym, _)| sym.as_str())
}

fn expected_chain_interruptions(chain: &Chain, dom_sym: &str, base: u32) -> f64 {
    let Some(row) = chain.transitions.get(dom_sym) else {
        return 0.0;
    };
    let total: f64 = row.values().copied().sum();
    if total <= 0.0 {
        return 0.0;
    }
    let non_dom: f64 = row
        .iter()
        .filter(|(sym, _)| sym.as_str() != dom_sym)
        .map(|(_, &w)| w)
        .sum();
    if non_dom <= 0.0 {
        return 0.0;
    }
    (non_dom / total) * f64::from(base.saturating_sub(1))
}

fn sibling_repeat_interruptions(
    pack: &Pack,
    spec: &HaplotypeSpec,
    segs: &[&Segment],
    target_id: &str,
    dom_sym: &str,
) -> f64 {
    let counted = pack
        .ranges
        .as_ref()
        .map(|r| r.counted_segments.as_slice())
        .unwrap_or_default();
    let mut total = 0_u32;
    for seg in segs {
        if seg.id() == target_id {
            continue;
        }
        if !counted.is_empty() && !counted.iter().any(|c| c == seg.id()) {
            continue;
        }
        if let Some(explicit) = spec.chain.get(seg.id()) {
            let n = explicit.iter().filter(|u| u.as_str() != dom_sym).count();
            total = total.saturating_add(u32::try_from(n).unwrap_or(u32::MAX));
            continue;
        }
        total = total.saturating_add(segment_non_dom_units(seg, spec, dom_sym));
    }
    f64::from(total)
}

fn segment_non_dom_units(seg: &Segment, spec: &HaplotypeSpec, dom_sym: &str) -> u32 {
    match seg {
        Segment::Repeat { id, chain, length } => {
            if dominant_symbol(chain) == Some(dom_sym) {
                return 0;
            }
            if let Some(&n) = spec.lengths.get(id) {
                return n;
            }
            match length {
                LengthModel::Fixed { value } => *value,
                _ => 1,
            }
        }
        Segment::Array { units, .. } => {
            let n = units.iter().filter(|u| u.as_str() != dom_sym).count();
            u32::try_from(n).unwrap_or(u32::MAX)
        }
        _ => 0,
    }
}

fn adjacent_fixed_interruptions(
    segs: &[&Segment],
    target_idx: usize,
    dom_seq: Option<&str>,
) -> f64 {
    let Some(dom) = dom_seq.filter(|s| !s.is_empty()) else {
        return 0.0;
    };
    let mut total = 0_u32;
    for adj in [target_idx.checked_sub(1), target_idx.checked_add(1)]
        .into_iter()
        .flatten()
    {
        let Some(Segment::Fixed { sequence, .. }) = segs.get(adj) else {
            continue;
        };
        if sequence.is_empty()
            || sequence.len() > MAX_FIXED_INTERRUPTION_BP
            || !sequence.len().is_multiple_of(dom.len())
        {
            continue;
        }
        let non_dom = sequence
            .as_bytes()
            .chunks_exact(dom.len())
            .filter(|chunk| *chunk != dom.as_bytes())
            .count();
        total = total.saturating_add(u32::try_from(non_dom).unwrap_or(u32::MAX));
    }
    f64::from(total)
}

#[cfg(test)]
#[allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "unit tests assert with expect/unwrap"
)]
mod tests {
    use super::*;

    #[test]
    fn zero_skew_matches_v080_normal_stream() {
        let mut a = Stream::new(77, "somatic/1/0");
        let mut b = Stream::new(77, "somatic/1/0");
        for _ in 0..50 {
            let got = draw_length(&mut a, 40, 1.5, 2.0, 0.0);
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "v0.8.0 reference formula"
            )]
            let want = b.normal(41.5, 2.0).round().max(1.0) as u32;
            assert_eq!(got, want);
        }
    }

    #[test]
    fn serialization_omits_zero_skew_fields() {
        let so = Somatic {
            segment: "aag".into(),
            sd: 2.0,
            components: 5,
            shift: 1.0,
            skew: 0.0,
            interruption_attenuation: 0.0,
        };
        let v = serde_json::to_value(&so).expect("json");
        assert_eq!(
            v,
            serde_json::json!({"segment": "aag", "sd": 2.0, "components": 5, "shift": 1.0})
        );
    }

    #[test]
    fn validate_rejects_bad_skew_and_attenuation() {
        let base = Somatic {
            segment: "r".into(),
            sd: 1.0,
            components: 5,
            shift: 0.0,
            skew: 0.0,
            interruption_attenuation: 0.0,
        };
        assert!(base.validate("P", 1).is_ok());
        for bad_skew in [-0.1, f64::NAN, f64::INFINITY] {
            let mut s = base.clone();
            s.skew = bad_skew;
            assert!(s.validate("P", 1).is_err());
        }
        for bad_att in [-0.1, 1.1, f64::NAN, f64::INFINITY] {
            let mut s = base.clone();
            s.interruption_attenuation = bad_att;
            assert!(s.validate("P", 1).is_err());
        }
    }
}
