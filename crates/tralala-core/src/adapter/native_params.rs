//! Native adapter param parsing: every check pushes a problem, nothing falls back silently.

use super::Homopolymer;
use super::{AdapterDef, AdapterKind};

#[path = "native_qual.rs"]
mod qualbins;
pub(super) use qualbins::QualBins;
#[path = "native_rate.rs"]
mod rate;
pub(crate) use rate::{ReadRate, ReadScale};

pub(super) fn param<T: std::str::FromStr>(
    def: &AdapterDef,
    key: &str,
    p: &mut Vec<String>,
) -> Option<T> {
    let v = def.params.get(key)?;
    v.parse()
        .map_err(|_| p.push(format!("param {key} = {v:?} is not a valid number")))
        .ok()
}

/// `fragment_shape`: `normal` (default) or `lognormal`, which needs `fragment_mean` and `fragment_sd > 0`.
pub(super) fn lognormal(def: &AdapterDef, has_moments: bool, p: &mut Vec<String>) -> bool {
    match def.params.get("fragment_shape").map(String::as_str) {
        None | Some("normal") => false,
        Some("lognormal") if has_moments => true,
        Some("lognormal") => {
            p.push(
                "param fragment_shape = \"lognormal\" needs fragment_mean and fragment_sd > 0"
                    .into(),
            );
            false
        }
        Some(v) => {
            p.push(format!(
                "param fragment_shape = {v:?}: expected \"normal\" or \"lognormal\""
            ));
            false
        }
    }
}

/// `(error_rate, ins_rate, del_rate)`, each in [0, 1] and summing to at most 1 (0 if absent).
pub(super) fn rates(def: &AdapterDef, p: &mut Vec<String>) -> (f64, f64, f64) {
    let mut rate = |key: &str| {
        let r: f64 = param(def, key, p).unwrap_or(0.0);
        if !(0.0..=1.0).contains(&r) {
            p.push(format!("param {key} {r} not in [0, 1]"));
        }
        r
    };
    let out = (rate("error_rate"), rate("ins_rate"), rate("del_rate"));
    if out.0 + out.1 + out.2 > 1.0 {
        p.push("params error_rate + ins_rate + del_rate exceed 1".into());
    }
    out
}

/// The `tags` param: tab-separated SAM tags `XX:T:value` (empty if absent).
pub(super) fn tags(def: &AdapterDef, p: &mut Vec<String>) -> String {
    let tags = def.params.get("tags").cloned().unwrap_or_default();
    let ok = |t: &str| {
        let b = t.as_bytes();
        b.len() > 5
            && b[2] == b':'
            && b[4] == b':'
            && b[..2].iter().all(u8::is_ascii_alphanumeric)
            && b"AifZHB".contains(&b[3])
    };
    if !tags.is_empty() && tags.split('\t').any(|t| !ok(t)) {
        p.push(format!(
            "param tags {tags:?}: tab-separated SAM tags XX:T:value expected"
        ));
    }
    tags
}

/// The problems of a def that is not `kind = "native"` or sets a param outside `KNOWN`.
pub(super) fn known(def: &AdapterDef) -> Vec<String> {
    let mut p = Vec::new();
    if def.kind != AdapterKind::Native {
        p.push("NativeBasic needs kind = \"native\"".into());
    }
    for k in def.params.keys().filter(|k| !KNOWN.contains(&k.as_str())) {
        p.push(format!("unknown native param {k:?}"));
    }
    p
}

/// `qual`: constant Phred quality, default 30, at most 93 (max printable Phred+33).
pub(super) fn qual(def: &AdapterDef, p: &mut Vec<String>) -> u8 {
    let qual: u8 = param(def, "qual", p).unwrap_or(30);
    if qual > 93 {
        p.push(format!("param qual {qual} > 93 (max printable Phred+33)"));
    }
    qual
}

/// `context_sub_motif` (1-6 bp of ACGT), `context_sub_rate` in [0, 1] and `context_sub_qual` (Phred 2-60, default 11),
/// motif and rate only together, qual only with the rate; `None` when the rate is unset or 0 (no draws).
fn context_sub(def: &AdapterDef, p: &mut Vec<String>) -> Option<(Vec<u8>, f64, u8)> {
    let motif = def
        .params
        .get("context_sub_motif")
        .map(|m| m.as_bytes().to_vec());
    let rate: Option<f64> = param(def, "context_sub_rate", p);
    let qual: Option<u8> = param(def, "context_sub_qual", p);
    if motif
        .as_ref()
        .is_some_and(|m| !(1..=6).contains(&m.len()) || !m.iter().all(|b| b"ACGT".contains(b)))
    {
        p.push("param context_sub_motif must be 1-6 bases of A/C/G/T".into());
    }
    if rate.is_some_and(|r| !(0.0..=1.0).contains(&r)) {
        p.push("param context_sub_rate must be in [0, 1]".into());
    }
    if qual.is_some_and(|q| !(2..=60).contains(&q)) {
        p.push("param context_sub_qual must be in [2, 60]".into());
    }
    match (motif.is_some(), rate.is_some()) {
        (true, false) => p.push("param context_sub_motif needs context_sub_rate".into()),
        (false, true) => p.push("param context_sub_rate needs context_sub_motif".into()),
        _ => {}
    }
    if qual.is_some() && rate.is_none() {
        p.push("param context_sub_qual needs context_sub_rate".into());
    }
    Some((motif?, rate.filter(|&r| r > 0.0)?, qual.unwrap_or(11)))
}

impl super::NativeBasic {
    /// Qualities for a finished read (constant `qual`). With `context_sub`, each base right after the motif in the
    /// read as sequenced (so the two strands differ) is substituted with probability rate and gets its quality: the
    /// Illumina strand-specific error after GGC. Motifs match the read before these edits; no draw when off.
    pub(super) fn context_quals_scratch(
        &self,
        seq: &mut [u8],
        (scale, reused_reg, reused_per): (Option<ReadScale>, bool, Option<bool>),
        scratch: &mut super::precomp::NativeScratch,
        rng: &mut crate::rng::Stream,
    ) -> Vec<u8> {
        let mut qual = vec![self.qual + 33; seq.len()];
        if let Some(b) = &self.qual_bins {
            let read_scale = if b.3 {
                scale.map_or(b.4, |s| s.sub)
            } else {
                b.4
            };
            let reg_sd = if b.3 { self.repeat_rates.4.reg_sd } else { 0.0 };
            let reg = if reg_sd > 0.0 {
                if !reused_reg {
                    super::precomp::fill_region_mults_direct(
                        seq,
                        reg_sd,
                        &mut scratch.anchors,
                        &mut scratch.reg,
                    );
                }
                Some(scratch.reg.as_slice())
            } else {
                None
            };
            let per = if b.2.iter().any(|&m| m > 1.0) {
                let any = reused_per
                    .unwrap_or_else(|| super::precomp::fill_periods_direct(seq, &mut scratch.per));
                any.then_some(scratch.per.as_slice())
            } else {
                None
            };
            let ctx = qualbins::QualApplyCtx {
                read_scale,
                reg,
                per,
                sub_len: &self.indel_len.sub,
            };
            qualbins::apply_with_per(b, &ctx, seq, &mut qual, rng);
        }
        if let Some((motif, rate, q)) = &self.context_sub {
            scratch.ctx_read.clear();
            scratch.ctx_read.extend_from_slice(seq);
            for i in motif.len()..seq.len() {
                if scratch.ctx_read[i - motif.len()..i] == motif[..] && rng.unit_f64() < *rate {
                    seq[i] = substitute(seq[i], rng);
                    qual[i] = q + 33;
                }
            }
        }
        qual
    }
}

/// One of the 3 other bases, uniformly (or any of ACGT if `b` is not uppercase ACGT).
pub(super) fn substitute(b: u8, rng: &mut crate::rng::Stream) -> u8 {
    let others: &[u8] = match b {
        b'A' => b"CGT",
        b'C' => b"AGT",
        b'G' => b"ACT",
        b'T' => b"ACG",
        _ => b"ACGT",
    };
    others[usize::try_from(rng.below(others.len() as u64)).unwrap_or(0)]
}

/// Every param a `kind = "native"` adapter may set.
const KNOWN: &[&str] = &[
    "read_len",
    "fragment_mean",
    "fragment_sd",
    "fragment_shape",
    "error_rate",
    "qual",
    "read_len_sd",
    "ins_rate",
    "del_rate",
    "tags",
    "gc_run_stall",
    "gc_run_ins",
    "gc_run_derail",
    "end_junk",
    "foldback",
    "fold_error",
    "junk_gc",
    "duplicate_rate",
    "duplicate_clip",
    "gc_run_bp",
    "gc_run_ins_after",
    "gc_run_read_frac",
    "repeat_del_rate",
    "repeat_ins_rate",
    "repeat_indel_scale",
    "homopolymer_del_rate",
    "homopolymer_min",
    "homopolymer_ins_rate",
    "repeat_hp_min",
    "read_rate_sd",
    "read_rate_mix",
    "read_rate_weights",
    "read_rate_max",
    "region_rate_sd",
    "del_len",
    "ins_len",
    "sub_len",
    "repeat_slip_2",
    "repeat_slip_3",
    "repeat_slip_4plus",
    "repeat_gain_2",
    "repeat_gain_3",
    "repeat_gain_4plus",
    "repeat_slip_scale",
    "repeat_slip_multi",
    "repeat_slip_geom",
    "repeat_slip_locus_sd",
    "repeat_slip_bias_sd",
    "repeat_slip_units_max",
    "repeat_slip_units_free",
    "repeat_slip_read_weight",
    "end_junk_pct",
    "foldback_pct",
    "duplicate_clip_bp",
    "context_sub_motif",
    "context_sub_rate",
    "context_sub_qual",
    "qual_bins",
    "qual_bins_scale",
    "qual_ramp",
    "qual_repeat_mult",
];

/// `gc_run_stall`, `gc_run_ins`, `gc_run_derail`, `end_junk` and `foldback` (single-end reads with a length spread only).
pub(super) fn probs(def: &AdapterDef, se: bool, p: &mut Vec<String>) -> [f64; 5] {
    [
        "gc_run_stall",
        "gc_run_ins",
        "gc_run_derail",
        "end_junk",
        "foldback",
    ]
    .map(|k| stall_param(def, k, se, p))
}

/// `fold_error` and `junk_gc`, each only with the `foldback` / `end_junk` it modifies.
pub(super) fn degraded(
    def: &AdapterDef,
    se: bool,
    (foldback, end_junk): (f64, f64),
    p: &mut Vec<String>,
) -> (f64, Option<f64>) {
    let fold_error = stall_param(def, "fold_error", se, p);
    let junk_gc: Option<f64> = param(def, "junk_gc", p);
    if junk_gc.is_some_and(|g| !(0.0..=1.0).contains(&g)) {
        p.push("param junk_gc must be in [0, 1]".into());
    }
    if fold_error > 0.0 && foldback == 0.0 {
        p.push("param fold_error needs foldback".into());
    }
    if junk_gc.is_some() && end_junk == 0.0 {
        p.push("param junk_gc needs end_junk".into());
    }
    (fold_error, junk_gc)
}

/// `duplicate_rate` in [0, 1) and `duplicate_clip` in [0, 1], the clip only with duplicates.
pub(super) fn dup_rate(def: &AdapterDef, p: &mut Vec<String>) -> (f64, f64) {
    let v: f64 = param(def, "duplicate_rate", p).unwrap_or(0.0);
    if !(0.0..1.0).contains(&v) {
        p.push("param duplicate_rate must be in [0, 1)".into());
    }
    let c: f64 = param(def, "duplicate_clip", p).unwrap_or(0.0);
    if !(0.0..=1.0).contains(&c) {
        p.push("param duplicate_clip must be in [0, 1]".into());
    }
    if c > 0.0 && v == 0.0 {
        p.push("param duplicate_clip needs duplicate_rate".into());
    }
    (v, c)
}

/// A probability param (`gc_run_stall`, `gc_run_ins`, `gc_run_derail`, `end_junk`, `foldback`) in [0, 1), only for single-end reads with `read_len_sd`.
pub(super) fn stall_param(
    def: &AdapterDef,
    key: &str,
    single_spread: bool,
    p: &mut Vec<String>,
) -> f64 {
    let v: f64 = param(def, key, p).unwrap_or(0.0);
    if !(0.0..1.0).contains(&v) {
        p.push(format!("param {key} must be in [0, 1)"));
    }
    if v > 0.0 && !single_spread {
        p.push(format!(
            "param {key} is for single-end reads with read_len_sd"
        ));
    }
    v
}

/// The read-shape params (and `tags`, `context_sub_*`), each only valid with the feature it shapes. Defaults are today's values.
pub(super) struct Shape {
    pub(super) gc_run_bp: usize,
    pub(super) gc_run_ins_after: usize,
    pub(super) gc_run_read_frac: f64,
    pub(super) repeat_rates: super::RepeatRates,
    pub(super) indel_len: super::IndelLen,
    pub(super) tags: String,
    pub(super) context_sub: Option<(Vec<u8>, f64, u8)>,
    pub(super) qual_bins: Option<QualBins>,
    pub(super) end_junk_pct: (u64, u64),
    pub(super) foldback_pct: (u64, u64),
    pub(super) duplicate_clip_bp: (u64, u64),
}

// Defaults keep older configs byte-identical; each is chosen, not fitted (docs/adapters.md).
// ponytail: chosen shape defaults; upgrade: fit each to real ONT / capture reads and set it in the shipped adapters.
/// `gc_run_bp` default: chosen, not fitted (with `gc_run_stall`, #164).
const GC_RUN_BP: usize = 12;
/// `end_junk_pct` default: chosen, not fitted (with `end_junk`, #165).
const END_JUNK_PCT: (u64, u64) = (10, 25);
/// `foldback_pct` default: chosen, not fitted (with `foldback`, #188).
const FOLDBACK_PCT: (u64, u64) = (50, 100);
/// `duplicate_clip_bp` default: chosen, not fitted (with `duplicate_clip`, #220).
const DUPLICATE_CLIP_BP: (u64, u64) = (5, 15);
/// A percent range cannot exceed the whole read.
const MAX_PCT: u64 = 100;

impl Shape {
    #[expect(clippy::too_many_lines, reason = "one field per read-shape param")]
    pub(super) fn from_def(
        def: &AdapterDef,
        (stall, ins, junk, fold, clip): (f64, f64, f64, f64, f64),
        p: &mut Vec<String>,
    ) -> Self {
        let gc_run_bp = param(def, "gc_run_bp", p).unwrap_or(GC_RUN_BP);
        let [rdel, rins] = [
            ("repeat_del_rate", "del_rate"),
            ("repeat_ins_rate", "ins_rate"),
        ]
        .map(|(key, base)| {
            let v: Option<f64> = param(def, key, p);
            if v.is_some_and(|d| !(0.0..=1.0).contains(&d)) {
                p.push(format!("param {key} must be in [0, 1]"));
            }
            if v.is_some() && !def.params.contains_key(base) {
                p.push(format!("param {key} needs {base}"));
            }
            v
        });
        if gc_run_bp == 0 {
            p.push("param gc_run_bp must be a positive integer".into());
        }
        let mut needs = |key: &str, on: f64, feature: &str| {
            if on == 0.0 && def.params.contains_key(key) {
                p.push(format!("param {key} needs {feature}"));
            }
        };
        needs(
            "gc_run_bp",
            stall + ins,
            "gc_run_stall, gc_run_ins or gc_run_derail",
        );
        needs("gc_run_ins_after", ins, "gc_run_ins or gc_run_derail");
        needs("gc_run_read_frac", ins, "gc_run_ins or gc_run_derail");
        needs("end_junk_pct", junk, "end_junk");
        needs("foldback_pct", fold, "foldback");
        needs("duplicate_clip_bp", clip, "duplicate_clip");
        Self {
            gc_run_bp,
            gc_run_ins_after: param(def, "gc_run_ins_after", p).unwrap_or(0),
            gc_run_read_frac: read_frac(def, p),
            repeat_rates: (
                rdel,
                rins,
                homopolymer(def, p),
                unit_slip(def, p),
                rate::read_rate_sd(def, p),
                rate::repeat_indel_per_run(def, p),
            ),
            indel_len: super::IndelLen {
                del: len_probs(def, "del_len", &["del_rate"], p),
                ins: len_probs(def, "ins_len", &["ins_rate", "homopolymer_ins_rate"], p),
                sub: len_probs(def, "sub_len", &["error_rate", "qual_bins"], p),
            },
            tags: tags(def, p),
            context_sub: context_sub(def, p),
            qual_bins: qualbins::qual_bins(def, p),
            end_junk_pct: range(def, "end_junk_pct", END_JUNK_PCT, MAX_PCT, p),
            foldback_pct: range(def, "foldback_pct", FOLDBACK_PCT, MAX_PCT, p),
            duplicate_clip_bp: range(
                def,
                "duplicate_clip_bp",
                DUPLICATE_CLIP_BP,
                u64::from(u32::MAX),
                p,
            ),
        }
    }
}

/// An inclusive integer range param `min-max` with `1 <= min <= max <= cap` (`default` if absent).
pub(super) fn range(
    def: &AdapterDef,
    key: &str,
    default: (u64, u64),
    cap: u64,
    p: &mut Vec<String>,
) -> (u64, u64) {
    let Some(v) = def.params.get(key) else {
        return default;
    };
    let parsed = v
        .split_once('-')
        .and_then(|(a, b)| Some((a.trim().parse().ok()?, b.trim().parse().ok()?)));
    match parsed {
        Some((a, b)) if 0 < a && a <= b && b <= cap => (a, b),
        _ => {
            p.push(format!(
                "param {key} = {v:?}: expected min-max with 1 <= min <= max <= {cap}"
            ));
            default
        }
    }
}

/// `gc_run_read_frac` in (0, 1], default 1 (every read degrades in G/C runs).
fn read_frac(def: &AdapterDef, p: &mut Vec<String>) -> f64 {
    let v: f64 = param(def, "gc_run_read_frac", p).unwrap_or(1.0);
    if !(v > 0.0 && v <= 1.0) {
        p.push("param gc_run_read_frac must be in (0, 1]".into());
    }
    v
}

/// Comma-separated rates in [0, 1] (`None`: unset; empty: invalid).
fn rate_list(def: &AdapterDef, key: &str, p: &mut Vec<String>) -> Option<Vec<f64>> {
    let v = def.params.get(key)?;
    let r = v
        .split(',')
        .map(|x| {
            x.trim()
                .parse::<f64>()
                .ok()
                .filter(|d| (0.0..=1.0).contains(d))
        })
        .collect::<Option<Vec<_>>>()
        .unwrap_or_default();
    if r.is_empty() {
        p.push(format!(
            "param {key} must be rates in [0, 1], comma-separated"
        ));
    }
    Some(r)
}

/// `del_len` / `ins_len` (`key`): probabilities of event length 1, 2, ..., each in [0, 1], summing to 1 within 1e-6;
/// needs one of the `rates` that draw such events (empty: unset).
fn len_probs(def: &AdapterDef, key: &str, rates: &[&str], p: &mut Vec<String>) -> Vec<f64> {
    let Some(v) = rate_list(def, key, p) else {
        return Vec::new();
    };
    if !v.is_empty() && (v.iter().sum::<f64>() - 1.0).abs() > 1e-6 {
        p.push(format!("param {key} probabilities must sum to 1"));
    }
    if !rates.iter().any(|r| def.params.contains_key(*r)) {
        p.push(format!("param {key} needs {}", rates.join(" or ")));
    }
    v
}

/// `homopolymer_del_rate`: rates per run length from `homopolymer_min` (default 5, >= 2; only with the rate), the last
/// for all longer runs; needs `del_rate`. `homopolymer_ins_rate`: rates per run length from 1 (a copy of the base).
/// `repeat_hp_min` (>= 2): inside tandem repeats only runs this long take `homopolymer_del_rate`; needs it and a
/// repeat rate.
fn homopolymer(def: &AdapterDef, p: &mut Vec<String>) -> Option<Homopolymer> {
    let del = rate_list(def, "homopolymer_del_rate", p);
    let ins = rate_list(def, "homopolymer_ins_rate", p);
    let min: Option<usize> = param(def, "homopolymer_min", p);
    let repeat_min: Option<usize> = param(def, "repeat_hp_min", p);
    if repeat_min.is_some_and(|m| m < 2) {
        p.push("param repeat_hp_min must be >= 2".into());
    }
    let has_rep = ["repeat_del_rate", "repeat_ins_rate"]
        .iter()
        .any(|k| def.params.contains_key(*k));
    if repeat_min.is_some() && (del.is_none() || !has_rep) {
        p.push(
            "param repeat_hp_min needs homopolymer_del_rate and repeat_del_rate or repeat_ins_rate"
                .into(),
        );
    }
    if min.is_some_and(|m| m < 2) {
        p.push("param homopolymer_min must be >= 2".into());
    }
    if min.is_some() && del.is_none() {
        p.push("param homopolymer_min needs homopolymer_del_rate".into());
    }
    if del.is_some() && !def.params.contains_key("del_rate") {
        p.push("param homopolymer_del_rate needs del_rate".into());
    }
    (del.is_some() || ins.is_some()).then(|| Homopolymer {
        del: del.unwrap_or_default(),
        min: min.unwrap_or(5),
        ins: ins.unwrap_or_default(),
        repeat_min,
    })
}

/// `repeat_slip_units_max` / `repeat_slip_units_free` (`key`) >= 1, per-unit scale only (0 when unset: off).
fn unit_count(def: &AdapterDef, key: &str, per_unit: bool, p: &mut Vec<String>) -> u32 {
    let v: Option<u32> = param(def, key, p);
    if v == Some(0) {
        p.push(format!("param {key} must be >= 1"));
    }
    if v.is_some() && !per_unit {
        p.push(format!("param {key} needs repeat_slip_scale = \"unit\""));
    }
    v.unwrap_or(0)
}

/// `repeat_slip_*` (one-unit loss) and `repeat_gain_*` (one-unit gain) per period 2 / 3 / 4plus, each in [0, 1] with
/// loss + gain <= 1 per period; unset ones are 0, and `None` when none is set. `repeat_slip_scale` = `run` (default:
/// the rates are per run) or `unit` (per unit: a run of n units changes with 1 - (1 - r)^n); `repeat_slip_multi` in
/// [0, 1], `repeat_slip_locus_sd` >= 0 (default 0) and `repeat_slip_units_max` >= 1 (per-unit only: units counted
/// at most; default no cap) and `repeat_slip_units_free` >= 1 (per-unit only: a run's first units never slip).
#[expect(clippy::too_many_lines, reason = "one check per repeat_slip_* param")]
pub(super) fn unit_slip(
    def: &AdapterDef,
    p: &mut Vec<String>,
) -> Option<super::context::SlipModel> {
    let mut any = false;
    let mut get = |key: &str, p: &mut Vec<String>| {
        let v: Option<f64> = param(def, key, p);
        if v.is_some_and(|x| !(0.0..=1.0).contains(&x)) {
            p.push(format!("param {key} must be in [0, 1]"));
        }
        any |= v.is_some();
        v.unwrap_or(0.0)
    };
    let out = ["2", "3", "4plus"].map(|k| {
        let r = (
            get(&format!("repeat_slip_{k}"), p),
            get(&format!("repeat_gain_{k}"), p),
        );
        if r.0 + r.1 > 1.0 {
            p.push(format!(
                "params repeat_slip_{k} + repeat_gain_{k} must be <= 1"
            ));
        }
        r
    });
    let scale: Option<String> = param(def, "repeat_slip_scale", p);
    let per_unit = match scale.as_deref() {
        None | Some("run") => false,
        Some("unit") => true,
        Some(x) => {
            p.push(format!(
                "param repeat_slip_scale must be run or unit, not {x:?}"
            ));
            false
        }
    };
    let multi: Option<f64> = param(def, "repeat_slip_multi", p);
    if multi.is_some_and(|x| !(0.0..=1.0).contains(&x)) {
        p.push("param repeat_slip_multi must be in [0, 1]".into());
    }
    let geom: Option<f64> = param(def, "repeat_slip_geom", p);
    if geom.is_some_and(|x| !(0.0..1.0).contains(&x)) {
        p.push("param repeat_slip_geom must be in [0, 1)".into());
    }
    if multi.is_some_and(|x| x > 0.0) && geom.is_some_and(|x| x > 0.0) {
        p.push("params repeat_slip_multi and repeat_slip_geom cannot both be > 0".into());
    }
    let locus_sd: Option<f64> = param(def, "repeat_slip_locus_sd", p);
    if locus_sd.is_some_and(|x| !(x.is_finite() && x >= 0.0)) {
        p.push("param repeat_slip_locus_sd must be finite and >= 0".into());
    }
    let bias_sd: Option<f64> = param(def, "repeat_slip_bias_sd", p);
    if bias_sd.is_some_and(|x| !(x.is_finite() && x >= 0.0)) {
        p.push("param repeat_slip_bias_sd must be finite and >= 0".into());
    }
    // the bias tilts loss against gain, so with no period setting both it would silently do nothing
    if any && bias_sd.is_some_and(|x| x > 0.0) && !out.iter().any(|&(l, g)| l > 0.0 && g > 0.0) {
        p.push("param repeat_slip_bias_sd > 0 needs a period with both repeat_slip_* and repeat_gain_* > 0".into());
    }
    for (key, set) in [
        ("repeat_slip_scale", scale.is_some()),
        ("repeat_slip_multi", multi.is_some()),
        ("repeat_slip_geom", geom.is_some()),
        ("repeat_slip_locus_sd", locus_sd.is_some()),
        ("repeat_slip_bias_sd", bias_sd.is_some()),
    ] {
        if set && !any {
            p.push(format!(
                "param {key} needs a repeat_slip_* or repeat_gain_* rate"
            ));
        }
    }
    any.then_some(super::context::SlipModel {
        rates: out,
        per_unit,
        multi: multi.unwrap_or(0.0),
        geom: geom.unwrap_or(0.0),
        locus_sd: locus_sd.unwrap_or(0.0),
        bias_sd: bias_sd.unwrap_or(0.0),
        units_max: unit_count(def, "repeat_slip_units_max", per_unit, p),
        units_free: unit_count(def, "repeat_slip_units_free", per_unit, p),
    })
}

/// Exact allowlist of keys accepted by [`unit_slip`] / [`slip_model`].
const SLIP_PARAMS: &[&str] = &[
    "repeat_slip_2",
    "repeat_slip_3",
    "repeat_slip_4plus",
    "repeat_gain_2",
    "repeat_gain_3",
    "repeat_gain_4plus",
    "repeat_slip_scale",
    "repeat_slip_multi",
    "repeat_slip_geom",
    "repeat_slip_locus_sd",
    "repeat_slip_bias_sd",
    "repeat_slip_units_max",
    "repeat_slip_units_free",
];

/// A whole-unit slip model from adapter-style `repeat_slip_*` / `repeat_gain_*` params (string values, as in an adapter's
/// `params`), validated like a native adapter's; for slips outside an adapter (library `background_slips`).
///
/// # Errors
/// An unknown key, an invalid value, or no slip / gain rate.
pub fn slip_model(
    params: &std::collections::BTreeMap<String, String>,
) -> Result<super::context::SlipModel, String> {
    if let Some(k) = params.keys().find(|k| !SLIP_PARAMS.contains(&k.as_str())) {
        return Err(format!(
            "{k:?} is not a repeat_slip_* / repeat_gain_* param"
        ));
    }
    let mut t = toml::Table::new();
    t.insert("id".into(), "slips".into());
    t.insert("platform".into(), "any".into());
    t.insert("kind".into(), "native".into());
    t.insert(
        "params".into(),
        toml::Value::try_from(params).map_err(|e| e.to_string())?,
    );
    let def: AdapterDef = t.try_into().map_err(|e: toml::de::Error| e.to_string())?;
    let mut p = Vec::new();
    let m = unit_slip(&def, &mut p);
    match (p.is_empty(), m) {
        (true, Some(m)) => Ok(m),
        (true, None) => Err("needs a repeat_slip_* or repeat_gain_* rate".into()),
        (false, _) => Err(p.join("; ")),
    }
}
