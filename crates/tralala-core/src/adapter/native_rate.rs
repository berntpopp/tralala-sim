//! Per-read error-rate multiplier (`read_rate_sd`, `read_rate_mix`, `read_rate_weights`, `read_rate_max`).

use super::{AdapterDef, param};

/// Per-read multiplier: lognormal sd, mix `(frac, mult)`, weights (sub, indel, hp), cap, regional sd and slip weights `(rate, size)`.
pub(crate) type ReadRate = (
    f64,
    Option<(f64, f64)>,
    [f64; 3],
    Option<f64>,
    f64,
    [f64; 2],
);

/// `read_rate_sd` in [0, 3] (lognormal sd of the per-read error-rate multiplier; 0: off) and `read_rate_mix`
/// `frac:mult` (with probability `frac` in (0, 1) the multiplier is also times `mult` in (1, 100]: a small
/// low-accuracy read fraction; real ONT's worst-quality fifth of reads has indel var/mean 5.9, the rest 1.4-1.9).
/// `read_rate_weights` `sub,indel,hp` (each in [0, 3], default 1,1,1): substitutions, flank / in-repeat indels and
/// homopolymer indels follow the multiplier m as m^w / E[m^w] (mean rates unchanged): real ONT clean reads err mostly in
/// homopolymers, noisy reads mostly by substitution.
/// `read_rate_max` (> 0, finite): the multiplier is clipped there before the weights, renormalised on the clipped law (real ONT pass reads have mean Q >= 10, so no
/// read is noisier than ~10 % error; uncapped extreme reads stop aligning and drop out of the indel tail).
pub(super) fn read_rate_sd(def: &AdapterDef, p: &mut Vec<String>) -> ReadRate {
    let sd: f64 = param(def, "read_rate_sd", p).unwrap_or(0.0);
    if !(0.0..=3.0).contains(&sd) {
        p.push("param read_rate_sd must be in [0, 3]".into());
    }
    let mix = def.params.get("read_rate_mix").map(|spec| {
        let parts: Vec<Option<f64>> = spec.split(':').map(|t| t.trim().parse().ok()).collect();
        match parts.as_slice() {
            [Some(frac), Some(mult)]
                if *frac > 0.0 && *frac < 1.0 && *mult > 1.0 && *mult <= 100.0 =>
            {
                (*frac, *mult)
            }
            _ => {
                p.push(
                    "param read_rate_mix must be frac:mult, frac in (0, 1), mult in (1, 100]"
                        .into(),
                );
                (0.0, 1.0)
            }
        }
    });
    let mut w = [1.0; 3];
    if let Some(spec) = def.params.get("read_rate_weights") {
        let v: Vec<f64> = spec
            .split(',')
            .filter_map(|x| x.trim().parse().ok())
            .collect();
        if v.len() == 3 && v.iter().all(|x| (0.0..=3.0).contains(x)) && (sd > 0.0 || mix.is_some())
        {
            w.copy_from_slice(&v);
        } else {
            p.push("param read_rate_weights must be sub,indel,hp in [0, 3], with read_rate_sd or read_rate_mix".into());
        }
    }
    let max: Option<f64> = param(def, "read_rate_max", p);
    if max.is_some_and(|x| !(x > 0.0 && x.is_finite()) || (sd <= 0.0 && mix.is_none())) {
        p.push(
            "param read_rate_max must be > 0 and finite, with read_rate_sd or read_rate_mix".into(),
        );
    }
    let reg_sd: f64 = param(def, "region_rate_sd", p).unwrap_or(0.0);
    if !(0.0..=2.0).contains(&reg_sd) {
        p.push("param region_rate_sd must be in [0, 2]".into());
    }
    let sw = slip_read_weight(def, sd > 0.0 || mix.is_some(), p);
    (sd, mix, w, max, reg_sd, sw)
}

/// `repeat_slip_read_weight`: `rate,size` weights in `[0, 3]` coupling repeat slip rate and size to the per-read
/// multiplier; requires `read_rate_sd` or `read_rate_mix` and a `repeat_slip_*` / `repeat_gain_*` rate. When `size > 0`,
/// also requires `repeat_slip_geom` (in `(0, 0.85]`) or `repeat_slip_multi` (in `(0, 0.95]`).
fn slip_read_weight(def: &AdapterDef, has_rate: bool, p: &mut Vec<String>) -> [f64; 2] {
    let mut sw = [0.0; 2];
    let Some(spec) = def.params.get("repeat_slip_read_weight") else {
        return sw;
    };
    let parts: Vec<&str> = spec.split(',').collect();
    let parsed = match parts.as_slice() {
        [a, b] => a
            .trim()
            .parse::<f64>()
            .ok()
            .zip(b.trim().parse::<f64>().ok()),
        _ => None,
    };
    let has_slip = def.params.keys().any(|k| {
        matches!(
            k.as_str(),
            "repeat_slip_2"
                | "repeat_slip_3"
                | "repeat_slip_4plus"
                | "repeat_gain_2"
                | "repeat_gain_3"
                | "repeat_gain_4plus"
        )
    });
    if let Some((rw, sz)) = parsed
        && (0.0..=3.0).contains(&rw)
        && (0.0..=3.0).contains(&sz)
        && has_rate
        && has_slip
    {
        if sz > 0.0 {
            let geom = def
                .params
                .get("repeat_slip_geom")
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(0.0);
            let multi = def
                .params
                .get("repeat_slip_multi")
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(0.0);
            if geom <= 0.0 && multi <= 0.0 {
                p.push("param repeat_slip_read_weight size > 0 needs repeat_slip_geom or repeat_slip_multi > 0".into());
            } else if geom > 0.85 || multi > 0.95 {
                p.push("param repeat_slip_read_weight size > 0 requires repeat_slip_geom <= 0.85 and repeat_slip_multi <= 0.95".into());
            }
        }
        sw = [rw, sz];
    } else {
        p.push("param repeat_slip_read_weight must be rate,size in [0, 3], with read_rate_sd/mix and a repeat_slip_*/repeat_gain_* rate".into());
    }
    sw
}

/// `repeat_indel_scale`: `base` (default: `repeat_del_rate` / `repeat_ins_rate` per base) or `run` (per repeat run,
/// divided by its length); needs `repeat_del_rate` or `repeat_ins_rate`.
pub(super) fn repeat_indel_per_run(def: &AdapterDef, p: &mut Vec<String>) -> bool {
    let Some(v) = def.params.get("repeat_indel_scale") else {
        return false;
    };
    if !["repeat_del_rate", "repeat_ins_rate"]
        .iter()
        .any(|k| def.params.contains_key(*k))
    {
        p.push("param repeat_indel_scale needs repeat_del_rate or repeat_ins_rate".into());
    }
    match v.as_str() {
        "base" => false,
        "run" => true,
        _ => {
            p.push(format!(
                "param repeat_indel_scale must be base or run, not {v:?}"
            ));
            false
        }
    }
}

impl super::super::NativeBasic {
    /// This read's copy with every error rate times a lognormal multiplier of mean 1 (sd `read_rate_sd`, one draw; with
    /// `read_rate_weights` each error type its power of it):
    /// real `HiFi` reads differ in accuracy, so per-read indel counts are overdispersed (var/mean 1.6 vs 1.0).
    /// `None` (no draw) when off.
    pub(crate) fn per_read(&self, rng: &mut crate::rng::Stream) -> Option<Self> {
        let (s, mix, wt, max, _, sw) = self.repeat_rates.4;
        if s <= 0.0 && mix.is_none() {
            return None;
        }
        let mut m = if s > 0.0 {
            rng.normal(-s * s / 2.0, s).exp()
        } else {
            1.0
        };
        if let Some((frac, k)) = mix
            && rng.unit_f64() < frac
        {
            m *= k;
        }
        if let Some(x) = max {
            m = m.min(x);
        }
        // m^w E[m] / E[m^w] (moments of the clipped law with a cap), so every weight keeps the w = 1 mean; w = 1 is m itself
        // (byte-identical to no weights)
        let mom = |w: f64| moment(w, s, mix, max);
        #[expect(clippy::float_cmp, reason = "exactly 1 means the plain multiplier")]
        let pow = |w: f64| {
            if w == 1.0 {
                m
            } else {
                m.powf(w) * mom(1.0) / mom(w)
            }
        };
        let (gs, gi, gh) = (pow(wt[0]), pow(wt[1]), pow(wt[2]));
        let mut c = self.clone();
        (c.error_rate, c.ins_rate, c.del_rate) = (
            (self.error_rate * gs).min(1.0),
            (self.ins_rate * gi).min(1.0),
            (self.del_rate * gi).min(1.0),
        );
        c.repeat_rates.0 = self.repeat_rates.0.map(|r| (r * gi).min(1.0));
        c.repeat_rates.1 = self.repeat_rates.1.map(|r| (r * gi).min(1.0));
        if let Some(qb) = c.qual_bins.as_mut()
            && qb.3
        {
            qb.4 = gs;
        }
        if let Some(h) = c.repeat_rates.2.as_mut() {
            h.del.iter_mut().for_each(|r| *r = (*r * gh).min(1.0));
            h.ins.iter_mut().for_each(|r| *r = (*r * gh).min(1.0));
        }
        if let Some(sm) = c.repeat_rates.3.as_mut() {
            scale_slip(sm, sw, &pow);
        }
        Some(c)
    }
}

/// Apply per-read slip rate and size weights to `sm` (no-op when both weights are 0).
fn scale_slip(sm: &mut super::super::context::SlipModel, sw: [f64; 2], pow: &impl Fn(f64) -> f64) {
    if sw[0] > 0.0 {
        let gr = pow(sw[0]);
        for (l, g) in &mut sm.rates {
            (*l, *g) = ((*l * gr).min(1.0), (*g * gr).min(1.0));
        }
    }
    if sw[1] > 0.0 {
        let gsz = pow(sw[1]);
        if sm.geom > 0.0 {
            sm.geom = (sm.geom * gsz).min(0.85);
        }
        if sm.multi > 0.0 {
            sm.multi = (sm.multi * gsz).min(0.95);
        }
    }
}

/// E[min(m, cap)^w] for m = lognormal (log-mean -s^2/2, log-sd s) times `k` with probability `frac` (the mix), else 1.
/// Without a cap the closed form exp(w (w - 1) s^2 / 2) ((1 - frac) + frac k^w).
fn moment(w: f64, s: f64, mix: Option<(f64, f64)>, cap: Option<f64>) -> f64 {
    let Some(c) = cap else {
        return (w * (w - 1.0) * s * s / 2.0).exp()
            * mix.map_or(1.0, |(f, k)| 1.0 - f + f * k.powf(w));
    };
    let part = |k: f64| {
        if s <= 0.0 {
            return k.min(c).powf(w);
        }
        // E[(kX)^w; kX < c] + c^w P(kX >= c), X lognormal: E[X^w; X < a] = exp(w mu + w^2 s^2 / 2) Phi((ln a - mu - w s^2) / s)
        let (mu, la) = (-s * s / 2.0, (c / k).ln());
        k.powf(w) * (w * (w - 1.0) * s * s / 2.0).exp() * phi((la - mu - w * s * s) / s)
            + c.powf(w) * (1.0 - phi((la - mu) / s))
    };
    mix.map_or_else(|| part(1.0), |(f, k)| (1.0 - f) * part(1.0) + f * part(k))
}

/// Standard normal CDF (Abramowitz-Stegun 7.1.26 erfc, |error| < 1.5e-7).
fn phi(x: f64) -> f64 {
    let z = x.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.327_591_1 * z);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    let tail = 0.5 * poly * (-z * z).exp();
    if x >= 0.0 { 1.0 - tail } else { tail }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Stream;

    #[test]
    fn phi_matches_known_values() {
        for (x, want) in [
            (0.0, 0.5),
            (1.0, 0.841_344_75),
            (-1.96, 0.024_997_9),
            (3.0, 0.998_650_1),
        ] {
            assert!((phi(x) - want).abs() < 1e-6, "{x}: {}", phi(x));
        }
    }

    #[test]
    fn clipped_moments_keep_the_clipped_mean() {
        // refit-3 law (sd 1.8, mix 0.04:6) with a cap at 8: sample min(m, 8)^w E[m] / E[m^w] has the mean E[min(m, 8)]
        let (s, mix, cap) = (1.8, Some((0.04, 6.0)), Some(8.0));
        let mut rng = Stream::new(7, "m");
        let ms: Vec<f64> = (0..400_000)
            .map(|_| {
                let mut m = rng.normal(-s * s / 2.0, s).exp();
                if rng.unit_f64() < 0.04 {
                    m *= 6.0;
                }
                m.min(8.0)
            })
            .collect();
        let n = f64::from(u32::try_from(ms.len()).unwrap());
        let mean = |f: &dyn Fn(f64) -> f64| ms.iter().map(|&m| f(m)).sum::<f64>() / n;
        for w in [0.5, 1.0, 1.4, 2.0] {
            let sampled = mean(&|m| m.powf(w));
            assert!(
                (sampled / moment(w, s, mix, cap) - 1.0).abs() < 0.02,
                "w {w}: {sampled} vs {}",
                moment(w, s, mix, cap)
            );
            let weighted = mean(&|m| m.powf(w) * moment(1.0, s, mix, cap) / moment(w, s, mix, cap));
            assert!(
                (weighted / mean(&|m| m) - 1.0).abs() < 0.02,
                "w {w}: {weighted}"
            );
        }
        // no cap: the closed form
        assert!(
            (moment(1.4, s, mix, None)
                - (1.4_f64 * 0.4 * s * s / 2.0).exp() * (0.96 + 0.04 * 6_f64.powf(1.4)))
            .abs()
                < 1e-12
        );
    }

    #[test]
    fn repeat_slip_read_weight_scales_noisy_reads_and_is_opt_in() {
        use crate::adapter::NativeBasic;
        let mk = |extra: &str| {
            let def = AdapterDef::from_toml(&format!(
                "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", del_rate = \"0.002\", read_rate_mix = \"0.1:20\", repeat_slip_2 = \"0.02\", repeat_gain_2 = \"0.02\", repeat_slip_geom = \"0.12\"{extra} }}\n"
            ))
            .unwrap();
            NativeBasic::from_def(&def)
        };
        let base = mk("").unwrap();
        let zero = mk(", repeat_slip_read_weight = \"0,0\"").unwrap();
        let on = mk(", repeat_slip_read_weight = \"0.25,0.40\"").unwrap();
        let seq = [b"GACGTTGCA".as_slice(), &b"CA".repeat(15), b"TGCACGAT"].concat();
        for s in 0..20 {
            assert_eq!(
                base.record(s, &seq, true, &mut Stream::new(s, "w")).seq,
                zero.record(s, &seq, true, &mut Stream::new(s, "w")).seq
            );
        }
        let mut clean_geom = Vec::new();
        let mut noisy_geom = Vec::new();
        for s in 0..400 {
            let c = on.per_read(&mut Stream::new(s, "w")).unwrap();
            let g = c.repeat_rates.3.unwrap().geom;
            if c.del_rate > 0.01 {
                noisy_geom.push(g);
            } else {
                clean_geom.push(g);
            }
        }
        assert!(
            !clean_geom.is_empty() && !noisy_geom.is_empty() && noisy_geom[0] > clean_geom[0] * 2.5,
            "noisy geom {:?} should exceed clean {:?}",
            noisy_geom.first(),
            clean_geom.first()
        );
        for bad in [
            ", repeat_slip_read_weight = \"0.2\"",
            ", repeat_slip_read_weight = \"-0.1,0.2\"",
            ", repeat_slip_read_weight = \"0.2,,0.3\"",
            ", repeat_slip_read_weight = \"0.2,0.3,x\"",
        ] {
            assert!(mk(bad).is_err(), "{bad}");
        }
        // size > 0 requires repeat_slip_geom (<= 0.85) or repeat_slip_multi (<= 0.95)
        for bad_spec in [
            "read_len = \"5000\", read_len_sd = \"1\", del_rate = \"0.002\", read_rate_mix = \"0.1:20\", repeat_slip_2 = \"0.02\", repeat_slip_read_weight = \"0.2,0.3\"",
            "read_len = \"5000\", read_len_sd = \"1\", del_rate = \"0.002\", read_rate_mix = \"0.1:20\", repeat_slip_2 = \"0.02\", repeat_slip_geom = \"0.9\", repeat_slip_read_weight = \"0.2,0.3\"",
        ] {
            let def = AdapterDef::from_toml(&format!(
                "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ {bad_spec} }}\n"
            ))
            .unwrap();
            assert!(NativeBasic::from_def(&def).is_err(), "{bad_spec}");
        }
    }

    #[test]
    fn sub_len_creates_multi_base_substitution_bursts_and_is_opt_in() {
        use crate::adapter::NativeBasic;
        let mk = |extra: &str| {
            let def = AdapterDef::from_toml(&format!(
                "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", error_rate = \"0.02\"{extra} }}\n"
            ))
            .unwrap();
            NativeBasic::from_def(&def)
        };
        let plain = mk("").unwrap();
        let burst = mk(", sub_len = \"0.5,0.3,0.2\"").unwrap();
        let seq = b"ACGTTGCAAGTCCATG".repeat(40);
        let mut adj_plain = 0usize;
        let mut adj_burst = 0usize;
        for s in 0..80 {
            let a = plain.record(s, &seq, true, &mut Stream::new(s, "sb")).seq;
            let b = burst.record(s, &seq, true, &mut Stream::new(s, "sb")).seq;
            assert_eq!((a.len(), b.len()), (seq.len(), seq.len()));
            adj_plain += (1..seq.len())
                .filter(|&i| a[i] != seq[i] && a[i - 1] != seq[i - 1])
                .count();
            adj_burst += (1..seq.len())
                .filter(|&i| b[i] != seq[i] && b[i - 1] != seq[i - 1])
                .count();
        }
        assert!(
            adj_burst > adj_plain * 8,
            "adjacent subs plain {adj_plain} vs burst {adj_burst}"
        );
        assert!(mk(", sub_len = \"0.5,0.6\"").is_err());
    }
}
