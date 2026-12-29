//! Binned base qualities (`qual_bins`, `qual_ramp`): Illumina `NovaSeq` writes 4 quality values and its substitutions sit
//! almost all on the low bin. Real HG002 `NovaSeq` PCR-free flanks at GIAB-masked positions: Q11 holds 2.8 % of bases
//! and 89 % of mismatches (error 0.10), Q25 4.9 % (0.0035), Q37 92 % (0.00014); mismatches rise 4x from the first to
//! the last tenth of the read (0.0014 to 0.0054). A flat `qual` with `error_rate` gives neither. Inside tandem repeats
//! the low bins are commoner at periods 3 and 4 (Q11 4.4 % / 4.0 % vs 2.8 %, Q25 6.7 % / 6.3 % vs 4.9 %) and not at
//! period 2 (2.8 %): `qual_repeat_mult`.
//! ponytail: no lift in the bases after a repeat (real Q11 3.4-3.8 % in the 30 genomic bp after the span, read direction
//! unmeasured); upgrade: measure it per read orientation and add a post-repeat multiplier.

use super::{AdapterDef, param, substitute};
use crate::rng::Stream;

/// `(phred, share, error)` bins, the first the high-quality one, the ramp along the read, the share multipliers inside
/// tandem repeats of period 2, 3 and 4-6, whether `qual_bins_scale` is enabled, and the per-read scale (1.0 when off).
pub(crate) type QualBins = (Vec<(u8, f64, f64)>, f64, [f64; 3], bool, f64);

/// `qual_bins = "37:0.92:0.00014,25:0.049:0.0035,11:0.029:0.1"` (Phred 2-60 : share : substitution probability, shares
/// summing to 1, the first bin taking what the ramp leaves) and `qual_ramp` (in [0, 2): the shares of every bin after the
/// first scale by `1 + ramp (x - 0.5)` at read fraction x) and `qual_repeat_mult` (three values in [1, 4], periods 2, 3 and
/// 4-6: the same shares times this inside exact tandem runs of >= 12 bp, by the shortest period covering the base).
/// Replaces `qual` and `error_rate`, so both must be unset.
pub(super) fn qual_bins(def: &AdapterDef, p: &mut Vec<String>) -> Option<QualBins> {
    let ramp: Option<f64> = param(def, "qual_ramp", p);
    let rep = def.params.get("qual_repeat_mult");
    let scale_raw = def.params.get("qual_bins_scale");
    let Some(text) = def.params.get("qual_bins") else {
        for (k, on) in [
            ("qual_ramp", ramp.is_some()),
            ("qual_repeat_mult", rep.is_some()),
            ("qual_bins_scale", scale_raw.is_some()),
        ] {
            if on {
                p.push(format!("param {k} needs qual_bins"));
            }
        }
        return None;
    };
    let scale_on = bins_scale(def, scale_raw, p);
    let mult = repeat_mult(rep, p);
    let mut bins = Vec::new();
    for t in text.split(',') {
        let f: Vec<&str> = t.trim().split(':').collect();
        let b = (f.len() == 3)
            .then(|| {
                Some((
                    f[0].parse::<u8>().ok()?,
                    f[1].parse::<f64>().ok()?,
                    f[2].parse::<f64>().ok()?,
                ))
            })
            .flatten()
            .filter(|&(q, s, e)| {
                (2..=60).contains(&q) && (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&e)
            });
        let Some(b) = b else {
            p.push(format!(
                "param qual_bins entry {t:?}: phred(2-60):share:error expected"
            ));
            return None;
        };
        bins.push(b);
    }
    let ramp = ramp.unwrap_or(0.0);
    let rest: f64 = bins.iter().skip(1).map(|b| b.1).sum();
    if ((bins[0].1 + rest) - 1.0).abs() > 1e-6 {
        p.push("param qual_bins shares must sum to 1".into());
    }
    let top = mult.iter().copied().fold(1.0, f64::max);
    if !(0.0..2.0).contains(&ramp) || rest * (1.0 + ramp / 2.0) * top > 1.0 {
        p.push("param qual_ramp must be in [0, 2) and, with qual_repeat_mult, leave the first qual_bins share >= 0".into());
    }
    for k in ["qual", "error_rate"] {
        if def.params.contains_key(k) {
            p.push(format!("param qual_bins replaces {k}: unset it"));
        }
    }
    Some((bins, ramp, mult, scale_on, 1.0))
}

/// `qual_bins_scale`: `"true"` or `"false"` (default); when `"true"`, needs `read_rate_sd`, `read_rate_mix` or `region_rate_sd`.
fn bins_scale(def: &AdapterDef, raw: Option<&String>, p: &mut Vec<String>) -> bool {
    match raw.map(String::as_str) {
        None | Some("false") => false,
        Some("true") => {
            if !["read_rate_sd", "read_rate_mix", "region_rate_sd"]
                .iter()
                .any(|k| def.params.contains_key(*k))
            {
                p.push("param qual_bins_scale = \"true\" needs read_rate_sd, read_rate_mix or region_rate_sd".into());
            }
            true
        }
        Some(v) => {
            p.push(format!(
                "param qual_bins_scale must be true or false, not {v:?}"
            ));
            false
        }
    }
}

/// `qual_repeat_mult`: three multipliers in [1, 4] (periods 2, 3, 4-6), all 1 when unset.
fn repeat_mult(rep: Option<&String>, p: &mut Vec<String>) -> [f64; 3] {
    let mut mult = [1.0; 3];
    if let Some(r) = rep {
        let v: Vec<f64> = r.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        if v.len() == 3 && v.iter().all(|m| (1.0..=4.0).contains(m)) {
            mult.copy_from_slice(&v);
        } else {
            p.push(format!(
                "param qual_repeat_mult {r:?}: three values in [1, 4] expected"
            ));
        }
    }
    mult
}

/// Per base: the shortest period (2-6) of an exact tandem run of >= 12 bp covering it, 0 for none.
#[cfg(test)]
fn periods(seq: &[u8]) -> Vec<u8> {
    let mut per = vec![0_u8; seq.len()];
    let _ = super::super::precomp::fill_periods_direct(seq, &mut per);
    per
}

/// Effective `(share_mult, err_overflow)` for `qual_bins` lower bins (exact `base_m` when unscaled).
#[expect(clippy::float_cmp, reason = "exact 1.0 when per-read scaling is off")]
fn scale_mult(base_m: f64, rest: f64, read_scale: f64, reg: Option<f64>) -> (f64, f64) {
    if read_scale == 1.0 && reg.is_none() {
        return (base_m, 1.0);
    }
    let raw_m = base_m * read_scale * reg.unwrap_or(1.0);
    let low_sum = rest * raw_m;
    if low_sum > 1.0 {
        (raw_m / low_sum, low_sum)
    } else {
        (raw_m, 1.0)
    }
}

/// Precomputed per-read inputs for [`apply_with_per`].
pub(super) struct QualApplyCtx<'a> {
    pub(super) read_scale: f64,
    pub(super) reg: Option<&'a [f64]>,
    pub(super) per: Option<&'a [u8]>,
    pub(super) sub_len: &'a [f64],
}

/// Draw each base's bin (two draws: bin, then substitution), substitute with the bin's error and write its Phred+33.
/// When `read_scale` or `reg` scales the lower-bin share above 1.0, the lower bins keep their relative shares and the
/// overflow scales their error probability (monotone, no shadowing of lower bins; byte-identical when scale == 1 and
/// `sub_len` is empty).
#[cfg(test)]
pub(super) fn apply(
    qb: &QualBins,
    (read_scale, reg, sub_len): (f64, Option<&[f64]>, &[f64]),
    seq: &mut [u8],
    qual: &mut [u8],
    rng: &mut Stream,
) {
    let mut per_buf = Vec::new();
    let per = (qb.2.iter().any(|&m| m > 1.0)
        && super::super::precomp::fill_periods_direct(seq, &mut per_buf))
    .then_some(per_buf.as_slice());
    let ctx = QualApplyCtx {
        read_scale,
        reg,
        per,
        sub_len,
    };
    apply_with_per(qb, &ctx, seq, qual, rng);
}

/// Same as [`apply`], reusing precomputed shortest-period mask `per` (`None` when no repeat or all
/// `qual_repeat_mult == 1.0`).
pub(super) fn apply_with_per(
    (bins, ramp, mult, _, _): &QualBins,
    ctx: &QualApplyCtx<'_>,
    seq: &mut [u8],
    qual: &mut [u8],
    rng: &mut Stream,
) {
    let (read_scale, reg, per, sub_len) = (ctx.read_scale, ctx.reg, ctx.per, ctx.sub_len);
    #[expect(
        clippy::cast_precision_loss,
        reason = "read positions are far below 2^53"
    )]
    let n = seq.len().saturating_sub(1).max(1) as f64;
    let rest: f64 = bins.iter().skip(1).map(|b| b.1).sum();
    let mut i = 0;
    while i < seq.len() {
        #[expect(
            clippy::cast_precision_loss,
            reason = "read positions are far below 2^53"
        )]
        let base_m = (1.0 + ramp * (i as f64 / n - 0.5))
            * [1.0, mult[0], mult[1], mult[2]][usize::from(per.map_or(0, |p| p[i]))
                .saturating_sub(1)
                .min(3)];
        let (m, err_ovf) = scale_mult(base_m, rest, read_scale, reg.map(|r| r[i]));
        let mut u = rng.unit_f64();
        let mut pick = bins[0];
        for &bin in &bins[1..] {
            if u < bin.1 * m {
                pick = bin;
                break;
            }
            u -= bin.1 * m;
        }
        let err = if err_ovf > 1.0 {
            (pick.2 * err_ovf).min(1.0)
        } else {
            pick.2
        };
        let did_sub = rng.unit_f64() < err;
        if did_sub {
            seq[i] = substitute(seq[i], rng);
        }
        qual[i] = pick.0 + 33;
        if did_sub && !sub_len.is_empty() {
            let extra = super::super::context::draw_len(sub_len, rng) - 1;
            let end = (i + 1 + extra).min(seq.len());
            for j in (i + 1)..end {
                seq[j] = substitute(seq[j], rng);
                qual[j] = pick.0 + 33;
            }
            i = end;
        } else {
            i += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn def(kv: &[(&str, &str)]) -> AdapterDef {
        let extra = kv
            .iter()
            .fold(String::new(), |s, (k, v)| s + &format!(", {k} = \"{v}\""));
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ read_len = \"60\", fragment_mean = \"150\", fragment_sd = \"20\"{extra} }}\n"
        ))
        .unwrap()
    }

    #[test]
    fn bins_errors_and_ramp() {
        let mut p = Vec::new();
        let b = qual_bins(
            &def(&[("qual_bins", "37:0.9:0.0,11:0.1:1.0"), ("qual_ramp", "1.5")]),
            &mut p,
        )
        .unwrap();
        assert!(p.is_empty(), "{p:?}");
        let (mut lo, mut hi, mut sub) = ([0_u32; 2], [0_u32; 2], 0);
        for s in 0..400 {
            let mut seq = vec![b'A'; 100];
            let mut q = vec![0; 100];
            apply(
                &b,
                (b.4, None, &[]),
                &mut seq,
                &mut q,
                &mut Stream::new(s, "q"),
            );
            for (i, (&base, &qq)) in seq.iter().zip(&q).enumerate() {
                assert!(qq == 37 + 33 || qq == 11 + 33);
                // error 1.0 at Q11, 0.0 at Q37: every substitution is a Q11 base and vice versa
                assert_eq!(base != b'A', qq == 11 + 33);
                sub += u32::from(base != b'A');
                let k = usize::from(i >= 50);
                if qq == 11 + 33 {
                    lo[k] += 1;
                } else {
                    hi[k] += 1;
                }
            }
        }
        // ramp 1.5: the low bin share goes from 0.1 x 0.25 to 0.1 x 1.75 along the read, mean 0.1
        let share = |k: usize| f64::from(lo[k]) / f64::from(lo[k] + hi[k]);
        assert!(
            share(0) < 0.07 && share(1) > 0.13,
            "{} {}",
            share(0),
            share(1)
        );
        assert!((f64::from(sub) / 40_000.0 - 0.1).abs() < 0.01, "{sub}");
    }

    #[test]
    fn bad_bins_are_problems() {
        for (kv, want) in [
            (vec![("qual_bins", "37:0.5:0.0")], "sum to 1"),
            (vec![("qual_bins", "37:1:0,x")], "entry"),
            (vec![("qual_bins", "70:1:0")], "entry"),
            (
                vec![("qual_bins", "37:1:0"), ("qual", "30")],
                "replaces qual",
            ),
            (
                vec![("qual_bins", "37:1:0"), ("error_rate", "0.001")],
                "replaces error_rate",
            ),
            (
                vec![("qual_bins", "37:0.4:0,11:0.6:0.1"), ("qual_ramp", "1.5")],
                "qual_ramp",
            ),
            (vec![("qual_ramp", "1")], "needs qual_bins"),
            (vec![("qual_repeat_mult", "1,1.5,1.4")], "needs qual_bins"),
            (vec![("qual_bins_scale", "true")], "needs qual_bins"),
            (
                vec![("qual_bins", "37:1:0"), ("qual_bins_scale", "yes")],
                "true or false",
            ),
            (
                vec![("qual_bins", "37:1:0"), ("qual_bins_scale", "true")],
                "needs read_rate_sd",
            ),
            (
                vec![("qual_bins", "37:1:0"), ("qual_repeat_mult", "1,5,1")],
                "three values",
            ),
            (
                vec![("qual_bins", "37:1:0"), ("qual_repeat_mult", "1,1.5")],
                "three values",
            ),
        ] {
            let mut p = Vec::new();
            let _ = qual_bins(&def(&kv), &mut p);
            assert!(p.iter().any(|m| m.contains(want)), "{kv:?}: {p:?}");
        }
        assert!(qual_bins(&def(&[]), &mut Vec::new()).is_none());
    }

    #[test]
    fn repeat_mult_lifts_low_bins_by_period() {
        assert_eq!(periods(b"ACGTCACACACACACATTGA")[3..6], [0, 2, 2]);
        assert_eq!(periods(b"TTCAGCAGCAGCAGTT")[2..5], [3, 3, 3]);
        let mut p = Vec::new();
        let b = qual_bins(
            &def(&[
                ("qual_bins", "37:0.9:0,11:0.1:0"),
                ("qual_repeat_mult", "1,3,1"),
            ]),
            &mut p,
        )
        .unwrap();
        assert!(p.is_empty(), "{p:?}");
        let read = [
            b"ACGTTGCAAGTCCATGAC".as_slice(),
            &b"CA".repeat(12),
            b"GGATCCTTGA",
            &b"CAG".repeat(8),
            b"TTGACA",
        ]
        .concat();
        let (p2, p3) = (18..42, 52..76);
        let (mut lo2, mut lo3) = (0, 0);
        for s in 0..600 {
            let (mut seq, mut q) = (read.clone(), vec![0; read.len()]);
            apply(
                &b,
                (b.4, None, &[]),
                &mut seq,
                &mut q,
                &mut Stream::new(s, "q"),
            );
            lo2 += q[p2.clone()]
                .iter()
                .map(|&x| usize::from(x == 11 + 33))
                .sum::<usize>();
            lo3 += q[p3.clone()]
                .iter()
                .map(|&x| usize::from(x == 11 + 33))
                .sum::<usize>();
        }
        // p2 runs keep the 0.1 low share, p3 runs triple it (24 bases x 600 reads each)
        assert!(
            (1200..1700).contains(&lo2) && (3900..4800).contains(&lo3),
            "{lo2} {lo3}"
        );
    }

    #[test]
    fn qual_bins_scales_per_read_region_and_sub_len_without_shadowing() {
        use crate::adapter::NativeBasic;
        let mk = |extra: &str| {
            let def = AdapterDef::from_toml(&format!(
                "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ read_len = \"150\", fragment_mean = \"350\", fragment_sd = \"50\", qual_bins = \"37:0.92:0.00014,25:0.05:0.0035,11:0.03:0.10\", qual_ramp = \"0.8\"{extra} }}\n"
            ))
            .unwrap();
            NativeBasic::from_def(&def).unwrap()
        };
        let plain = mk("");
        // Existing configs with qual_bins + read_rate_sd / region_rate_sd stay byte-identical without qual_bins_scale
        let uncoupled = mk(", read_rate_sd = \"0.6\", region_rate_sd = \"0.5\"");
        let off =
            mk(", qual_bins_scale = \"false\", read_rate_sd = \"0.6\", region_rate_sd = \"0.5\"");
        let od = mk(
            ", qual_bins_scale = \"true\", read_rate_sd = \"1.4\", read_rate_mix = \"0.05:8\", read_rate_max = \"20\", region_rate_sd = \"0.5\", sub_len = \"0.85,0.12,0.03\"",
        );
        let seq = b"ACGTTGCAAGTCCATGCTAGTCGA".repeat(7);
        let seq = &seq[..150];
        for s in 0..20 {
            let a = plain.record(s, seq, true, &mut Stream::new(s, "qb"));
            let u = uncoupled.record(s, seq, true, &mut Stream::new(s, "qb"));
            let f = off.record(s, seq, true, &mut Stream::new(s, "qb"));
            // note: uncoupled consumes 1 per_read RNG draw before with_errors, so compare uncoupled vs off
            assert_eq!((&u.seq, &u.qual), (&f.seq, &f.qual));
            assert_eq!(a.qual.len(), u.qual.len());
        }
        // Without read_rate_sd/mix, region_rate_sd alone with qual_bins_scale unset is bit-for-bit identical to plain
        let reg_only = mk(", region_rate_sd = \"0.8\"");
        for s in 0..20 {
            let a = plain.record(s, seq, true, &mut Stream::new(s, "qb"));
            let b = reg_only.record(s, seq, true, &mut Stream::new(s, "qb"));
            assert_eq!((a.seq, a.qual), (b.seq, b.qual));
        }
        // Overdispersed qual_bins raises per-read sub var/mean well above Poisson ~1 and creates adjacent bursts
        let stats = |a: &NativeBasic| {
            let (mut counts, mut adj) = (Vec::new(), 0usize);
            for s in 0..800 {
                let r = a.record(s, seq, true, &mut Stream::new(s, "qb"));
                let c = r.seq.iter().zip(seq).filter(|(x, y)| x != y).count();
                counts.push(f64::from(u32::try_from(c).unwrap()));
                adj += (1..seq.len())
                    .filter(|&i| r.seq[i] != seq[i] && r.seq[i - 1] != seq[i - 1])
                    .count();
            }
            let n = f64::from(u32::try_from(counts.len()).unwrap());
            let mean = counts.iter().sum::<f64>() / n;
            let var = counts.iter().map(|c| (c - mean).powi(2)).sum::<f64>() / n;
            (mean, var / mean.max(1e-9), adj)
        };
        let (m0, vm0, adj0) = stats(&plain);
        let (m1, vm1, adj1) = stats(&od);
        assert!(
            vm0 < 1.3 && vm1 > 2.5,
            "vm plain {vm0:.2} vs od {vm1:.2} (means {m0:.3}, {m1:.3})"
        );
        assert!(adj1 > adj0 * 5, "adj plain {adj0} vs od {adj1}");
    }

    #[test]
    fn qual_bins_extreme_scale_does_not_shadow_low_bins() {
        // Extreme scale (> 1/rest = 12.5) must never let Q25 shadow Q11
        let mut p = Vec::new();
        let mut b = qual_bins(
            &def(&[("qual_bins", "37:0.92:0.0,25:0.05:0.0,11:0.03:0.10")]),
            &mut p,
        )
        .unwrap();
        b.4 = 20.0;
        let (mut s2, mut q2) = (vec![b'A'; 4000], vec![0; 4000]);
        apply(
            &b,
            (b.4, None, &[]),
            &mut s2,
            &mut q2,
            &mut Stream::new(1, "ovf"),
        );
        let q11: usize = q2.iter().map(|&x| usize::from(x == 11 + 33)).sum();
        let subs: usize = s2.iter().map(|&x| usize::from(x != b'A')).sum();
        // Q11 share is 0.03/(0.05+0.03) = 37.5%, error rate 0.10 * 1.6 = 0.16 => ~240 subs
        assert!(
            (1300..1700).contains(&q11) && subs > 180,
            "q11={q11} subs={subs}"
        );
    }
}
