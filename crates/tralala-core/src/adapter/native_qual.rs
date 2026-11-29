//! Binned base qualities (`qual_bins`, `qual_ramp`): Illumina `NovaSeq` writes 4 quality values and its substitutions sit
//! almost all on the low bin. Real HG002 `NovaSeq` PCR-free flanks at GIAB-masked positions: Q11 holds 2.8 % of bases
//! and 89 % of mismatches (error 0.10), Q25 4.9 % (0.0035), Q37 92 % (0.00014); mismatches rise 4x from the first to
//! the last tenth of the read (0.0014 to 0.0054). A flat `qual` with `error_rate` gives neither.

use super::{AdapterDef, param, substitute};
use crate::rng::Stream;

/// `(phred, share, error)` bins, the first the high-quality one, and the ramp along the read.
pub(crate) type QualBins = (Vec<(u8, f64, f64)>, f64);

/// `qual_bins = "37:0.92:0.00014,25:0.049:0.0035,11:0.029:0.1"` (Phred 2-60 : share : substitution probability, shares
/// summing to 1, the first bin taking what the ramp leaves) and `qual_ramp` (in [0, 2): the shares of every bin after the
/// first scale by `1 + ramp (x - 0.5)` at read fraction x). Replaces `qual` and `error_rate`, so both must be unset.
pub(super) fn qual_bins(def: &AdapterDef, p: &mut Vec<String>) -> Option<QualBins> {
    let ramp: Option<f64> = param(def, "qual_ramp", p);
    let Some(text) = def.params.get("qual_bins") else {
        if ramp.is_some() {
            p.push("param qual_ramp needs qual_bins".into());
        }
        return None;
    };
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
    if !(0.0..2.0).contains(&ramp) || rest * (1.0 + ramp / 2.0) > 1.0 {
        p.push("param qual_ramp must be in [0, 2) and leave the first qual_bins share >= 0 at the read end".into());
    }
    for k in ["qual", "error_rate"] {
        if def.params.contains_key(k) {
            p.push(format!("param qual_bins replaces {k}: unset it"));
        }
    }
    Some((bins, ramp))
}

/// Draw each base's bin (two draws: bin, then substitution), substitute with the bin's error and write its Phred+33.
pub(super) fn apply((bins, ramp): &QualBins, seq: &mut [u8], qual: &mut [u8], rng: &mut Stream) {
    #[expect(
        clippy::cast_precision_loss,
        reason = "read positions are far below 2^53"
    )]
    let n = seq.len().saturating_sub(1).max(1) as f64;
    for (i, (b, q)) in seq.iter_mut().zip(qual.iter_mut()).enumerate() {
        #[expect(
            clippy::cast_precision_loss,
            reason = "read positions are far below 2^53"
        )]
        let m = 1.0 + ramp * (i as f64 / n - 0.5);
        let mut u = rng.unit_f64();
        let mut pick = bins[0];
        for &bin in &bins[1..] {
            if u < bin.1 * m {
                pick = bin;
                break;
            }
            u -= bin.1 * m;
        }
        if rng.unit_f64() < pick.2 {
            *b = substitute(*b, rng);
        }
        *q = pick.0 + 33;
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
            apply(&b, &mut seq, &mut q, &mut Stream::new(s, "q"));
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
        ] {
            let mut p = Vec::new();
            let _ = qual_bins(&def(&kv), &mut p);
            assert!(p.iter().any(|m| m.contains(want)), "{kv:?}: {p:?}");
        }
        assert!(qual_bins(&def(&[]), &mut Vec::new()).is_none());
    }
}
