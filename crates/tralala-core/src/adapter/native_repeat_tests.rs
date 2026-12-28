//! Native adapter unit tests: `repeat_hp_min` and `repeat_indel_scale` (opt-in in-repeat indel rates).
use super::*;
use sha2::{Digest, Sha256};

fn def(extra: &str) -> AdapterDef {
    AdapterDef::from_toml(&format!(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
    ))
    .unwrap()
}

fn mk(extra: &str) -> NativeBasic {
    NativeBasic::from_def(&def(extra)).unwrap()
}

/// Deletions summed over `n` seeds.
fn dels(a: &NativeBasic, seq: &[u8], n: u64) -> usize {
    (0..n)
        .map(|s| seq.len() - a.with_errors(seq, &mut Stream::new(s, "rep")).len())
        .sum()
}

const COMMON: &str = ", error_rate = \"0.01\", ins_rate = \"0.005\", del_rate = \"0.01\", homopolymer_del_rate = \"0.02,0.05\", homopolymer_min = \"2\", homopolymer_ins_rate = \"0.001,0.002\", repeat_del_rate = \"0.003\", repeat_ins_rate = \"0.002\", repeat_slip_2 = \"0.1\", repeat_gain_2 = \"0.1\"";

fn seq() -> Vec<u8> {
    [
        b"ACGTTGCAAGT".as_slice(),
        &b"CA".repeat(14),
        b"TGACGATTAG",
        &b"AAAT".repeat(10),
        b"CCGGTTAA",
        &b"CAG".repeat(12),
        b"GATC",
    ]
    .concat()
}

#[test]
fn unset_params_keep_the_main_output() {
    // digest of 200 reads from the code before these params existed (bcea452); blessed by hand, not by TRALALA_BLESS
    let (a, s) = (mk(COMMON), seq());
    let mut h = Sha256::new();
    for k in 0..200 {
        h.update(a.with_errors(&s, &mut Stream::new(k, "id")));
        h.update(b"\n");
    }
    let got = h
        .finalize()
        .iter()
        .fold(String::new(), |s, b| s + &format!("{b:02x}"));
    assert_eq!(
        got,
        "b08f67d85f63f6c835fb1cfa68c70642a47873d83999b116386eebf335f6cb28"
    );
}

/// Digest of per-read multipliers (`read_rate_sd` / `read_rate_mix`), per-unit slips with `repeat_slip_multi` and
/// `repeat_slip_locus_sd`, and `slip_read` on bases + qualities: paths the digest above does not reach.
fn wide_digest() -> String {
    let wide = mk(&format!(
        "{COMMON}, repeat_slip_scale = \"unit\", repeat_slip_units_max = \"22\", repeat_slip_multi = \"0.15\", \
         repeat_slip_locus_sd = \"0.5\", read_rate_sd = \"1.2\", read_rate_mix = \"0.05:6\""
    ));
    let params: std::collections::BTreeMap<String, String> = [
        ("repeat_slip_2", "0.1"),
        ("repeat_gain_2", "0.08"),
        ("repeat_slip_3", "0.05"),
        ("repeat_slip_scale", "unit"),
        ("repeat_slip_multi", "0.2"),
        ("repeat_slip_locus_sd", "0.5"),
    ]
    .iter()
    .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
    .collect();
    let model = slip_model(&params).unwrap();
    let s = seq();
    let qual: Vec<u8> = (0..s.len())
        .map(|i| b'!' + u8::try_from(i % 90).unwrap())
        .collect();
    let mut h = Sha256::new();
    for k in 0..200 {
        let mut rng = Stream::new(k, "wide");
        let one = wide.per_read(&mut rng);
        h.update(wide.with_errors_scaled(&s, one, &mut rng).0);
        let (b, q) = slip_read(&s, &qual, &model, &mut Stream::new(k, "slip"));
        h.update(&b);
        h.update(&q);
        h.update(b"\n");
    }
    h.finalize()
        .iter()
        .fold(String::new(), |s, b| s + &format!("{b:02x}"))
}

#[test]
fn unset_params_keep_the_main_output_on_wide_paths() {
    // pinned by hand: bcea452 (before #294 / #295 / #297) gives this same value; re-pin only for a stated OUTPUT-CHANGING reason
    assert_eq!(
        wide_digest(),
        "f1a831fb64828927d7c5d7fdb769632f7a99b0e8e6272fb57e2ea4fc50609033"
    );
}

#[test]
fn neutral_values_are_byte_identical_to_unset() {
    // with homopolymer_min 3 a repeat_hp_min of 3 masks the same bases; base is the default scale
    let c = COMMON.replace("homopolymer_min = \"2\"", "homopolymer_min = \"3\"");
    let (base, s) = (mk(&c), seq());
    for extra in [
        ", repeat_hp_min = \"3\"",
        ", repeat_indel_scale = \"base\"",
        ", repeat_slip_geom = \"0\"",
        ", repeat_slip_bias_sd = \"0\"",
        ", region_rate_sd = \"0\"",
        ", repeat_hp_min = \"3\", repeat_indel_scale = \"base\", repeat_slip_geom = \"0\", repeat_slip_bias_sd = \"0\", region_rate_sd = \"0\"",
    ] {
        let alt = mk(&format!("{c}{extra}"));
        for k in 0..50 {
            assert_eq!(
                base.with_errors(&s, &mut Stream::new(k, "id")),
                alt.with_errors(&s, &mut Stream::new(k, "id")),
                "{extra} seed {k}"
            );
        }
    }
}

#[test]
fn bad_values_and_missing_prerequisites_are_errors() {
    let hp = ", del_rate = \"0.01\", homopolymer_del_rate = \"0.05\"";
    let rep = ", repeat_del_rate = \"0.01\"";
    for (extra, msg) in [
        (
            format!("{hp}{rep}, repeat_hp_min = \"1\""),
            "repeat_hp_min must be >= 2",
        ),
        (
            format!("{hp}, repeat_hp_min = \"5\""),
            "repeat_hp_min needs",
        ),
        (
            format!(", del_rate = \"0.01\"{rep}, repeat_hp_min = \"5\""),
            "repeat_hp_min needs",
        ),
        (
            ", del_rate = \"0.01\", repeat_indel_scale = \"run\"".into(),
            "repeat_indel_scale needs",
        ),
        (
            format!(", del_rate = \"0.01\"{rep}, repeat_indel_scale = \"unit\""),
            "must be base or run",
        ),
    ] {
        let err = NativeBasic::from_def(&def(&extra)).unwrap_err().to_string();
        assert!(err.contains(msg), "{extra}: {err}");
    }
}

#[test]
fn repeat_hp_min_keeps_the_repeat_rate_on_short_runs_inside_repeats() {
    // (AAAT)12 holds 3-bp AAA runs; the GACG flanks hold no homopolymer
    let s = [b"GACG".as_slice(), &b"AAAT".repeat(12), b"GACG"].concat();
    let c = ", del_rate = \"0.001\", homopolymer_del_rate = \"0.5\", homopolymer_min = \"2\", repeat_del_rate = \"0\"";
    let (old, new) = (mk(c), mk(&format!("{c}, repeat_hp_min = \"5\"")));
    let (od, nd) = (dels(&old, &s, 50), dels(&new, &s, 50));
    assert!(
        od > 700 && nd < 5,
        "AAA inside the repeat: {od} without, {nd} with"
    );
    // a flank AAA and a 5-bp run inside a repeat keep the homopolymer rate
    assert!(dels(&new, b"ACGTAAACGT", 50) > 40);
    let long = [b"ACGT".as_slice(), &b"AAAAAC".repeat(4), b"TGCA"].concat();
    assert!(dels(&new, &long, 50) > 300);
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "deletion counts << 2^52")]
fn repeat_indel_scale_run_divides_the_rate_by_the_run_length() {
    let short = [b"GACG".as_slice(), &b"CAG".repeat(6), b"TGAC"].concat(); // 18 bp repeat
    let long = [b"GACG".as_slice(), &b"CAG".repeat(30), b"TGAC"].concat(); // 90 bp repeat
    let c = ", del_rate = \"0.0001\", repeat_del_rate = \"0.2\"";
    let (base, run) = (mk(c), mk(&format!("{c}, repeat_indel_scale = \"run\"")));
    let (ds, dl) = (dels(&run, &short, 800), dels(&run, &long, 800));
    assert!(
        (110..=230).contains(&ds) && (110..=230).contains(&dl),
        "about 0.2 per run at 18 bp ({ds}) and 90 bp ({dl}) over 800 reads"
    );
    let ratio = dels(&base, &long, 800) as f64 / dl as f64;
    assert!(
        (50.0..=130.0).contains(&ratio),
        "per base / per run {ratio}, about 90"
    );
}

#[test]
fn repeat_slip_geom_produces_multi_unit_tail_and_validates() {
    let s = [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(15), b"TGACGATTAG"].concat();
    let g = mk(", repeat_slip_2 = \"0.5\", repeat_gain_2 = \"0.5\", repeat_slip_geom = \"0.3\"");
    let mut counts = [0usize; 4]; // 1, 2, 3, 4+ units
    for seed in 0..2000 {
        let out = g.with_errors(&s, &mut Stream::new(seed, "geom"));
        let diff = out.len().abs_diff(s.len());
        assert_eq!(diff % 2, 0);
        let u = diff.div_euclid(2);
        assert!((1..=14).contains(&u), "seed {seed}: {u} units");
        counts[(u - 1).min(3)] += 1;
    }
    assert!(
        counts[0] > 1250 && counts[1] > 320 && counts[2] > 90 && counts[3] > 30,
        "expected geometric tail 1/2/3/4+u: {counts:?}"
    );
    for extra in [
        ", repeat_slip_2 = \"0.1\", repeat_slip_geom = \"1\"",
        ", repeat_slip_2 = \"0.1\", repeat_slip_multi = \"0.2\", repeat_slip_geom = \"0.3\"",
        ", repeat_slip_geom = \"0.3\"",
    ] {
        assert!(NativeBasic::from_def(&def(extra)).is_err(), "{extra}");
    }
}

#[test]
fn repeat_slip_bias_sd_tilts_direction_and_preserves_total() {
    let adapter =
        mk(", repeat_slip_2 = \"0.3\", repeat_gain_2 = \"0.3\", repeat_slip_bias_sd = \"1.2\"");
    let model = adapter.repeat_rates.3.unwrap();
    let mut ratios = Vec::new();
    for idx in 0u8..20 {
        let hi = usize::from(idx.div_euclid(4) % 4);
        let lo = usize::from(idx % 4);
        let left = [b"ACGT"[lo], b"TGCA"[hi], b'G', b'T', b'A', b'C', b'G', b'A'];
        let right = [b'T', b'C', b"GTAC"[lo], b'A', b'G', b'T', b'C', b"CATG"[hi]];
        let template = [left.as_slice(), &b"CA".repeat(12), right.as_slice()].concat();
        let (pl, pg) = context::run_probs(&model, &template, 8, 32, 2);
        assert!(
            ((pl + pg) - 0.6).abs() < 1e-12,
            "total rate preserved: {pl} + {pg}"
        );
        ratios.push(pl / (pl + pg));
    }
    let min_r = ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let max_r = ratios.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(
        min_r < 0.25 && max_r > 0.75,
        "expected tilted loci: {min_r}..{max_r}"
    );
    assert!(NativeBasic::from_def(&def(", repeat_slip_bias_sd = \"0.5\"")).is_err());
    // one-sided rates: the bias has nothing to tilt
    for one in [
        ", repeat_slip_2 = \"0.1\"",
        ", repeat_gain_2 = \"0.1\"",
        ", repeat_slip_2 = \"0.1\", repeat_gain_3 = \"0.1\"",
    ] {
        assert!(
            NativeBasic::from_def(&def(&format!("{one}, repeat_slip_bias_sd = \"0.5\""))).is_err(),
            "{one}"
        );
        assert!(
            NativeBasic::from_def(&def(&format!("{one}, repeat_slip_bias_sd = \"0\""))).is_ok(),
            "{one}"
        );
    }
}

#[test]
fn region_rate_sd_is_strand_symmetric_offset_invariant_and_unbiased_on_repeats() {
    let mut rng = Stream::new(42, "reg");
    let s: Vec<u8> = (0..6000)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect();
    let rc: Vec<u8> = s
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let m_fwd = context::region_mults(&s, 0.4);
    let mut m_rev = context::region_mults(&rc, 0.4);
    m_rev.reverse();
    assert_eq!(
        m_fwd, m_rev,
        "strand-symmetric canonical anchor multipliers"
    );
    let sub = context::region_mults(&s[1000..5000], 0.4);
    let same = m_fwd[2000..4000]
        .iter()
        .zip(&sub[1000..3000])
        .filter(|(a, b)| a.to_bits() == b.to_bits())
        .count();
    assert_eq!(same, 2000, "interior overlap must be offset-invariant");
    let poly = [
        s[..2000].to_vec(),
        b"A".repeat(400),
        b"AT".repeat(200),
        s[2000..].to_vec(),
    ]
    .concat();
    let mp = context::region_mults(&poly, 0.4);
    let mean = mp.iter().sum::<f64>() / f64::from(u32::try_from(mp.len()).unwrap());
    assert!(
        (0.80..1.25).contains(&mean),
        "unbiased mean on poly-A/AT: {mean}"
    );
    assert!(mp[2050..2750].iter().all(|&x| (x - mp[2050]).abs() < 1e-12));
    assert!(NativeBasic::from_def(&def(", region_rate_sd = \"2.5\"")).is_err());
}

#[test]
fn simulate_templates_single_end_truncation_updates_origins_without_stall() {
    let a = NativeBasic::from_def(
        &AdapterDef::from_toml(
            "id = \"n\"\nplatform = \"pacbio\"\nkind = \"native\"\nparams = { read_len = \"100\", read_len_sd = \"10\" }\n",
        )
        .unwrap(),
    )
    .unwrap();
    let tpl = b"ACGTTGCAAGTCCGATTACG".repeat(10); // 200 bp > read_len 100
    let tpls = vec![tpl.as_slice(); 20];
    let sim = a
        .simulate_templates(&TemplateJob {
            record: "h",
            templates: &tpls,
            seed: 7,
            threads: 1,
        })
        .unwrap();
    let (mut saw_plus, mut saw_minus) = (false, false);
    for (rec, orig) in sim.reads.r1.iter().zip(&sim.reads.origins) {
        assert_eq!(rec.seq.len(), 100);
        match orig.unwrap() {
            (0, 100, '+') => saw_plus = true,
            (100, 200, '-') => saw_minus = true,
            other => panic!("wrong truncated single-end origin: {other:?}"),
        }
    }
    assert!(saw_plus && saw_minus);
}

#[test]
fn slip_model_rejects_typos_and_unsupported_keys() {
    use std::collections::BTreeMap;
    for key in ["repeat_slip_4", "repeat_slip_read_weight", "repeat_gain_5"] {
        let p = BTreeMap::from([
            ("repeat_slip_2".into(), "0.02".into()),
            (key.into(), "0.01".into()),
        ]);
        assert!(slip_model(&p).is_err(), "must reject {key}");
    }
}

#[test]
fn zero_flank_del_or_ins_still_applies_repeat_and_hp_indels() {
    let flank = b"ACGTTGCAAGTCCGATTACG".repeat(10);
    let rep = [flank.clone(), b"CAG".repeat(40)].concat();
    let del_rep =
        NativeBasic::from_def(&def(", del_rate = \"0\", repeat_del_rate = \"0.2\"")).unwrap();
    assert!(
        (0..20).any(|s| del_rep.with_errors(&rep, &mut Stream::new(s, "d")).len() < rep.len()),
        "repeat_del_rate must work when del_rate == 0"
    );
    let ins_rep =
        NativeBasic::from_def(&def(", ins_rate = \"0\", repeat_ins_rate = \"0.2\"")).unwrap();
    assert!(
        (0..20).any(|s| ins_rep.with_errors(&rep, &mut Stream::new(s, "i")).len() > rep.len()),
        "repeat_ins_rate must work when ins_rate == 0"
    );
    let hp_seq = [b"ACGTTGCAAGT".as_slice(), b"CCCCCCCC", b"TGACGATTAG"].concat();
    let del_hp =
        NativeBasic::from_def(&def(", del_rate = \"0\", homopolymer_del_rate = \"0.5\"")).unwrap();
    assert!(
        (0..20).any(|s| del_hp.with_errors(&hp_seq, &mut Stream::new(s, "h")).len() < hp_seq.len()),
        "homopolymer_del_rate must work when del_rate == 0"
    );
}

#[test]
fn name_origin_one_based_start_plus_len_converts_before_adding() {
    let spec = super::super::OriginSpec {
        kind: "name_regex".into(),
        regex: Some("r:{start}:{len}:{strand}".into()),
        coord_base: 1,
        descending_is_reverse: false,
    };
    assert_eq!(spec.name_origin("r:10:100:+"), Ok(Some((9, 109, '+'))));
    assert_eq!(spec.name_origin("r:0:100:+"), Ok(None));
}
