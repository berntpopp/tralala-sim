//! Methylation and somatic length distributions on the toy run (issue #33): truth.json carries
//! both per component, truth.vcf gets `METH`, a bad base length fails the run.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::{Value, json};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run into a temp dir, with copy 2's `lengths` line replaced by `copy2`.
fn run(tag: &str, copy2: &str) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-somatic-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("lengths = { aag = 18 }", copy2);
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

#[test]
fn somatic_components_and_methylation_reach_truth() {
    let (o, out) = run(
        "ok",
        "lengths = { aag = 18 }\n  methylation = 0.8\n  somatic = { segment = \"aag\", sd = 2.0, components = 5, shift = 1.0 }",
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let rows: Vec<Value> =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).unwrap()).unwrap();
    assert_eq!(rows.len(), 6, "copy 1 plus five somatic components");
    assert!(rows[0].get("methylation").is_none() && rows[0].get("somatic").is_none());
    let somatic = json!({"segment": "aag", "sd": 2.0, "components": 5, "shift": 1.0});
    for (k, r) in rows[1..].iter().enumerate() {
        assert_eq!(r["haplotype"], format!("TOY_STR.c2.{}", k + 1));
        assert_eq!(r["fraction"], 0.2);
        assert_eq!(r["methylation"], 0.8);
        assert_eq!(r["somatic"], somatic);
    }
    let vcf = fs::read_to_string(out.join("truth.vcf")).unwrap();
    assert!(vcf.contains("##FORMAT=<ID=METH,"));
    assert!(
        vcf.lines()
            .last()
            .unwrap()
            .contains("\tGT:AL:MC:REPCN:METH\t"),
        "{vcf}"
    );
    assert!(vcf.lines().last().unwrap().ends_with(":.,0.8"), "{vcf}");

    let (bad, _) = run(
        "nobase",
        "somatic = { segment = \"aag\", sd = 2.0, components = 5 }",
    );
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("base length"));
}

#[test]
fn many_somatic_components_share_one_haplotype_coverage() {
    // 200 components: each expects far less than one read; rounding each job up gave copy 2
    // hundreds of reads against copy 1's few dozen.
    let (o, out) = run(
        "share",
        "lengths = { aag = 18 }\n  somatic = { segment = \"aag\", sd = 2.0, components = 200, shift = 0.0 }",
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let manifest = fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv")).unwrap();
    let copy = |c: &str| {
        manifest
            .lines()
            .skip(1)
            .filter(|l| l.split('\t').nth(1).is_some_and(|h| h.starts_with(c)))
            .count()
    };
    let (c1, c2) = (copy("TOY_STR.c1."), copy("TOY_STR.c2."));
    assert!(
        c1 > 0 && c2 * 2 >= c1 && c2 <= c1 * 2,
        "copy 1 {c1} reads, copy 2 {c2}"
    );
}

fn verify_mm_ml_mn(header: &str, seq: &[u8]) -> (usize, f64) {
    let mut mm = None;
    let mut ml = None;
    let mut mn = None;
    for tok in header.split('\t').skip(1) {
        if let Some(v) = tok.strip_prefix("MM:Z:C+m?") {
            let body = v.strip_suffix(';').expect("MM semicolon");
            mm = Some(
                body.split(',')
                    .skip(1)
                    .map(|d| d.parse::<usize>().expect("delta"))
                    .collect::<Vec<_>>(),
            );
        } else if let Some(v) = tok.strip_prefix("ML:B:C") {
            ml = Some(
                v.split(',')
                    .skip(1)
                    .map(|p| p.parse::<u8>().expect("prob"))
                    .collect::<Vec<_>>(),
            );
        } else if let Some(v) = tok.strip_prefix("MN:i:") {
            mn = Some(v.parse::<usize>().expect("mn"));
        }
    }
    let (deltas, probs, mn) = (mm.expect("MM"), ml.expect("ML"), mn.expect("MN"));
    assert_eq!(mn, seq.len(), "MN:i must match SEQ.len()");
    assert_eq!(deltas.len(), probs.len(), "ML.len() must match MM sites");
    // Walk MM deltas on seq and assert every called site is a CG dinucleotide.
    let c_pos: Vec<usize> = seq
        .iter()
        .enumerate()
        .filter_map(|(i, b)| b.eq_ignore_ascii_case(&b'C').then_some(i))
        .collect();
    let expected_cpgs: Vec<usize> = seq
        .windows(2)
        .enumerate()
        .filter_map(|(i, w)| w.eq_ignore_ascii_case(b"CG").then_some(i))
        .collect();
    let mut cur = 0_usize;
    let mut called = Vec::with_capacity(deltas.len());
    for d in deltas {
        cur += d;
        called.push(c_pos[cur]);
        cur += 1;
    }
    assert_eq!(
        called, expected_cpgs,
        "MM deltas must visit every post-error CG"
    );
    let sum: f64 = probs.iter().map(|&p| f64::from(p) / 255.0).sum();
    (probs.len(), sum)
}

fn run_meth_toy(tag: &str, threads: u32) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-meth-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace("threads = 1", &format!("threads = {threads}"))
        .replace("coverage = 10.0", "coverage = 40.0")
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace(
            "lengths = { aag = 8 }",
            "lengths = { aag = 8 }\n  methylation = 0.05",
        )
        .replace(
            "lengths = { aag = 18 }",
            "lengths = { aag = 18 }\n  methylation = 0.90",
        );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

#[test]
fn methylation_stamps_valid_mm_ml_mn_and_is_thread_invariant() {
    let (out1, out8) = (run_meth_toy("t1", 1), run_meth_toy("t8", 8));
    let fq1 = fs::read(out1.join("reads/L0.native_basic.R1.fastq")).unwrap();
    let fq8 = fs::read(out8.join("reads/L0.native_basic.R1.fastq")).unwrap();
    assert_eq!(
        fq1, fq8,
        "-t 1 vs -t 8 methylated FASTQ must be byte-identical"
    );

    let text = String::from_utf8(fq1).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let (mut c1_n, mut c1_s, mut c2_n, mut c2_s) = (0_u32, 0.0, 0_u32, 0.0);
    for rec in lines.as_chunks::<4>().0 {
        let (n, s) = verify_mm_ml_mn(rec[0], rec[1].as_bytes());
        let n = u32::try_from(n).unwrap();
        if rec[0].contains(".c1.") {
            (c1_n, c1_s) = (c1_n + n, c1_s + s);
        } else if rec[0].contains(".c2.") {
            (c2_n, c2_s) = (c2_n + n, c2_s + s);
        }
    }
    assert!(c1_n > 20 && c2_n > 20, "need CpG sites: {c1_n} {c2_n}");
    let (m1, m2) = (c1_s / f64::from(c1_n), c2_s / f64::from(c2_n));
    assert!(m1 <= 0.20, "c1 mean {m1}");
    assert!(m2 >= 0.75, "c2 mean {m2}");

    // Non-methylated run emits zero MM/ML/MN tags.
    let (o_plain, out_plain) = run("nometh", "lengths = { aag = 18 }");
    assert!(o_plain.status.success());
    let plain_fq = fs::read_to_string(out_plain.join("reads/L0.native_basic.R1.fastq")).unwrap();
    assert!(
        !plain_fq.contains("MM:Z:") && !plain_fq.contains("ML:B:") && !plain_fq.contains("MN:i:")
    );
    let _ = fs::remove_dir_all(out1.parent().unwrap());
    let _ = fs::remove_dir_all(out8.parent().unwrap());
    let _ = fs::remove_dir_all(out_plain.parent().unwrap());
}

fn sha256_file(path: &Path) -> String {
    tralala_core::fingerprint::sha256_hex(&fs::read(path).unwrap())
}

fn to_f64(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap())
}

fn sample_skewness(vals: &[f64]) -> f64 {
    let n = to_f64(vals.len());
    let mean = vals.iter().sum::<f64>() / n;
    let m2 = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
    let m3 = vals.iter().map(|v| (v - mean).powi(3)).sum::<f64>() / n;
    m3 / m2.powf(1.5)
}

fn run_toy_threads(tag: &str, threads: u32, copy2: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("tralala-somatic-det-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace("threads = 1", &format!("threads = {threads}"))
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("lengths = { aag = 18 }", copy2);
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

#[test]
fn skewed_somatic_produces_right_expansion_tail_and_validates() {
    let (o, out) = run(
        "skew",
        "lengths = { aag = 40 }\n  somatic = { segment = \"aag\", sd = 1.0, components = 200, shift = 0.0, skew = 12.0 }",
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let rows: Vec<Value> =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).unwrap()).unwrap();
    let lens: Vec<f64> = rows[1..]
        .iter()
        .map(|r| f64::from(u32::try_from(r["segments"][0]["units"].as_u64().unwrap()).unwrap()))
        .collect();
    assert_eq!(lens.len(), 200);
    let mean = lens.iter().sum::<f64>() / to_f64(lens.len());
    let max = lens.iter().copied().fold(0.0_f64, f64::max);
    let min = lens.iter().copied().fold(f64::INFINITY, f64::min);
    let skew = sample_skewness(&lens);
    assert!(mean > 48.0, "expected right-shifted mean > 48, got {mean}");
    assert!(
        max - 40.0 > (40.0 - min) * 3.0,
        "expected heavy right tail: min={min}, max={max}"
    );
    assert!(skew > 0.8, "expected positive skewness > 0.8, got {skew}");
    assert_eq!(rows[1]["somatic"]["skew"], 12.0);
    assert!(rows[1]["somatic"].get("interruption_attenuation").is_none());

    for (tag, bad) in [
        (
            "negskew",
            "lengths = { aag = 18 }\n  somatic = { segment = \"aag\", sd = 1.0, components = 5, skew = -1.0 }",
        ),
        (
            "badatt",
            "lengths = { aag = 18 }\n  somatic = { segment = \"aag\", sd = 1.0, components = 5, skew = 5.0, interruption_attenuation = 1.5 }",
        ),
    ] {
        let (res, dir) = run(tag, bad);
        assert!(!res.status.success(), "{tag} must fail");
        let _ = fs::remove_dir_all(dir.parent().unwrap());
    }
    let _ = fs::remove_dir_all(out.parent().unwrap());
}

#[test]
fn skewed_somatic_is_thread_invariant_and_omitted_is_bit_identical() {
    let skew_spec = "lengths = { aag = 25 }\n  somatic = { segment = \"aag\", sd = 1.0, components = 20, skew = 8.0 }";
    let (out1, out8) = (
        run_toy_threads("t1", 1, skew_spec),
        run_toy_threads("t8", 8, skew_spec),
    );
    let files = [
        "truth.json",
        "truth.vcf",
        "reads/L0.native_basic.R1.fastq",
        "reads/L0.native_basic.manifest.tsv",
    ];
    for rel in files {
        assert_eq!(sha256_file(&out1.join(rel)), sha256_file(&out8.join(rel)));
    }

    // Omitting skew/interruption_attenuation vs explicit 0.0 is 100% SHA-256 bit-identical.
    let v080 = run_toy_threads(
        "v080",
        1,
        "lengths = { aag = 18 }\n  somatic = { segment = \"aag\", sd = 2.0, components = 5, shift = 1.0 }",
    );
    let zero = run_toy_threads(
        "zero",
        1,
        "lengths = { aag = 18 }\n  somatic = { segment = \"aag\", sd = 2.0, components = 5, shift = 1.0, skew = 0.0, interruption_attenuation = 0.0 }",
    );
    for rel in files {
        assert_eq!(sha256_file(&v080.join(rel)), sha256_file(&zero.join(rel)));
    }
    let fp = |p: &Path| -> Value {
        serde_json::from_str::<Value>(&fs::read_to_string(p.join("provenance.json")).unwrap())
            .unwrap()["fingerprint"]
            .clone()
    };
    assert_eq!(fp(&v080), fp(&zero));
    assert_ne!(fp(&out1), fp(&v080));

    for d in [out1, out8, v080, zero] {
        let _ = fs::remove_dir_all(d.parent().unwrap());
    }
}

fn mean_somatic_units(pack_rel: &str, class: Option<&str>, seg: &str, base: u32, att: f64) -> f64 {
    use std::collections::BTreeMap;
    use tralala_core::config::{HaplotypeSpec, Sample, Somatic};
    use tralala_core::pack::Pack;
    use tralala_core::sample::resolve;

    let pack: Pack =
        serde_json::from_str(&fs::read_to_string(root().join(pack_rel)).unwrap()).unwrap();
    let sample = Sample {
        build: "hg38".into(),
        sex: "XX".into(),
        name: None,
    };
    let spec = HaplotypeSpec {
        copy: 1,
        class: class.map(str::to_owned),
        lengths: [(seg.into(), base)].into(),
        chain: BTreeMap::new(),
        variants: Vec::new(),
        fraction: 1.0,
        methylation: None,
        somatic: Some(Somatic {
            segment: seg.into(),
            sd: 0.5,
            components: 200,
            shift: 0.0,
            skew: 20.0,
            interruption_attenuation: att,
        }),
        flank_deletion: None,
    };
    let haps = resolve(&pack, &sample, &[spec], 42).expect("resolve");
    let c1: Vec<f64> = haps
        .iter()
        .filter(|h| h.copy == 1)
        .map(|h| to_f64(h.segments.iter().find(|s| s.id == seg).unwrap().units.len()))
        .collect();
    c1.iter().sum::<f64>() / to_f64(c1.len())
}

#[test]
fn interruptions_attenuate_somatic_skew_across_pack_structures() {
    // 1. Sibling repeat segments (FXS_FMR1): 2 AGG (hprc_10A10A9) < 1 AGG (hprc_10A9) < unattenuated.
    let pure_mean = mean_somatic_units(
        "packs/FXS_FMR1/pack.json",
        Some("hprc_10A9"),
        "body3",
        50,
        0.0,
    );
    let one_agg = mean_somatic_units(
        "packs/FXS_FMR1/pack.json",
        Some("hprc_10A9"),
        "body3",
        50,
        0.6,
    );
    let two_agg = mean_somatic_units(
        "packs/FXS_FMR1/pack.json",
        Some("hprc_10A10A9"),
        "body5",
        50,
        0.6,
    );
    assert!(
        pure_mean > one_agg + 5.0 && one_agg > two_agg + 2.0,
        "expected pure ({pure_mean}) > 1-AGG ({one_agg}) > 2-AGG ({two_agg})"
    );

    // 2. Adjacent fixed interruption (HD_HTT): loss_of_interruption (no CAA) > default (with CAA).
    let htt_int = mean_somatic_units("packs/HD_HTT/pack.json", None, "cag", 40, 0.5);
    let htt_loi = mean_somatic_units(
        "packs/HD_HTT/pack.json",
        Some("loss_of_interruption"),
        "cag",
        40,
        0.5,
    );
    assert!(
        htt_loi > htt_int + 1.5,
        "expected HTT LOI ({htt_loi}) > interrupted ({htt_int})"
    );

    // 3. Within-segment Markov chain interruption (SCA1_ATXN1): pure > default (ATG-interrupted).
    let sca1_pure = mean_somatic_units("packs/SCA1_ATXN1/pack.json", Some("pure"), "body", 45, 0.5);
    let sca1_int = mean_somatic_units("packs/SCA1_ATXN1/pack.json", None, "body", 45, 0.5);
    assert!(
        sca1_pure > sca1_int + 5.0,
        "expected SCA1 pure ({sca1_pure}) > ATG-interrupted ({sca1_int})"
    );
}
