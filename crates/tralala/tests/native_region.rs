//! End-to-end thread-count determinism for `region_rate_sd` and the opt-in repeat realism params.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn run_with_threads(tag: &str, threads: u32, adapters: &Path) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-regdet-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("threads = 1", &format!("threads = {threads}"))
        .replace("coverage = 10.0", "coverage = 30.0")
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_reg\"]",
        );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args([
            "simulate",
            "--adapters",
            adapters.to_str().unwrap(),
            dir.join("run.toml").to_str().unwrap(),
        ])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

#[test]
fn region_rate_sd_and_repeat_params_are_byte_identical_across_threads() {
    let adir = std::env::temp_dir().join(format!("tralala-regdet-ad-{}", std::process::id()));
    let _ = fs::remove_dir_all(&adir);
    fs::create_dir_all(&adir).unwrap();
    fs::write(
        adir.join("native_reg.toml"),
        r#"id = "native_reg"
platform = "ont"
kind = "native"
params = { read_len = "1200", read_len_sd = "200", error_rate = "0.005", ins_rate = "0.002", del_rate = "0.002", homopolymer_del_rate = "0.004,0.01", homopolymer_min = "2", repeat_hp_min = "5", repeat_del_rate = "0.01", repeat_ins_rate = "0.01", repeat_indel_scale = "run", repeat_slip_2 = "0.02", repeat_gain_2 = "0.02", repeat_slip_3 = "0.01", repeat_gain_3 = "0.01", repeat_slip_scale = "unit", repeat_slip_geom = "0.17", repeat_slip_locus_sd = "0.85", repeat_slip_bias_sd = "0.8", region_rate_sd = "0.45", qual = "20" }
"#,
    )
    .unwrap();
    let t1 = run_with_threads("t1", 1, &adir);
    let t4 = run_with_threads("t4", 4, &adir);
    for rel in [
        "reads/L0.native_reg.R1.fastq",
        "reads/L0.native_reg.manifest.tsv",
    ] {
        let a = fs::read(t1.join(rel)).unwrap();
        let b = fs::read(t4.join(rel)).unwrap();
        assert!(!a.is_empty(), "{rel} must not be empty");
        assert_eq!(a, b, "{rel} differs between --threads 1 and --threads 4");
    }
}
