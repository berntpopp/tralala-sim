//! Probe-based hybrid capture (issue #64) on the toy run with a synthetic toy BED.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run (`native_basic`, 200x, `flank_bp` 1500: the 5' flank is chrT [500, 2000) at hap
/// [0, 1500), the repeat starts at hap 1500) with `bed` as the probe BED and `lib` appended.
fn run(tag: &str, bed: &str, lib: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-cap-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    // The BED path is in the config (and the fingerprint): same content, same path.
    let mut h = std::hash::DefaultHasher::new();
    std::hash::Hash::hash(bed, &mut h);
    let bed_path = std::env::temp_dir().join(format!(
        "tralala-cap-{}-{:x}.bed",
        std::process::id(),
        std::hash::Hasher::finish(&h)
    ));
    fs::write(&bed_path, bed).unwrap();
    let lib = lib.replace("BED", &bed_path.display().to_string());
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("threads = 1", &format!("threads = {threads}"))
        .replace("flank_bp = 300", "flank_bp = 1500")
        .replace("coverage = 10.0", "coverage = 200.0")
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_basic\"]",
        )
        + &lib;
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["simulate", &dir.join("run.toml").display().to_string()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, bed: &str, lib: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, bed, lib, threads);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn err(tag: &str, bed: &str, lib: &str) -> String {
    let (o, _) = run(tag, bed, lib, 1);
    assert!(!o.status.success(), "{tag}: run should fail");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// `(hap:orig_name, hap_start, hap_end)` of every read.
fn rows(out: &Path) -> Vec<(String, u64, u64)> {
    fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                format!("{}:{}", f[1], f[2]),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            )
        })
        .collect()
}

const PROBES: &str = "probes = { bed = \"BED\", off_target = 0.2 }\n";

#[test]
fn on_target_reads_all_kept_off_target_thinned() {
    // A 120 bp probe at hap [100, 220) of the 5' flank.
    let bed = "track name=toy\nchrT\t600\t720\tp1\n";
    let plain = rows(&ok("plain", bed, "", 1));
    let cap = rows(&ok("cap", bed, PROBES, 1));
    let kept: BTreeSet<&str> = cap.iter().map(|r| r.0.as_str()).collect();
    let on = |&&(_, s, e): &&(String, u64, u64)| e.min(220).saturating_sub(s.max(100)) >= 60;
    let (on_t, off_t): (Vec<_>, Vec<_>) = plain.iter().partition(|r| on(r));
    assert!(on_t.len() > 50, "{}", on_t.len());
    assert!(on_t.iter().all(|r| kept.contains(r.0.as_str())));
    let off_kept = off_t.iter().filter(|r| kept.contains(r.0.as_str())).count();
    assert_eq!(off_kept + on_t.len(), cap.len(), "kept reads are a subset");
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    let frac = off_kept as f64 / off_t.len() as f64;
    assert!((frac - 0.2).abs() < 0.05, "off-target kept {frac}");
}

#[test]
fn probe_in_the_repeat_covers_the_whole_haplotype_repeat() {
    // chrT [2010, 2020) lies in the reference repeat [2000, 2060); off-target reads are dropped.
    let bed = "chrT\t2010\t2020\n";
    let lib = "probes = { bed = \"BED\", overlap = 0.5, off_target = 0.0 }\n";
    let plain = rows(&ok("rep-plain", bed, "", 1));
    let cap = rows(&ok("rep", bed, lib, 1));
    let kept: BTreeSet<&str> = cap.iter().map(|r| r.0.as_str()).collect();
    assert_ne!(cap.len(), 0);
    // Every kept read overlaps the haplotype repeat, which starts at hap 1500.
    assert!(cap.iter().all(|&(_, s, e)| s < 1600 && e > 1500), "{cap:?}");
    // Templates spanning the whole repeat (54 or 84 bp) are always on target.
    let spanning = plain.iter().filter(|&&(_, s, e)| s <= 1500 && e >= 1584);
    assert!(spanning.clone().count() > 10);
    assert!(spanning.into_iter().all(|r| kept.contains(r.0.as_str())));
}

#[test]
fn capture_is_independent_of_threads_and_fingerprinted() {
    let bed = "chrT\t600\t720\nchrT\t2010\t2020\n";
    let lib = "probes = { bed = \"BED\", off_target = 0.3 }\ngc = \"pcr\"\n";
    let (a, b) = (ok("t1", bed, lib, 1), ok("t4", bed, lib, 4));
    for f in ["L0.native_basic.R1.fastq", "L0.native_basic.manifest.tsv"] {
        let (x, y) = (
            fs::read(a.join("reads").join(f)),
            fs::read(b.join("reads").join(f)),
        );
        assert_eq!(x.unwrap(), y.unwrap(), "{f}");
    }
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(a.join("provenance.json")).unwrap()).unwrap();
    assert!(prov["inputs"]["probes/0"].as_str().is_some(), "{prov}");
}

#[test]
fn bad_probes_are_hard_errors() {
    assert!(err("short", "chrT\t5\n", PROBES).contains("line 1"));
    assert!(err("empty", "chrT\t5\t5\n", PROBES).contains("start < end"));
    assert!(err("num", "chrT\tx\t9\n", PROBES).contains("non-negative integer"));
    assert!(err("contig", "chrZ\t1\t9\n", PROBES).contains("\"chrZ\" is not in"));
    assert!(err("bounds", "chrT\t4990\t5001\n", PROBES).contains("past the contig end 5000"));
    let lib = "probes = { bed = \"BED\", overlap = 0.0, off_target = 2.0 }\n";
    let e = err("range", "chrT\t1\t9\n", lib);
    assert!(
        e.contains("probes.overlap") && e.contains("probes.off_target"),
        "{e}"
    );
    let missing = "probes = { bed = \"/nonexistent/x.bed\", off_target = 0.2 }\n";
    assert!(err("missing", "", missing).contains("/nonexistent/x.bed"));
}
