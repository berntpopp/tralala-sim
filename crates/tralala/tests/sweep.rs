//! `[sweep]` on the toy run (issue #27): one child directory per point, `sweep.tsv`, and each
//! child byte-identical to a plain run of its own config.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use tralala_core::rng::derive_seed;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn toy(out: &Path, seed: u64, extra: &str) -> String {
    fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("seed    = 42", &format!("seed    = {seed}"))
        + extra
}

fn simulate(cfg: &Path, force: bool) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_tralala-sim"));
    c.args(["simulate", cfg.to_str().unwrap()])
        .current_dir(root());
    if force {
        c.arg("--force");
    }
    c.output().unwrap()
}

fn files(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut v = Vec::new();
    for sub in ["", "reads", "catalogs"] {
        for e in fs::read_dir(dir.join(sub)).unwrap() {
            let p = e.unwrap().path();
            if p.is_file() {
                let mut bytes = fs::read(&p).unwrap();
                if p.ends_with("provenance.json") {
                    // Identical apart from the absolute out_dir root, recorded once (#38).
                    let mut v: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
                    v["out_dir"] = serde_json::Value::Null;
                    bytes = v.to_string().into_bytes();
                }
                v.push((
                    format!("{sub}/{}", p.file_name().unwrap().to_string_lossy()),
                    bytes,
                ));
            }
        }
    }
    v.sort();
    v
}

#[test]
fn sweep_children_equal_plain_runs_of_their_configs() {
    let dir = std::env::temp_dir().join(format!("tralala-sweep-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    assert!(
        toy(&out, 42, "").contains("seed    = 42"),
        "seed line not found"
    );
    let sweep = "\n[sweep]\n\"locus.0.haplotype.1.lengths.aag\" = [5, 9]\n\"locus.0.flank_bp\" = [200, 300]\n";
    fs::write(dir.join("sweep.toml"), toy(&out, 42, sweep)).unwrap();
    let o = simulate(&dir.join("sweep.toml"), false);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));

    let tsv = fs::read_to_string(out.join("sweep.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = tsv.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(
        rows[0],
        [
            "index",
            "locus.0.flank_bp",
            "locus.0.haplotype.1.lengths.aag",
            "fingerprint",
            "out_dir"
        ]
    );
    assert_eq!(rows.len(), 5);
    assert_eq!(rows[2][..3], ["1", "200", "9"]);
    let mut fps: Vec<&str> = rows[1..].iter().map(|r| r[3]).collect();
    fps.dedup();
    assert_eq!(fps.len(), 4, "distinct fingerprints");

    // Child 1 = the toy with flank 200, copy 2 at 9 AAG, seed derive_seed(42, "sweep/1").
    let plain = dir.join("plain");
    let child = toy(&plain, derive_seed(42, "sweep/1"), "")
        .replace("flank_bp = 300", "flank_bp = 200")
        .replace("lengths = { aag = 18 }", "lengths = { aag = 9 }");
    assert!(
        child.contains("aag = 9") && child.contains("flank_bp = 200"),
        "toy layout changed"
    );
    fs::write(dir.join("plain.toml"), child).unwrap();
    let o = simulate(&dir.join("plain.toml"), false);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(files(&out.join("sweep-0001")), files(&plain));

    // Rerun: refused without --force, identical with it.
    let before = files(&out.join("sweep-0003"));
    assert!(!simulate(&dir.join("sweep.toml"), false).status.success());
    assert!(simulate(&dir.join("sweep.toml"), true).status.success());
    assert_eq!(before, files(&out.join("sweep-0003")));
    assert_eq!(tsv, fs::read_to_string(out.join("sweep.tsv")).unwrap());
}

#[test]
fn a_bad_sweep_point_fails_validate_and_runs_no_child() {
    let dir = std::env::temp_dir().join(format!("tralala-sweep-bad-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    // Point 1 names a segment the toy pack does not have.
    let sweep = "\n[sweep]\n\"locus.0.haplotype.1.lengths\" = [{ aag = 5 }, { body = 9 }]\n";
    let cfg = dir.join("bad.toml");
    fs::write(&cfg, toy(&out, 42, sweep)).unwrap();
    let v = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["validate", cfg.to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&v.stderr);
    assert!(!v.status.success() && err.contains("sweep-0001"), "{err}");
    assert!(err.contains("\"body\" is not a repeat segment"), "{err}");
    let o = simulate(&cfg, false);
    assert!(!o.status.success());
    assert!(
        !out.join("sweep-0000").exists(),
        "no child may run before the check"
    );
}
