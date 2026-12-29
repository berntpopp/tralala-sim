//! `tralala assay` on the toy run, with assay modules added to a copy of the toy pack.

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

fn tralala(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run tralala")
}

fn ok(o: &Output) -> String {
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout.clone()).unwrap()
}

#[test]
fn assay_writes_module_outputs() {
    let dir = std::env::temp_dir().join(format!("tralala-assay-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let cfg = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        );
    fs::write(dir.join("run.toml"), cfg).unwrap();
    ok(&tralala(&[
        "simulate",
        dir.join("run.toml").to_str().unwrap(),
    ]));
    let pack_path = toy_pack_with_modules(&dir);
    let (p, o) = (pack_path.to_str().unwrap(), out.to_str().unwrap());
    check_outputs(p, o, &out);
    let _ = fs::remove_dir_all(&dir);
}

/// The toy pack plus one module of each kind, written to `dir`.
fn toy_pack_with_modules(dir: &Path) -> PathBuf {
    let mut pack: Value = serde_json::from_str(
        &fs::read_to_string(root().join("fixtures/toy/toy.pack.json")).unwrap(),
    )
    .unwrap();
    let fluor = |c: &str| json!({"color": c, "dye": "d"});
    pack["modules"] = json!({
        "orf": {"module": "orf-motif-score/0", "params": {
            "consensus_motif": "KKK", "identity_threshold": 0.8, "expected_repeat_count": 3,
            "key_residues": ["K"], "weights": {"repeat": 0.6, "composition": 0.4},
            "toxic_cutoff": 0.5, "min_orf_aa": 10}},
        "snap": {"module": "pcr-digest-snapshot/0", "params": {"long": {
            "pcr": {"forward_primer": "AAGAAGAAG", "reverse_primer": "GTACGT",
                    "reverse_needs_rc": false, "max_products": 100,
                    "size_range": {"min": 10, "max": 200}},
            "digest": {"enzyme": "none", "recognition_site": "CCGG"},
            "snapshot": {"primers": {"p": "AAGAAGAAG"}, "primary_primer": "p",
                         "fluorophore_map": {"A": fluor("Green"), "G": fluor("Blue")}},
            "validation": {"mutant_pattern": "AAGAAGAAGAAGAAGAAGAAGAAGAAGAAGAAG",
                           "normal_pattern": "AAGGTACGT", "expected_mutant_fluorescence": "Green"}
        }}}
    });
    pack["provenance"]["/modules"] = json!([{"source": "test"}]);
    let pack_path = dir.join("toy.pack.json");
    fs::write(&pack_path, pack.to_string()).unwrap();
    pack_path
}

fn check_outputs(p: &str, o: &str, out: &Path) {
    let stdout = ok(&tralala(&["assay", p, o]));
    assert!(
        stdout.contains("snap TOY_STR.c1.1:") && stdout.contains("orf TOY_STR.c2.1:"),
        "{stdout}"
    );
    let snap = fs::read(out.join("assay/snap.json")).unwrap();
    let v: Value = serde_json::from_slice(&snap).unwrap();
    assert_eq!(v["module"], "pcr-digest-snapshot/0");
    assert_eq!(v["build"], "toy");
    let (h1, h2) = (
        &v["haplotypes"]["TOY_STR.c1.1"]["long"],
        &v["haplotypes"]["TOY_STR.c2.1"]["long"],
    );
    // 8 and 18 AAG units: one forward site per window of three units, one reverse site.
    assert_eq!(
        (h1["forward_sites"].as_u64(), h2["forward_sites"].as_u64()),
        (Some(6), Some(16))
    );
    assert_eq!(h1["products"][0]["kind"], "normal");
    assert_eq!(h2["products"][0]["kind"], "mutant");
    assert_eq!(h2["detected"], true);

    // One module by key, byte-identical on rerun; unknown keys and stray arguments fail.
    ok(&tralala(&["assay", p, o, "snap"]));
    assert_eq!(fs::read(out.join("assay/snap.json")).unwrap(), snap);
    let bad = tralala(&["assay", p, o, "nope"]);
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("no module nope"));
    assert_eq!(tralala(&["assay", p]).status.code(), Some(2));
}
