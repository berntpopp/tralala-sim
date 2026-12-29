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
