//! A real repeat caller on tralala output: ExpansionHunter genotypes the BAM with the emitted
//! catalogue and must recover the truth VCF's `REPCN` (issue #32).
//!
//! `#[ignore]`d like `align_tools.rs`; `make test-external` and the CI `external` job run it.
//! Needs `ExpansionHunter` (5.0.0, bioconda `expansionhunter`), `bwa` and `samtools` on PATH.
//! The reference is `fixtures/sca7/hg38_chr3_63902685.fa`, 20 kb of `GRCh38` chr3 around
//! `SCA7_ATXN7`; the test's pack copy moves the hg38 coordinates by -63902685 to it.
//! Licence: ExpansionHunter is `PolyForm Strict 1.0.0` (noncommercial use permitted); it is
//! installed by the user or CI, never redistributed.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    clippy::panic,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const OFFSET: u64 = 63_902_685;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The `field` of the first VCF record's sample column (`FORMAT` key order).
fn format_field(vcf: &str, field: &str) -> String {
    let rec: Vec<&str> = vcf
        .lines()
        .find(|l| !l.starts_with('#'))
        .expect("a record")
        .split('\t')
        .collect();
    let i = rec[8].split(':').position(|k| k == field).expect(field);
    rec[9].split(':').nth(i).expect("value").to_string()
}

/// `SCA7_ATXN7` at 10/38 CAG on the fixture, `native_basic` reads aligned by `bwa_mem`;
/// returns (temp dir, out dir, fixture FASTA).
fn simulate() -> (PathBuf, PathBuf, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-eh-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let mut pack: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(root().join("packs/SCA7_ATXN7/pack.json")).unwrap(),
    )
    .unwrap();
    for k in ["start0", "end"] {
        let b = &mut pack["builds"]["hg38"];
        b[k] = (b[k].as_u64().unwrap() - OFFSET).into();
    }
    fs::write(dir.join("pack.json"), pack.to_string()).unwrap();
    let fasta = root().join("fixtures/sca7/hg38_chr3_63902685.fa");
    let out = dir.join("out");
    // Copy 2 (38 CAG = 114 bp) still fits in a 150 bp read: both alleles are spanned.
    let cfg = format!(
        "[run]\nseed = 11\nout_dir = \"{}\"\n\n[reference.hg38]\nfasta = \"{}\"\n\n\
         [sample]\nbuild = \"hg38\"\nsex = \"XX\"\nname = \"eh1\"\n\n\
         [[locus]]\npack = \"{}\"\nflank_bp = 2000\n\
         \n  [[locus.haplotype]]\n  copy = 1\n  lengths = {{ body = 10 }}\n\
         \n  [[locus.haplotype]]\n  copy = 2\n  lengths = {{ body = 38 }}\n\n\
         [[library]]\nkind = \"wgs\"\ncoverage = 40.0\nadapters = [\"native_basic\"]\n\
         align = {{ native_basic = \"bwa_mem\" }}\n",
        out.display(),
        fasta.display(),
        dir.join("pack.json").display(),
    );
    fs::write(dir.join("run.toml"), cfg).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args([
            "simulate",
            dir.join("run.toml").to_str().unwrap(),
            "--adapters",
        ])
        .arg(root().join("adapters"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));

    (dir, out, fasta)
}

#[test]
#[ignore = "needs ExpansionHunter 5.0.0, bwa and samtools; run: make test-external"]
fn expansionhunter_recovers_truth_repcn() {
    let (dir, out, fasta) = simulate();
    let o = Command::new("ExpansionHunter")
        .arg("--reads")
        .arg(out.join("reads/L0.native_basic.bam"))
        .arg("--reference")
        .arg(&fasta)
        .arg("--variant-catalog")
        .arg(out.join("catalogs/expansionhunter.json"))
        .arg("--output-prefix")
        .arg(dir.join("eh"))
        .args(["--sex", "female"])
        .output()
        .unwrap_or_else(|e| panic!("ExpansionHunter not runnable ({e}); see docs/outputs.md"));
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));

    let truth = fs::read_to_string(out.join("truth.vcf")).unwrap();
    let called = fs::read_to_string(dir.join("eh.vcf")).unwrap();
    assert_eq!(format_field(&truth, "REPCN"), "10/38");
    assert_eq!(format_field(&called, "REPCN"), "10/38", "{called}");
    // Both files describe the same locus and interval.
    let pos = |v: &str| {
        let r: Vec<&str> = v
            .lines()
            .find(|l| !l.starts_with('#'))
            .unwrap()
            .split('\t')
            .collect();
        (r[0].to_string(), r[1].to_string())
    };
    assert_eq!(pos(&truth), pos(&called));
    assert!(called.contains("REPID=SCA7_ATXN7"), "{called}");
}
