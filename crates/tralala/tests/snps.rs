//! `[emit.snps]` end to end on the toy run (issue #29): file and random SNPs land where truth
//! says, the twin carries the same SNPs, flank SNPs are phased SNV records, bad rows fail.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run into a temp dir with `extra` appended (TOML) and `snps.tsv` holding `tsv`.
fn run(tag: &str, extra: &str, tsv: &str) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-snp-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("snps.tsv"), tsv).unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        + &extra.replace("SNPS", &dir.join("snps.tsv").display().to_string());
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn fasta(p: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut m: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut name = String::new();
    for line in fs::read_to_string(p).unwrap().lines() {
        if let Some(n) = line.strip_prefix('>') {
            name = n.split(' ').next().unwrap().to_string();
        } else {
            m.entry(name.clone()).or_default().extend(line.bytes());
        }
    }
    m
}

fn truth(out: &Path) -> Vec<Value> {
    serde_json::from_str::<Value>(&fs::read_to_string(out.join("truth.json")).unwrap())
        .unwrap()
        .as_array()
        .unwrap()
        .clone()
}

const SNPS: &str = "\n[emit]\nwildtype_twin = true\nsnps = { file = \"SNPS\", random_per_kb = 5.0, region = \"all\" }\n";

/// One truth row: the bases that changed are exactly its listed SNPs, ref → alt. Returns how
/// many are flank SNPs.
fn check_row(
    row: &Value,
    before: &BTreeMap<String, Vec<u8>>,
    after: &BTreeMap<String, Vec<u8>>,
) -> usize {
    let mut flank = 0;
    let name = row["haplotype"].as_str().unwrap();
    let (old, new) = (&before[name], &after[name]);
    assert_eq!(old.len(), new.len());
    let snps = row["snps"]
        .as_array()
        .expect("snps on every haplotype at 5/kb");
    let changed: Vec<usize> = (0..old.len()).filter(|&i| old[i] != new[i]).collect();
    let listed: Vec<usize> = snps
        .iter()
        .map(|s| usize::try_from(s["pos"].as_u64().unwrap()).unwrap() - 1)
        .collect();
    assert_eq!(
        changed,
        {
            let mut l = listed.clone();
            l.sort_unstable();
            l
        },
        "{name}"
    );
    for s in snps {
        let p = usize::try_from(s["pos"].as_u64().unwrap()).unwrap() - 1;
        assert_eq!(
            old[p].to_ascii_uppercase(),
            s["ref_base"].as_str().unwrap().as_bytes()[0]
        );
        assert_eq!(
            new[p].to_ascii_uppercase(),
            s["alt"].as_str().unwrap().as_bytes()[0]
        );
        flank += usize::from(s["target"]["kind"] == "flank");
    }
    flank
}

#[test]
fn snps_land_where_truth_says_and_the_twin_matches() {
    let (plain, plain_out) = run("plain", "", "");
    assert!(
        plain.status.success(),
        "{}",
        String::from_utf8_lossy(&plain.stderr)
    );
    let before = fasta(&plain_out.join("haplotypes.fa"));
    // Position 10 of copy 1 is in its 5' flank (300 bp): a file SNP to the next base.
    let b = before["TOY_STR.c1.1"][9].to_ascii_uppercase();
    let alt = if b == b'A' { 'C' } else { 'A' };
    let tsv = format!(
        "haplotype\tpos\tref\talt\nTOY_STR.c1.1\t10\t{}\t{alt}\n",
        char::from(b)
    );
    let (o, out) = run("snp", SNPS, &tsv);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let after = fasta(&out.join("haplotypes.fa"));
    let flank_snps: usize = truth(&out)
        .iter()
        .map(|row| check_row(row, &before, &after))
        .sum();
    let file_snp = &truth(&out)[0]["snps"][0];
    assert_eq!(
        (file_snp["source"].as_str(), file_snp["pos"].as_u64()),
        (Some("file"), Some(10))
    );
    // The twin (no variants here) carries the same SNPs, so the same haplotypes.
    assert_eq!(after, fasta(&out.join("wildtype/haplotypes.fa")));
    // Flank SNPs are SNV records with a GT; together with the repeat record, sorted by POS.
    let vcf = fs::read_to_string(out.join("truth.vcf")).unwrap();
    let recs: Vec<Vec<&str>> = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let snv = recs.iter().filter(|r| r[8] == "GT").count();
    assert!(
        snv > 0 && snv <= flank_snps,
        "{snv} SNV records for {flank_snps} flank SNPs"
    );
    let pos: Vec<u64> = recs.iter().map(|r| r[1].parse().unwrap()).collect();
    assert!(pos.is_sorted(), "{pos:?}");
    assert!(
        recs.iter().any(|r| r[1] == "1710" && r[9].starts_with('1')),
        "file SNP: toy ref 1700 + 10"
    );
}

#[test]
fn bad_snp_rows_fail_the_run() {
    let extra = "\n[emit]\nsnps = { file = \"SNPS\" }\n";
    for (tag, tsv, want) in [
        ("ref", "TOY_STR.c1.1\t1\tN\tA\n", "not one of"),
        ("name", "NOPE.c1.1\t1\tA\tC\n", "not in this run"),
        (
            "past",
            "TOY_STR.c1.1\t999999\tA\tC\n",
            "past the haplotype end",
        ),
    ] {
        let (o, _) = run(tag, extra, tsv);
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success() && err.contains(want), "{tag}: {err}");
    }
}
