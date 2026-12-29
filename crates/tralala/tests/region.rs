//! Region packs (issue #31) end to end: the toy run on `fixtures/toy/toy_region.pack.json`, whose
//! `reference` segments are copied from the toy reference between and before the two repeats.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run on the region pack (copy 2 at the reference length), plus `extra` TOML.
fn run(tag: &str, extra: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-region-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("toy.pack.json", "toy_region.pack.json")
        .replace("aag = 18", "aag = 10")
        + extra;
    assert!(text.contains("toy_region.pack.json") && text.contains("aag = 10"));
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn one_line_fasta(p: &Path) -> Vec<(String, String)> {
    let mut v: Vec<(String, String)> = Vec::new();
    for line in fs::read_to_string(p).unwrap().lines() {
        if let Some(n) = line.strip_prefix('>') {
            v.push((n.split(' ').next().unwrap().to_owned(), String::new()));
        } else {
            v.last_mut().unwrap().1.push_str(line);
        }
    }
    v
}

fn toy_ref() -> String {
    one_line_fasta(&root().join("fixtures/toy/toy.fa"))[0]
        .1
        .to_ascii_uppercase()
}

fn truth(out: &Path) -> Vec<Value> {
    let t: Value =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).unwrap()).unwrap();
    t.as_array().unwrap().clone()
}

fn records(out: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(out.join("truth.vcf"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

#[test]
fn reference_segments_are_genome_bases_with_genome_coordinates() {
    let out = run("plain", "");
    let reference = toy_ref();
    let haps = one_line_fasta(&out.join("haplotypes.fa"));
    let rows = truth(&out);
    for (row, (name, seq)) in rows.iter().zip(&haps) {
        assert_eq!(row["haplotype"].as_str(), Some(name.as_str()));
        let segs: Vec<(&str, u64)> = row["segments"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| (s["id"].as_str().unwrap(), s["units"].as_u64().unwrap()))
            .collect();
        assert_eq!(segs[0], ("lead", 0));
        assert_eq!(segs[2], ("gap", 0));
        // Every flank-like map block (flanks and reference segments) is the reference there.
        let mut blocks = 0;
        for b in row["map"].as_array().unwrap() {
            let Some(r) = b["flank_ref_start0"].as_u64() else {
                continue;
            };
            let (s, e) = (b["hap"][0].as_u64().unwrap(), b["hap"][1].as_u64().unwrap());
            let r = usize::try_from(r).unwrap();
            let (s, e) = (usize::try_from(s).unwrap(), usize::try_from(e).unwrap());
            assert_eq!(&seq[s..e], &reference[r..r + e - s], "{name} block {r}");
            blocks += 1;
        }
        assert_eq!(blocks, 4, "{name}: two flanks, lead, gap");
    }
    // Copy 2 has the reference length, so it is the reference allele; copy 1 has 2 AAG fewer.
    let rec = &records(&out)[0];
    assert_eq!((rec[1].as_str(), rec[2].as_str()), ("1800", "TOY_REGION"));
    assert_eq!(rec[3], reference[1799..2060]);
    assert!(rec[7].contains("END=2060"), "{}", rec[7]);
    assert!(rec[9].starts_with("1|0:254,260:"), "{}", rec[9]);
}

/// Random SNPs in `flanks` also land in reference segments; those stay inside the locus record
/// (in its alleles) instead of becoming SNV records that would overlap it.
#[test]
fn reference_segment_snps_stay_in_the_locus_record() {
    let snps = "\n[emit]\nsnps = { random_per_kb = 40.0, region = \"flanks\" }\n";
    let out = run("snps", snps);
    let rows = truth(&out);
    let inside = rows
        .iter()
        .flat_map(|r| r["snps"].as_array().cloned().unwrap_or_default())
        .filter_map(|s| s["target"]["ref_pos"].as_u64())
        .filter(|p| (1801..=2060).contains(p))
        .count();
    assert!(inside > 0, "no SNP fell in a reference segment");
    let recs = records(&out);
    for r in recs.iter().filter(|r| r[8] == "GT") {
        let pos: u64 = r[1].parse().unwrap();
        assert!(
            !(1801..=2060).contains(&pos),
            "SNV record {pos} inside the locus"
        );
    }
    let haps = one_line_fasta(&out.join("haplotypes.fa"));
    let locus = recs.iter().find(|r| r[2] == "TOY_REGION").unwrap();
    let alleles: Vec<&str> = std::iter::once(locus[3].as_str())
        .chain(locus[4].split(','))
        .collect();
    let gt = locus[9].split(':').next().unwrap().split('|');
    for ((row, (_, seq)), idx) in rows.iter().zip(&haps).zip(gt) {
        let map = row["map"].as_array().unwrap();
        let a = usize::try_from(map[0]["hap"][1].as_u64().unwrap()).unwrap();
        let b = usize::try_from(map[map.len() - 1]["hap"][0].as_u64().unwrap()).unwrap();
        let idx: usize = idx.parse().unwrap();
        assert_eq!(&alleles[idx][1..], &seq[a..b].to_ascii_uppercase());
    }
}
