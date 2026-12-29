//! Structural alleles (issues #15, #16) end to end on `fixtures/toy/toy_struct.pack.json`: copy 1
//! carries a block duplication plus a variant, copy 2 a hybrid (a segment replaced by another
//! reference interval). Truth, coordinate map, SNPs and the wildtype twin agree; output is
//! byte-identical across thread counts.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn run(tag: &str, threads: u32) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-struct-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = format!(
        r#"[run]
seed = 7
out_dir = {:?}
threads = {threads}
[reference.toy]
fasta = "fixtures/toy/toy.fa"
[sample]
build = "toy"
sex = "XX"
[[locus]]
pack = "fixtures/toy/toy_struct.pack.json"
flank_bp = 300
  [[locus.haplotype]]
  copy = 1
  class = "dup"
  variants = [{{ name = "v1", unit = 8 }}]
  [[locus.haplotype]]
  copy = 2
  class = "hyb"
[[library]]
kind = "wgs"
coverage = 10.0
adapters = ["native_basic"]
[emit]
wildtype_twin = true
snps = {{ random_per_kb = 200.0, region = "repeat" }}
"#,
        out.display().to_string()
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

fn fasta(p: &Path) -> Vec<String> {
    let text = fs::read_to_string(p).unwrap();
    let mut v: Vec<String> = Vec::new();
    for line in text.lines() {
        if line.starts_with('>') {
            v.push(String::new());
        } else {
            v.last_mut().unwrap().push_str(line);
        }
    }
    v
}

fn truth(out: &Path) -> Vec<Value> {
    serde_json::from_str::<Value>(&fs::read_to_string(out.join("truth.json")).unwrap())
        .unwrap()
        .as_array()
        .unwrap()
        .clone()
}

fn units(row: &Value) -> Vec<(u64, u64, &str)> {
    row["map"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|b| {
            let sym = b["symbol"].as_str()?;
            Some((b["hap"][0].as_u64()?, b["unit"].as_u64()?, sym))
        })
        .collect()
}

/// The fixture's unit sequences of `chain`, concatenated.
fn sequence_of(chain: &[&str]) -> String {
    let pack: Value = serde_json::from_str(
        &fs::read_to_string(root().join("fixtures/toy/toy_struct.pack.json")).unwrap(),
    )
    .unwrap();
    chain
        .iter()
        .map(|s| pack["units"][s].as_str().unwrap())
        .collect()
}

#[test]
fn duplicated_allele_end_to_end() {
    let out = run("a", 1);
    let rows = truth(&out);
    let twin = truth(&out.join("wildtype"));
    let (haps, twin_haps) = (
        fasta(&out.join("haplotypes.fa")),
        fasta(&out.join("wildtype/haplotypes.fa")),
    );
    // Copy 1: the block (source units 2..=3) twice more, recorded with source indices.
    let dup = &rows[0];
    assert_eq!(
        dup["duplicate"],
        json!({"segment": "arr", "start": 2, "end": 3, "copies": 2})
    );
    let chain = ["U1", "U2", "U3", "U2", "U3", "U2", "U3", "U4", "U5"];
    assert_eq!(dup["segments"][1]["chain"], json!(chain));
    assert_eq!(
        dup["segments"][1]["variants"],
        json!([{"unit": 8, "name": "v1"}])
    );
    let body = sequence_of(&chain);
    let mut edited = body.clone();
    edited.replace_range(63..64, "T"); // v1 on unit 8 (offset 63): C -> T
    // The map numbers the 9 units after the duplication, identically on the twin.
    let map = units(dup);
    assert_eq!(map.len(), 9);
    assert_eq!(map, units(&twin[0]));
    assert_eq!(map[7], (563, 8, "U4"));
    assert_eq!(twin[0]["duplicate"], dup["duplicate"]);

    // SNPs: same targets on the twin; each sits at its target in both sequences.
    let snps = dup["snps"].as_array().unwrap();
    assert_ne!(snps.len(), 0);
    assert_eq!(twin[0]["snps"], dup["snps"]);
    // Only the variant base differs between the haplotype and its twin.
    assert_eq!(&haps[0][500..581], with_snps(&edited, snps, &map));
    assert_eq!(&twin_haps[0][500..581], with_snps(&body, snps, &map));
}

/// `arr` (starting at haplotype base 500) with `snps` applied through their unit targets.
fn with_snps(arr: &str, snps: &[Value], map: &[(u64, u64, &str)]) -> String {
    let mut seq = arr.as_bytes().to_vec();
    for s in snps {
        let t = &s["target"];
        assert_ne!(t["unit"], json!(8), "SNP in the variant-edited unit");
        let start = map[usize::try_from(t["unit"].as_u64().unwrap() - 1).unwrap()].0;
        let pos = start + t["offset"].as_u64().unwrap();
        assert_eq!(s["pos"].as_u64(), Some(pos + 1));
        let i = usize::try_from(pos - 500).unwrap();
        assert_eq!(s["ref_base"].as_str().unwrap().as_bytes()[0], seq[i]);
        seq[i] = s["alt"].as_str().unwrap().as_bytes()[0];
    }
    String::from_utf8(seq).unwrap()
}

/// Copy 2: arr is the reference interval [2036, 2060), then gap [2030, 2036).
#[test]
fn hybrid_allele_end_to_end() {
    let out = run("h", 1);
    let rows = truth(&out);
    let haps = fasta(&out.join("haplotypes.fa"));
    let hyb = &rows[1];
    assert!(hyb.get("duplicate").is_none());
    assert_eq!(hyb["segments"][1]["units"], json!(0));
    let reference = fasta(&root().join("fixtures/toy/toy.fa"))[0].to_ascii_uppercase();
    let starts: Vec<u64> = hyb["map"]
        .as_array()
        .unwrap()
        .iter()
        .map(|b| b["flank_ref_start0"].as_u64().unwrap())
        .collect();
    assert_eq!(starts, [1500, 1800, 2036, 2030, 2060]);
    assert_eq!(
        haps[1][500..530].to_ascii_uppercase(),
        reference[2036..2060].to_owned() + &reference[2030..2036]
    );
}

#[test]
fn structural_alleles_are_deterministic_across_threads() {
    let (a, b) = (run("t1", 1), run("t4", 4));
    for f in [
        "haplotypes.fa",
        "truth.json",
        "truth.vcf",
        "reads/L0.native_basic.R1.fastq",
        "reads/L0.native_basic.manifest.tsv",
        "wildtype/truth.json",
    ] {
        assert_eq!(
            fs::read(a.join(f)).unwrap(),
            fs::read(b.join(f)).unwrap(),
            "{f}"
        );
    }
}
