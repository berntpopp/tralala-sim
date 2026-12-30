//! End-to-end tests for `[pedigree]` (F2), `pick_class` 3-segment preservation (F8),
//! IBD flank SNP transmission, AGG interruption preservation/drop, post-meiotic FMR1 methylation,
//! chrX/chrY/autosomal deletion inheritance, and `-t 1` vs `-t 8` byte-identity.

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
use tralala_core::config::{HaplotypeSpec, Sample};
use tralala_core::pack::{AlleleClass, Chain, LengthModel, Pack, Segment};
use tralala_core::sample::resolve;

const IBD_TOML: &str = r#"[run]
seed = 101
out_dir = "{OUT}"
threads = {THREADS}
gzip = true

[reference.toy]
fasta = "fixtures/toy/toy.fa"

[sample]
build = "toy"
sex = "XY"

[[locus]]
pack = "fixtures/toy/toy.pack.json"
flank_bp = 400

[[library]]
kind = "wgs"
coverage = 8.0
adapters = ["native_basic"]

[emit.snps]
random_per_kb = 15.0
region = "flanks"

[pedigree]
[[pedigree.member]]
id = "mother"
sex = "XX"
  [[pedigree.member.locus]]
  pack = "TOY_STR"
  [[pedigree.member.locus.haplotype]]
  copy = 1
  lengths = { aag = 9 }
  [[pedigree.member.locus.haplotype]]
  copy = 2
  lengths = { aag = 14 }

[[pedigree.member]]
id = "father"
sex = "XY"
  [[pedigree.member.locus]]
  pack = "TOY_STR"
  [[pedigree.member.locus.haplotype]]
  copy = 1
  lengths = { aag = 7 }
  [[pedigree.member.locus.haplotype]]
  copy = 2
  lengths = { aag = 16 }

[[pedigree.member]]
id = "proband"
sex = "XY"
mother = "mother"
father = "father"

[[pedigree.transmission]]
child = "proband"
locus = "TOY_STR"
parent = "maternal"
parental_copy = 1
delta = 3

[[pedigree.transmission]]
child = "proband"
locus = "TOY_STR"
parent = "paternal"
parental_copy = 2
delta = 0
"#;

const SYN_FMR1_JSON: &str = r#"{
  "schema": "tralala-locus-pack/1",
  "id": "SYN_FMR1",
  "version": "0.1.0",
  "licence": "CC0-1.0",
  "attribution": ["synthetic"],
  "repeat_class": "interrupted_str",
  "identity": {"gene": "FMR1", "strand": "+"},
  "chrom_class": "X",
  "count_convention": "CGG+AGG units",
  "unit_orientation": "reference",
  "builds": {"toy": {"chrom": "chrT", "start0": 2000, "end": 2060, "reference_allele": {}}},
  "flank_bp": 300,
  "units": {"CGG": "CGG", "AGG": "AGG"},
  "segments": [
    {"id": "body", "kind": "repeat", "chain": {"start": {"CGG": 1.0}, "transitions": {"CGG": {"CGG": 1.0}}, "end_states": ["CGG"]}, "length": {"kind": "fixed", "value": 10}},
    {"id": "body2", "kind": "fixed", "sequence": ""},
    {"id": "body3", "kind": "fixed", "sequence": ""},
    {"id": "body4", "kind": "fixed", "sequence": ""},
    {"id": "body5", "kind": "fixed", "sequence": ""}
  ],
  "allele_classes": [{
    "id": "hprc_10A10A9",
    "weight": 0.0,
    "segments": [
      {"id": "body", "kind": "repeat", "chain": {"start": {"CGG": 1.0}, "transitions": {"CGG": {"CGG": 1.0}}, "end_states": ["CGG"]}, "length": {"kind": "fixed", "value": 10}},
      {"id": "body2", "kind": "repeat", "chain": {"start": {"AGG": 1.0}, "transitions": {"AGG": {"AGG": 1.0}}, "end_states": ["AGG"]}, "length": {"kind": "fixed", "value": 1}},
      {"id": "body3", "kind": "repeat", "chain": {"start": {"CGG": 1.0}, "transitions": {"CGG": {"CGG": 1.0}}, "end_states": ["CGG"]}, "length": {"kind": "fixed", "value": 10}},
      {"id": "body4", "kind": "repeat", "chain": {"start": {"AGG": 1.0}, "transitions": {"AGG": {"AGG": 1.0}}, "end_states": ["AGG"]}, "length": {"kind": "fixed", "value": 1}},
      {"id": "body5", "kind": "repeat", "chain": {"start": {"CGG": 1.0}, "transitions": {"CGG": {"CGG": 1.0}}, "end_states": ["CGG"]}, "length": {"kind": "fixed", "value": 9}}
    ]
  }],
  "ranges": {
    "counted_segments": ["body", "body2", "body3", "body4", "body5"],
    "zygosity_rule": "monoallelic",
    "bands": [
      {"label": "normal", "min": 1, "max": 44},
      {"label": "premutation", "min": 45, "max": 200},
      {"label": "pathogenic", "min": 201, "max": null}
    ]
  },
  "provenance": {
    "/identity": [{"source": "synthetic"}],
    "/builds/toy": [{"source": "synthetic"}],
    "/units": [{"source": "synthetic"}],
    "/segments": [{"source": "synthetic"}],
    "/allele_classes": [{"source": "synthetic"}],
    "/ranges": [{"source": "synthetic"}]
  }
}"#;

const SYN_Y_JSON: &str = r#"{
  "schema": "tralala-locus-pack/1",
  "id": "SYN_Y",
  "version": "0.1.0",
  "licence": "CC0-1.0",
  "attribution": ["synthetic"],
  "repeat_class": "pure_str",
  "identity": {"gene": "SYNY", "strand": "+"},
  "chrom_class": "Y",
  "count_convention": "AAG units",
  "unit_orientation": "reference",
  "builds": {"toy": {"chrom": "chrT", "start0": 2000, "end": 2060, "reference_allele": {}}},
  "flank_bp": 300,
  "units": {"AAG": "AAG"},
  "segments": [
    {"id": "aag", "kind": "repeat", "chain": {"start": {"AAG": 1.0}, "transitions": {"AAG": {"AAG": 1.0}}, "end_states": ["AAG"]}, "length": {"kind": "fixed", "value": 12}}
  ],
  "provenance": {
    "/identity": [{"source": "synthetic"}],
    "/builds/toy": [{"source": "synthetic"}],
    "/units": [{"source": "synthetic"}],
    "/segments": [{"source": "synthetic"}]
  }
}"#;

const FMR1_SEX_DEL_TOML: &str = r#"[run]
seed = 77
out_dir = "{OUT}"
threads = 1

[reference.toy]
fasta = "fixtures/toy/toy.fa"

[sample]
build = "toy"
sex = "XY"

[[locus]]
pack = "{FMR1}"
flank_bp = 300

[[locus]]
pack = "{YPACK}"
flank_bp = 300

[[locus]]
pack = "fixtures/toy/toy.pack.json"
flank_bp = 300

[[library]]
kind = "wgs"
coverage = 5.0
adapters = ["native_basic"]

[pedigree]
[[pedigree.member]]
id = "mother"
sex = "XX"
  [[pedigree.member.locus]]
  pack = "SYN_FMR1"
  [[pedigree.member.locus.haplotype]]
  copy = 1
  class = "hprc_10A10A9"
  methylation = 0.05
  [[pedigree.member.locus.haplotype]]
  copy = 2
  lengths = { body = 20 }
  [[pedigree.member.locus]]
  pack = "TOY_STR"
  [[pedigree.member.locus.haplotype]]
  copy = 1
  lengths = { aag = 10 }
  [[pedigree.member.locus.haplotype]]
  copy = 2
  lengths = { aag = 12 }

[[pedigree.member]]
id = "father"
sex = "XY"
  [[pedigree.member.locus]]
  pack = "SYN_FMR1"
  [[pedigree.member.locus.haplotype]]
  copy = 1
  lengths = { body = 25 }
  [[pedigree.member.locus]]
  pack = "TOY_STR"
  copies = 1
  [[pedigree.member.locus.haplotype]]
  copy = 1
  lengths = { aag = 15 }

[[pedigree.member]]
id = "son_keep_agg"
sex = "XY"
mother = "mother"
father = "father"

[[pedigree.member]]
id = "son_drop_agg"
sex = "XY"
mother = "mother"
father = "father"

[[pedigree.member]]
id = "daughter"
sex = "XX"
mother = "mother"
father = "father"

[[pedigree.transmission]]
child = "son_keep_agg"
locus = "SYN_FMR1"
parent = "maternal"
parental_copy = 1
delta = 180
drop_interruptions = 0

[[pedigree.transmission]]
child = "son_drop_agg"
locus = "SYN_FMR1"
parent = "maternal"
parental_copy = 1
delta = 180
drop_interruptions = 2
full_mutation_methylation = 0.95

[[pedigree.transmission]]
child = "son_keep_agg"
locus = "TOY_STR"
parent = "paternal"
parental_copy = 0
"#;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn tralala(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run tralala-sim")
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-ped-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("temp dir");
    dir
}

fn run_ok(cfg_path: &Path) {
    let out = tralala(&["simulate", cfg_path.to_str().expect("utf8")]);
    assert!(
        out.status.success(),
        "simulate failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

fn read_json(path: &Path) -> Value {
    serde_json::from_str(&fs::read_to_string(path).expect("read json")).expect("parse json")
}

fn collect_tree_bytes(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut out = BTreeMap::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(cur) = stack.pop() {
        for entry in fs::read_dir(&cur).expect("read_dir") {
            let p = entry.expect("entry").path();
            if p.is_dir() {
                stack.push(p);
            } else {
                let rel = p
                    .strip_prefix(dir)
                    .expect("rel")
                    .to_string_lossy()
                    .into_owned();
                if !rel.ends_with("provenance.json") {
                    out.insert(rel, fs::read(&p).expect("read file"));
                }
            }
        }
    }
    out
}

fn flank_snps(out: &Path, member: &str, copy: u64) -> Vec<(u64, String, String)> {
    let arr = read_json(&out.join(member).join("truth.json"));
    let row = arr
        .as_array()
        .expect("array")
        .iter()
        .find(|r| r["copy"].as_u64() == Some(copy))
        .expect("copy row");
    row.get("snps")
        .and_then(Value::as_array)
        .map(|list| {
            list.iter()
                .filter(|s| s["target"]["kind"] == "flank")
                .map(|s| {
                    (
                        s["target"]["ref_pos"].as_u64().expect("ref_pos"),
                        s["ref_base"].as_str().expect("ref").to_owned(),
                        s["alt"].as_str().expect("alt").to_owned(),
                    )
                })
                .collect()
        })
        .unwrap_or_default()
}

fn count_fmr1_agg(out: &Path, member: &str) -> (usize, usize, Option<f64>) {
    let arr = read_json(&out.join(member).join("truth.json"));
    let row = arr
        .as_array()
        .expect("arr")
        .iter()
        .find(|r| r["locus"] == "SYN_FMR1" && r["copy"] == 1)
        .expect("fmr1 row");
    let (mut total, mut aggs) = (0, 0);
    for seg in row["segments"].as_array().expect("segs") {
        for u in seg["chain"].as_array().expect("chain") {
            total += 1;
            if u == "AGG" {
                aggs += 1;
            }
        }
    }
    (total, aggs, row.get("methylation").and_then(Value::as_f64))
}

fn copies_of(out: &Path, member: &str, locus: &str) -> usize {
    read_json(&out.join(member).join("truth.json"))
        .as_array()
        .expect("arr")
        .iter()
        .filter(|r| r["locus"] == locus)
        .count()
}

/// F8 P0 regression: `pick_class` must NOT silently drop an allele-class segment (`body3`)
/// that is absent from base `pack.segments`.
#[test]
fn pick_class_preserves_extra_third_segment() {
    let mut pack: Pack =
        serde_json::from_str(include_str!("../../../fixtures/toy/toy.pack.json")).expect("pack");
    let body3 = Segment::Repeat {
        id: "body3".into(),
        chain: Chain {
            start: BTreeMap::from([("AAG".into(), 1.0)]),
            transitions: BTreeMap::from([("AAG".into(), BTreeMap::from([("AAG".into(), 1.0)]))]),
            end_states: vec!["AAG".into()],
        },
        length: LengthModel::Fixed { value: 4 },
    };
    pack.allele_classes.push(AlleleClass {
        id: "three_seg".into(),
        weight: 0.0,
        label: None,
        methylation: None,
        segments: vec![body3],
        duplicate: None,
        bands: Vec::new(),
    });
    let sample = Sample {
        build: "toy".into(),
        sex: "XX".into(),
        name: None,
    };
    let spec = HaplotypeSpec {
        copy: 1,
        class: Some("three_seg".into()),
        lengths: BTreeMap::new(),
        chain: BTreeMap::new(),
        variants: Vec::new(),
        fraction: 1.0,
        methylation: None,
        somatic: None,
        flank_deletion: None,
    };
    let haps = resolve(&pack, &sample, &[spec], 7).expect("resolve");
    let seg_ids: Vec<&str> = haps[0].segments.iter().map(|s| s.id.as_str()).collect();
    assert_eq!(seg_ids, ["aag", "spacer", "ttcc", "body3"]);
    assert_eq!(haps[0].segments[3].units.len(), 4);
}

/// F2 IBD flank SNP transmission + distinct per-member read seeds + `-t 1` vs `-t 8` byte-identity.
#[test]
fn pedigree_ibd_flank_snps_distinct_seeds_and_thread_invariance() {
    let dir = temp_dir("ibd-threads");
    let (out1, out8) = (dir.join("t1"), dir.join("t8"));
    let (cfg1, cfg8) = (dir.join("t1.toml"), dir.join("t8.toml"));
    let render = |out: &Path, t: &str| {
        IBD_TOML
            .replace("{OUT}", &out.display().to_string())
            .replace("{THREADS}", t)
    };
    fs::write(&cfg1, render(&out1, "1")).expect("write t1");
    fs::write(&cfg8, render(&out8, "8")).expect("write t8");
    run_ok(&cfg1);
    run_ok(&cfg8);

    assert_eq!(collect_tree_bytes(&out1), collect_tree_bytes(&out8));

    let tsv = fs::read_to_string(out1.join("pedigree_truth.tsv")).expect("pedigree_truth.tsv");
    assert!(tsv.contains("proband\tXY\tTOY_STR\t1\tmother\tmaternal\t1\t9\t12\t3\t0\t.\tfalse"));
    assert!(tsv.contains("proband\tXY\tTOY_STR\t2\tfather\tpaternal\t2\t16\t16\t0\t0\t.\tfalse"));

    let (mom_c1, dad_c2) = (
        flank_snps(&out1, "mother", 1),
        flank_snps(&out1, "father", 2),
    );
    assert!(!mom_c1.is_empty() && !dad_c2.is_empty());
    assert_eq!(flank_snps(&out1, "proband", 1), mom_c1);
    assert_eq!(flank_snps(&out1, "proband", 2), dad_c2);

    let seed_of = |m: &str| read_json(&out1.join(m).join("provenance.json"))["seed"].as_u64();
    let (sm, sf, sp) = (seed_of("mother"), seed_of("father"), seed_of("proband"));
    assert!(sm != sf && sf != sp && sm != sp);
}

/// F2 `FMR1` AGG preservation vs drop + post-meiotic full-mutation methylation reprogramming +
/// chrX/chrY + autosomal `copies=1` deletion carrier.
#[test]
fn pedigree_fmr1_agg_meth_sex_chroms_and_null_deletion() {
    let dir = temp_dir("fmr1-sex-del");
    let (fmr1_pack, y_pack) = (dir.join("fmr1_syn.pack.json"), dir.join("syn_y.pack.json"));
    fs::write(&fmr1_pack, SYN_FMR1_JSON).expect("write fmr1");
    fs::write(&y_pack, SYN_Y_JSON).expect("write syn_y");
    let out = dir.join("out");
    let cfg_path = dir.join("ped.toml");
    let cfg = FMR1_SEX_DEL_TOML
        .replace("{OUT}", &out.display().to_string())
        .replace("{FMR1}", &fmr1_pack.display().to_string())
        .replace("{YPACK}", &y_pack.display().to_string());
    fs::write(&cfg_path, cfg).expect("write cfg");
    run_ok(&cfg_path);

    let (m_tot, m_agg, m_meth) = count_fmr1_agg(&out, "mother");
    assert_eq!((m_tot, m_agg, m_meth), (31, 2, Some(0.05)));

    let (k_tot, k_agg, k_meth) = count_fmr1_agg(&out, "son_keep_agg");
    assert_eq!((k_tot, k_agg, k_meth), (211, 2, Some(0.90)));
    let fq =
        fs::read_to_string(out.join("son_keep_agg/reads/L0.native_basic.R1.fastq")).expect("fq");
    assert!(fq.contains("MM:Z:C+m?") && fq.contains("ML:B:C"));

    let (d_tot, d_agg, d_meth) = count_fmr1_agg(&out, "son_drop_agg");
    assert_eq!((d_tot, d_agg, d_meth), (211, 0, Some(0.95)));

    assert_eq!(copies_of(&out, "son_keep_agg", "SYN_FMR1"), 1);
    assert_eq!(copies_of(&out, "son_keep_agg", "SYN_Y"), 1);
    assert_eq!(copies_of(&out, "daughter", "SYN_FMR1"), 2);
    assert_eq!(copies_of(&out, "daughter", "SYN_Y"), 0);
    assert_eq!(copies_of(&out, "father", "TOY_STR"), 1);
    assert_eq!(copies_of(&out, "son_keep_agg", "TOY_STR"), 1);
    let tsv = fs::read_to_string(out.join("pedigree_truth.tsv")).expect("tsv");
    assert!(tsv.contains("son_keep_agg\tXY\tTOY_STR\t0\tfather\tpaternal\t.\t0\t0\t0\t0\t.\ttrue"));
}
