//! `flank_deletion` on the toy run: the haplotype loses exactly the deleted bases, the map jumps
//! over them, truth.vcf gets its own deletion record and the repeat record (REPCN) is unchanged.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run with `extra` added to copy 2 and `threads`.
fn run(tag: &str, extra: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-fdel-{tag}-{}", std::process::id()));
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
        .replace(
            "lengths = { aag = 18 }",
            &format!("lengths = {{ aag = 18 }}\n  {extra}"),
        );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(
        tag.starts_with("bad") || o.status.success(),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    (o, out)
}

fn read(p: &Path) -> String {
    fs::read_to_string(p).unwrap()
}

/// Sequence of `name` in `haplotypes.fa`.
fn hap(out: &Path, name: &str) -> String {
    let fa = read(&out.join("haplotypes.fa"));
    let rec = fa.split('>').find(|r| r.starts_with(name)).unwrap();
    rec.lines().skip(1).collect()
}

fn repeat_record(out: &Path) -> String {
    let vcf = read(&out.join("truth.vcf"));
    let rec = vcf.lines().find(|l| l.contains("STRUC=<TR>")).unwrap();
    rec.to_string()
}

#[test]
fn left_deletion_cuts_the_flank_only() {
    let (_, base) = run("base", "", 1);
    let extra = "flank_deletion = { side = \"left\", distance = 30, length = 25 }";
    let (_, del) = run("left", extra, 1);
    // flank_bp 300: the deletion is flank bases [245, 270).
    let (b, d) = (hap(&base, "TOY_STR.c2.1"), hap(&del, "TOY_STR.c2.1"));
    assert_eq!(d, format!("{}{}", &b[..245], &b[270..]));
    assert_eq!(hap(&base, "TOY_STR.c1.1"), hap(&del, "TOY_STR.c1.1"));
    assert_eq!(repeat_record(&base), repeat_record(&del), "REPCN unchanged");

    let vcf = read(&del.join("truth.vcf"));
    let rec = vcf.lines().find(|l| l.starts_with("chrT\t1945\t")).unwrap();
    let f: Vec<&str> = rec.split('\t').collect();
    assert_eq!((f[3].len(), f[4].len(), f[9]), (26, 1, "0|1"), "{rec}");
    assert_eq!(&f[3][..1], f[4]);

    let rows: Vec<Value> = serde_json::from_str(&read(&del.join("truth.json"))).unwrap();
    let map = rows[1]["map"].as_array().unwrap();
    let span = |m: &Value| (m["hap"][0].as_u64().unwrap(), m["hap"][1].as_u64().unwrap());
    let flank: Vec<(u64, u64, u64)> = map
        .iter()
        .filter_map(|m| Some((span(m).0, span(m).1, m["flank_ref_start0"].as_u64()?)))
        .collect();
    assert_eq!(flank[..2], [(0, 245, 1700), (245, 275, 1970)]);
    let fd = serde_json::json!({"side": "left", "distance": 30, "length": 25});
    assert_eq!(rows[1]["flank_deletion"], fd);
    assert!(rows[0].get("flank_deletion").is_none());
    // Gap-free map covering the whole haplotype, so reads still map back.
    for w in map.windows(2) {
        assert_eq!(span(&w[0]).1, span(&w[1]).0);
    }
    assert_eq!(span(map.last().unwrap()).1, d.len() as u64);
}

#[test]
fn right_deletion_is_thread_independent() {
    let extra = "flank_deletion = { side = \"right\", distance = 30, length = 50 }";
    let (_, one) = run("t1", extra, 1);
    let (_, four) = run("t4", extra, 4);
    for f in [
        "truth.vcf",
        "truth.json",
        "haplotypes.fa",
        "reads/L0.native_basic.R1.fastq",
    ] {
        assert_eq!(read(&one.join(f)), read(&four.join(f)), "{f}");
    }
    let vcf = read(&one.join("truth.vcf"));
    // The right flank starts at 0-based 2060; the padding base 2060 + 29 has POS 2090.
    assert!(vcf.lines().any(|l| l.starts_with("chrT\t2090\t")), "{vcf}");
}

#[test]
fn bad_deletion_fails_the_run() {
    for (tag, extra) in [
        (
            "bad-len",
            "flank_deletion = { side = \"left\", distance = 30, length = 0 }",
        ),
        (
            "bad-far",
            "flank_deletion = { side = \"right\", distance = 290, length = 20 }",
        ),
    ] {
        let (o, _) = run(tag, extra, 1);
        assert!(!o.status.success(), "{tag}");
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(err.contains("flank_deletion"), "{tag}: {err}");
    }
}
