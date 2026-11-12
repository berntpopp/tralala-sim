//! Capture/GC read thinning and paralog background reads (issue #34) on the toy run.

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

/// Toy run (`native_basic` only, 200x) with `lib` appended to its library table, `threads`, and
/// `adapters` (default the shipped ones).
fn run(tag: &str, lib: &str, threads: u32, adapters: Option<&Path>) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-thin-{tag}-{}", std::process::id()));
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
        .replace("coverage = 10.0", "coverage = 200.0") // enough flank-only reads to count
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_basic\"]",
        )
        + lib;
    assert!(text.contains("adapters = [\"native_basic\"]"));
    fs::write(dir.join("run.toml"), text).unwrap();
    let mut args = vec![
        "simulate".to_string(),
        dir.join("run.toml").display().to_string(),
    ];
    if let Some(a) = adapters {
        args.extend(["--adapters".into(), a.display().to_string()]);
    }
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(&args)
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, lib: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, lib, threads, None);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn err(tag: &str, lib: &str, adapters: Option<&Path>) -> String {
    let (o, _) = run(tag, lib, 1, adapters);
    assert!(!o.status.success(), "{tag}: run should fail");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn rows(out: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

#[test]
fn capture_thins_flank_reads_deterministically() {
    let plain = rows(&ok("plain", "", 1));
    let half = rows(&ok("half", "capture = { flank = 0.5 }\n", 1));
    // M = 1: the same reads are simulated, thinning keeps a subset of them in order.
    let names: Vec<&str> = plain.iter().map(|r| r[2].as_str()).collect();
    let kept: Vec<&str> = half.iter().map(|r| r[2].as_str()).collect();
    let mut it = names.iter();
    assert!(
        kept.iter().all(|k| it.any(|n| n == k)),
        "not an ordered subset"
    );
    // Read numbering stays dense per haplotype-ordered library: 1..=n.
    for (i, r) in half.iter().enumerate() {
        assert!(r[0].ends_with(&format!(":{}", i + 1)), "{}", r[0]);
    }
    let flank_only = |rs: &[Vec<String>]| rs.iter().filter(|r| r[6] == ".").count();
    let (p, h) = (flank_only(&plain), flank_only(&half));
    assert!(p > 50, "{p}");
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    let frac = h as f64 / p as f64;
    assert!((frac - 0.5).abs() < 0.2, "kept {h} of {p} flank reads");
    // Reads overlapping a unit average at least 0.5 and are kept more often than flank reads.
    let units = |rs: &[Vec<String>]| rs.iter().filter(|r| r[6] != ".").count();
    assert!(units(&half) * 2 >= units(&plain));

    // No flank capture: every kept read touches the repeat.
    let none = rows(&ok("none", "capture = { flank = 0.0 }\n", 1));
    assert!(!none.is_empty() && none.iter().all(|r| r[6] != "."));
}

#[test]
fn thinning_is_independent_of_threads() {
    let lib = "capture = { aag = 3.0, flank = 0.5 }\ngc = [[0.0, 0.5], [0.5, 1.0], [1.0, 0.2]]\n";
    let (a, b) = (ok("t1", lib, 1), ok("t4", lib, 4));
    for f in [
        "L0.native_basic.R1.fastq",
        "L0.native_basic.R2.fastq",
        "L0.native_basic.manifest.tsv",
    ] {
        let (x, y) = (
            fs::read(a.join("reads").join(f)),
            fs::read(b.join("reads").join(f)),
        );
        assert_eq!(x.unwrap(), y.unwrap(), "{f}");
    }
    assert!(rows(&a).len() > 10);
}

#[test]
fn paralog_reads_are_background_on_the_reference() {
    let out = ok("para", "paralogs = true\n", 1);
    let rs = rows(&out);
    let haps: BTreeSet<&str> = rs.iter().map(|r| r[1].as_str()).collect();
    assert!(haps.contains("TOY_STR.paralog1"), "{haps:?}");
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).unwrap()).unwrap();
    let p = &prov["inputs"]["paralog/TOY_STR.paralog1"];
    // [3500, 3800) ± flank_bp 300.
    assert_eq!(
        (p["start0"].as_u64(), p["end"].as_u64()),
        (Some(3200), Some(4100))
    );
    assert_eq!(p["chrom"], "chrT");
    // Paralog reads come from the reference interval, are not truth haplotypes and touch no unit.
    let truth = fs::read_to_string(out.join("truth.json")).unwrap();
    assert!(!truth.contains("paralog"));
    let reference: String = fs::read_to_string(root().join("fixtures/toy/toy.fa"))
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    let reads = fs::read_to_string(out.join("reads/L0.native_basic.R1.fastq")).unwrap();
    let lines: Vec<&str> = reads.lines().collect();
    for r in rs.iter().filter(|r| r[1] == "TOY_STR.paralog1") {
        assert_eq!(r[6], ".");
        let (s, e): (usize, usize) = (r[3].parse().unwrap(), r[4].parse().unwrap());
        assert!(e <= 900);
        let seq = lines
            .chunks(4)
            .find(|c| c[0][1..] == r[0])
            .map(|c| c[1])
            .unwrap();
        let src = &reference[3200 + s..3200 + e];
        // R1 reads the template from its 5' end on its strand (as in cli.rs).
        let target: String = if r[5] == "+" {
            src.to_owned()
        } else {
            src.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    _ => 'A',
                })
                .collect()
        };
        let mism = seq
            .bytes()
            .zip(target.bytes())
            .filter(|(a, b)| a != b)
            .count();
        assert!(mism <= 5, "{}: {mism} mismatches", r[0]);
    }
    // Without the opt-in the pack's paralogs are not simulated and not fingerprinted.
    let plain = ok("nopara", "", 1);
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(plain.join("provenance.json")).unwrap()).unwrap();
    assert!(prov["inputs"].get("paralog/TOY_STR.paralog1").is_none());
}

#[test]
fn bad_thinning_and_paralog_configs_are_errors() {
    assert!(err("seg", "capture = { nope = 0.5 }\n", None).contains("capture.nope"));
    assert!(err("neg", "capture = { aag = -1.0 }\n", None).contains("finite and >= 0"));
    assert!(err("gc", "gc = [[0.5, 1.0], [0.2, 1.0]]\n", None).contains("strictly increasing"));
    let e = err(
        "align",
        "paralogs = true\nalign = { native_basic = \"bwa_mem\" }\n",
        None,
    );
    assert!(e.contains("align = \"genome\""), "{e}");

    // Thinning is a WGS option: an amplicon library rejects the key.
    let text = "[run]\nseed = 1\nout_dir = \"x\"\n[reference.toy]\nfasta = \"f\"\n[sample]\n\
                build = \"toy\"\nsex = \"XX\"\n[[locus]]\npack = \"p\"\n[[library]]\n\
                kind = \"amplicon\"\nassay = \"a\"\nreads = 10\nadapters = [\"native_basic\"]\n\
                capture = { flank = 0.5 }\n";
    let dir = std::env::temp_dir().join(format!("tralala-thin-amp-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["validate", dir.join("run.toml").to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("capture"));

    // An adapter that only knows the haplotype cannot be thinned.
    let adapters = dir.join("adapters");
    fs::create_dir_all(&adapters).unwrap();
    let fake = fs::read_to_string(root().join("adapters/fake.toml")).unwrap();
    let cut = fake.find("[origin]").unwrap();
    let blind = fake[..cut]
        .replace("id          = \"fake\"", "id = \"native_basic\"")
        .replace(
            "\"../fixtures/fake-sim.sh\"",
            &format!(
                "{:?}",
                root().join("fixtures/fake-sim.sh").display().to_string()
            ),
        )
        + "[origin]\nkind = \"haplotype_only\"\n";
    fs::write(adapters.join("native_basic.toml"), blind).unwrap();
    let e = err("blind", "capture = { flank = 0.5 }\n", Some(&adapters));
    assert!(e.contains("only knows the haplotype"), "{e}");
}
