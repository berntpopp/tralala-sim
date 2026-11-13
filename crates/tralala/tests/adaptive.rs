//! Adaptive sampling on `wgs` libraries (issue #63): off-target reads are cut to a rejection
//! length, on-target reads kept whole, deterministically for any `--threads`.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run (locus chrT:2000-2060, flank 300) with one `wgs` library on `adapter`, from an
/// adapters directory with `native_basic` (paired), a single-end native simulator `native_se`
/// (200 bp reads) and `blind`, a command adapter whose origin is `haplotype_only`.
fn run(tag: &str, adapter: &str, extra: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-adaptive-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    let adapters = dir.join("adapters");
    fs::create_dir_all(&adapters).unwrap();
    fs::copy(
        root().join("adapters/native_basic.toml"),
        adapters.join("native_basic.toml"),
    )
    .unwrap();
    let fake = fs::read_to_string(root().join("adapters/fake.toml")).unwrap();
    let blind = fake[..fake.find("[origin]").unwrap()]
        .replace("id          = \"fake\"", "id = \"blind\"")
        .replace(
            "\"../fixtures/fake-sim.sh\"",
            &format!(
                "{:?}",
                root().join("fixtures/fake-sim.sh").display().to_string()
            ),
        )
        + "[origin]\nkind = \"haplotype_only\"\n";
    fs::write(adapters.join("blind.toml"), blind).unwrap();
    fs::write(
        adapters.join("native_se.toml"),
        "id = \"native_se\"\nplatform = \"ont\"\nkind = \"native\"\n\
         params = { read_len = \"200\", error_rate = \"0.01\", qual = \"10\" }\n",
    )
    .unwrap();
    let out = dir.join("out");
    let text = format!(
        r#"[run]
seed = 3
out_dir = {:?}
threads = {threads}
[reference.toy]
fasta = "fixtures/toy/toy.fa"
[sample]
build = "toy"
sex = "XX"
[[locus]]
pack = "fixtures/toy/toy.pack.json"
flank_bp = 300
[[library]]
kind = "wgs"
coverage = 60.0
adapters = ["{adapter}"]
{extra}"#,
        out.display().to_string(),
    );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args([
            "simulate",
            dir.join("run.toml").to_str().unwrap(),
            "--adapters",
            adapters.to_str().unwrap(),
        ])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, extra: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, "native_se", extra, threads);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn err(tag: &str, adapter: &str, extra: &str) -> String {
    let (o, _) = run(tag, adapter, extra, 1);
    assert!(!o.status.success(), "{tag}: run should fail");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

const ADAPTIVE: &str = "adaptive = { buffer_bp = 20, reject_len = { mean = 50, sd = 0 } }\n";

#[test]
fn off_target_reads_are_cut_on_target_kept() {
    let out = ok("cut", ADAPTIVE, 1);
    let tsv = fs::read_to_string(out.join("reads/L0.native_se.manifest.tsv")).unwrap();
    let fq = fs::read_to_string(out.join("reads/L0.native_se.R1.fastq")).unwrap();
    let lens: Vec<usize> = fq.lines().skip(1).step_by(4).map(str::len).collect();
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), lens.len());
    let fa = fs::read_to_string(out.join("haplotypes.fa")).unwrap();
    let mut haps = std::collections::BTreeMap::new();
    for rec in fa.split('>').skip(1) {
        let (name, seq) = rec.split_once('\n').unwrap();
        haps.insert(name, seq.lines().map(str::len).sum::<usize>() as u64);
    }
    let (mut cut, mut kept) = (0, 0);
    for (r, len) in rows.iter().zip(lens) {
        let (s, e): (u64, u64) = (r[3].parse().unwrap(), r[4].parse().unwrap());
        // Locus interval [300, len - 300) ± 20 on each haplotype (flank 300).
        let end = haps[r[1]] - 300;
        let near = s < end + 20 && e > 280;
        if r[10] == "adaptive_reject" {
            assert!(!near, "{r:?}");
            assert_eq!((len, e - s), (50, 50), "{r:?}");
            cut += 1;
        } else {
            // Kept whole: on target, or no longer than the rejection length (template end).
            assert_eq!((r[10], len as u64), (".", e - s), "{r:?}");
            assert!(near || len <= 50, "{r:?}");
            kept += usize::from(len == 200);
        }
    }
    assert!(cut > 10 && kept > 10, "{cut} {kept}");
}

#[test]
fn adaptive_is_independent_of_threads() {
    let (a, b) = (ok("t1", ADAPTIVE, 1), ok("t4", ADAPTIVE, 4));
    for f in ["L0.native_se.R1.fastq", "L0.native_se.manifest.tsv"] {
        assert_eq!(
            fs::read(a.join("reads").join(f)).unwrap(),
            fs::read(b.join("reads").join(f)).unwrap(),
            "{f}"
        );
    }
}

#[test]
fn adaptive_errors() {
    let e = err("paired", "native_basic", ADAPTIVE);
    assert!(e.contains("adaptive sampling needs single-end"), "{e}");
    let e = err("blind", "blind", ADAPTIVE);
    assert!(e.contains("only knows the haplotype"), "{e}");
    let bad = "adaptive = { buffer_bp = 0, reject_len = { mean = 0, sd = 0 } }\n";
    let e = err("len", "native_se", bad);
    assert!(e.contains("adaptive.reject_len"), "{e}");
}
