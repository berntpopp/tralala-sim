//! Amplicon molecule artefacts (issue #34) end to end: PCR stutter and chimeras are extra
//! template jobs carved from their parent's reads, attributed in the manifest, and absent from
//! the truth files.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::{Value, json};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The toy pack plus an amplicon assay `amp` whose primers sit in the 300 bp flanks.
fn pack(dir: &Path) -> PathBuf {
    let fa = fs::read_to_string(root().join("fixtures/toy/toy.fa")).unwrap();
    let seq: String = fa.lines().skip(1).collect();
    let rc: String = seq[2320..2344]
        .chars()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect();
    let mut p: Value = serde_json::from_str(
        &fs::read_to_string(root().join("fixtures/toy/toy.pack.json")).unwrap(),
    )
    .unwrap();
    p["assays"] = json!({ "amplicon": [{
        "name": "amp", "forward_primer": seq[1720..1744].to_ascii_uppercase(), "reverse_primer": rc,
    }]});
    p["provenance"]["/assays"] = json!([{ "source": "synthetic test primers" }]);
    // One shared path: the pack path is part of the fingerprint, hence of the read names.
    let path = dir
        .parent()
        .unwrap()
        .join(format!("tralala-artefact-{}.pack.json", std::process::id()));
    // Tests run in parallel and rewrite the same bytes: write aside, then rename atomically, so a
    // reader never sees a half-written file.
    let tmp = dir.join("pack.json.tmp");
    fs::write(&tmp, serde_json::to_string_pretty(&p).unwrap()).unwrap();
    fs::rename(&tmp, &path).unwrap();
    path
}

fn run(tag: &str, extra: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-artefact-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = format!(
        r#"[run]
seed = 11
out_dir = {:?}
threads = {threads}
[reference.toy]
fasta = "fixtures/toy/toy.fa"
[sample]
build = "toy"
sex = "XX"
[[locus]]
pack = {:?}
flank_bp = 300
  [[locus.haplotype]]
  copy = 1
  lengths = {{ aag = 8 }}
  [[locus.haplotype]]
  copy = 2
  lengths = {{ aag = 18 }}
[[library]]
kind = "amplicon"
assay = "amp"
reads = 2000
pcr = {{ e_max = 0.95, alpha = 5e-5, cycles = 25 }}
adapters = ["native_basic"]
{extra}"#,
        out.display().to_string(),
        pack(&dir).display().to_string(),
    );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, extra: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, extra, threads);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn rows(out: &Path) -> Vec<Vec<String>> {
    let tsv = fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv")).unwrap();
    assert!(
        tsv.starts_with("read_id\thap\t") && tsv.lines().next().unwrap().ends_with("\tmolecule")
    );
    tsv.lines()
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

/// Checks each row's molecule against its read name and parent; returns reads per molecule kind.
fn attribution<'r>(rows: &'r [Vec<String>], haps: &[String]) -> BTreeMap<&'r str, usize> {
    let mut kinds = BTreeMap::new();
    for r in rows {
        let kind = r[10].split(':').next().unwrap();
        *kinds.entry(kind).or_default() += 1;
        assert!(haps.contains(&r[1]), "parent {}", r[1]);
        assert!(!r[10].contains(":spacer:"), "a fixed spacer cannot slip");
        // The read name carries the molecule record, the hap column its parent.
        let record = r[0].split(':').nth(2).unwrap();
        let want = match kind {
            "." => r[1].clone(),
            "stutter" if r[10].starts_with("stutter:-1:") => format!("{}.stutter_minus", r[1]),
            "stutter" if r[10].starts_with("stutter:+1:") => format!("{}.stutter_plus", r[1]),
            "chimera" => {
                assert!(haps.contains(&r[10].split(':').nth(1).unwrap().to_string()));
                format!("{}.chimera", r[1])
            }
            _ => format!("unknown molecule {}", r[10]), // fails the assert below
        };
        assert_eq!(record, want);
    }
    kinds
}

const ARTEFACTS: &str =
    "stutter = { per_unit = 0.02, expand_fraction = 0.25 }\nchimera_rate = 0.05\n";

#[test]
fn artefacts_are_carved_attributed_and_kept_out_of_truth() {
    let plain = ok("plain", "", 1);
    let art = ok("art", ARTEFACTS, 1);
    // Truth is the same as without artefacts (truth.vcf up to its fingerprint header).
    for f in ["haplotypes.fa", "truth.json"] {
        assert_eq!(
            fs::read(plain.join(f)).unwrap(),
            fs::read(art.join(f)).unwrap(),
            "{f}"
        );
    }
    let vcf = |o: &Path| {
        let t = fs::read_to_string(o.join("truth.vcf")).unwrap();
        t.lines()
            .filter(|l| !l.starts_with("##tralala_fingerprint"))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(vcf(&plain), vcf(&art));
    assert!(
        !fs::read_to_string(art.join("haplotypes.fa"))
            .unwrap()
            .contains("stutter")
    );

    let (p, a) = (rows(&plain), rows(&art));
    assert_eq!((p.len(), a.len()), (2000, 2000), "library total");
    assert!(p.iter().all(|r| r[10] == "."));
    // Per parent haplotype, clean + artefact reads equal its PCR count without artefacts.
    let per_hap = |rs: &[Vec<String>]| {
        let mut m = BTreeMap::<String, usize>::new();
        for r in rs {
            *m.entry(r[1].clone()).or_default() += 1;
        }
        m
    };
    assert_eq!(per_hap(&p), per_hap(&a));
    let haps: Vec<String> = per_hap(&p).into_keys().collect();
    assert_eq!(haps.len(), 2);
    let kinds = attribution(&a, &haps);
    // 8 and 18 units at 2% per unit: about 15% and 30% stutter, 5% chimeras.
    assert!(kinds["stutter"] > 200 && kinds["chimera"] > 50, "{kinds:?}");
    let minus = a.iter().filter(|r| r[10].starts_with("stutter:-1")).count();
    assert!(minus > 2 * (kinds["stutter"] - minus), "contraction-biased");
}

#[test]
fn artefacts_are_independent_of_threads() {
    let (x, y) = (ok("t1", ARTEFACTS, 1), ok("t4", ARTEFACTS, 4));
    for f in [
        "reads/L0.native_basic.R1.fastq",
        "reads/L0.native_basic.R2.fastq",
        "reads/L0.native_basic.manifest.tsv",
    ] {
        assert_eq!(
            fs::read(x.join(f)).unwrap(),
            fs::read(y.join(f)).unwrap(),
            "{f}"
        );
    }
}

#[test]
fn artefact_rates_are_validated() {
    let (o, _) = run(
        "bad",
        "chimera_rate = 1.5\nstutter = { per_unit = -0.1 }\n",
        1,
    );
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success());
    assert!(
        e.contains("chimera_rate must be in [0, 1]") && e.contains("stutter.per_unit"),
        "{e}"
    );
    let (o, _) = run("key", "stutter = { rate = 0.1 }\n", 1);
    assert!(!o.status.success(), "unknown stutter key accepted");
}

#[test]
fn size_select_is_wired_and_checked() {
    // Every product is short, so a uniform scale leaves the split, and the reads, unchanged.
    let plain = ok("ss_plain", "", 1);
    let scaled = ok(
        "ss_half",
        "size_select = { min_bp = 1000000, below = 0.5 }\n",
        1,
    );
    // Read ids carry the config fingerprint; every other column must match.
    let tail =
        |o: &Path| -> Vec<Vec<String>> { rows(o).into_iter().map(|r| r[1..].to_vec()).collect() };
    assert_eq!(tail(&plain), tail(&scaled));
    // Primer-to-primer products are 618 bp (copy 1, aag 8) and 648 bp (copy 2, aag 18).
    let long = ok(
        "ss_long",
        "size_select = { min_bp = 630, below = 1e-6 }\n",
        1,
    );
    let r = rows(&long);
    assert_eq!(r.len(), 2000);
    let c2 = r.iter().filter(|r| r[1].contains(".c2.")).count();
    assert!(c2 >= 1999, "{c2} of 2000 from the long product");
    let (o, _) = run("ss_bad", "size_select = { min_bp = 0, below = 2.0 }\n", 1);
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(
        e.contains("min_bp must be > 0") && e.contains("below 2 must be in (0, 1]"),
        "{e}"
    );
}
