//! Probe-based hybrid capture (issue #64) on the toy run with a synthetic toy BED.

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

/// Toy run (`native_basic`, 200x, `flank_bp` 1500: the 5' flank is chrT [500, 2000) at hap
/// [0, 1500), the repeat starts at hap 1500) with `bed` as the probe BED and `lib` appended.
fn run(tag: &str, bed: &str, lib: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-cap-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    // The BED path is in the config (and the fingerprint): same content, same path.
    let mut h = std::hash::DefaultHasher::new();
    std::hash::Hash::hash(bed, &mut h);
    let bed_path = std::env::temp_dir().join(format!(
        "tralala-cap-{}-{:x}.bed",
        std::process::id(),
        std::hash::Hasher::finish(&h)
    ));
    fs::write(&bed_path, bed).unwrap();
    let lib = lib.replace("BED", &bed_path.display().to_string());
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("threads = 1", &format!("threads = {threads}"))
        .replace("flank_bp = 300", "flank_bp = 1500")
        .replace("coverage = 10.0", "coverage = 200.0")
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_basic\"]",
        )
        + &lib;
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", &dir.join("run.toml").display().to_string()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, bed: &str, lib: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, bed, lib, threads);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn err(tag: &str, bed: &str, lib: &str) -> String {
    let (o, _) = run(tag, bed, lib, 1);
    assert!(!o.status.success(), "{tag}: run should fail");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// `(hap:orig_name, hap_start, hap_end)` of every read.
fn rows(out: &Path) -> Vec<(String, u64, u64)> {
    fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                format!("{}:{}", f[1], f[2]),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            )
        })
        .collect()
}

const PROBES: &str = "probes = { bed = \"BED\", off_target = 0.2 }\n";

#[test]
fn on_target_reads_all_kept_off_target_thinned() {
    // A 120 bp probe at hap [100, 220) of the 5' flank.
    let bed = "track name=toy\nchrT\t600\t720\tp1\n";
    let plain = rows(&ok("plain", bed, "", 1));
    let cap = rows(&ok("cap", bed, PROBES, 1));
    let kept: BTreeSet<&str> = cap.iter().map(|r| r.0.as_str()).collect();
    let on = |&&(_, s, e): &&(String, u64, u64)| e.min(220).saturating_sub(s.max(100)) >= 60;
    let (on_t, off_t): (Vec<_>, Vec<_>) = plain.iter().partition(|r| on(r));
    assert!(on_t.len() > 50, "{}", on_t.len());
    assert!(on_t.iter().all(|r| kept.contains(r.0.as_str())));
    let off_kept = off_t.iter().filter(|r| kept.contains(r.0.as_str())).count();
    assert_eq!(off_kept + on_t.len(), cap.len(), "kept reads are a subset");
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    let frac = off_kept as f64 / off_t.len() as f64;
    assert!((frac - 0.2).abs() < 0.05, "off-target kept {frac}");
}

#[test]
fn probe_in_the_repeat_covers_the_whole_haplotype_repeat() {
    // chrT [2010, 2020) lies in the reference repeat [2000, 2060); off-target reads are dropped.
    let bed = "chrT\t2010\t2020\n";
    let lib = "probes = { bed = \"BED\", overlap = 0.5, off_target = 0.0 }\n";
    let plain = rows(&ok("rep-plain", bed, "", 1));
    let cap = rows(&ok("rep", bed, lib, 1));
    let kept: BTreeSet<&str> = cap.iter().map(|r| r.0.as_str()).collect();
    assert_ne!(cap.len(), 0);
    // Every kept read overlaps the haplotype repeat, which starts at hap 1500.
    assert!(cap.iter().all(|&(_, s, e)| s < 1600 && e > 1500), "{cap:?}");
    // Templates spanning the whole repeat (54 or 84 bp) are always on target.
    let spanning = plain.iter().filter(|&&(_, s, e)| s <= 1500 && e >= 1584);
    assert!(spanning.clone().count() > 10);
    assert!(spanning.into_iter().all(|r| kept.contains(r.0.as_str())));
}

#[test]
fn capture_is_independent_of_threads_and_fingerprinted() {
    let bed = "chrT\t600\t720\nchrT\t2010\t2020\n";
    let lib = "probes = { bed = \"BED\", off_target = 0.3 }\ngc = \"pcr\"\n";
    let (a, b) = (ok("t1", bed, lib, 1), ok("t4", bed, lib, 4));
    for f in ["L0.native_basic.R1.fastq", "L0.native_basic.manifest.tsv"] {
        let (x, y) = (
            fs::read(a.join("reads").join(f)),
            fs::read(b.join("reads").join(f)),
        );
        assert_eq!(x.unwrap(), y.unwrap(), "{f}");
    }
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(a.join("provenance.json")).unwrap()).unwrap();
    assert!(prov["inputs"]["probes/0"].as_str().is_some(), "{prov}");
}

#[test]
fn bad_probes_are_hard_errors() {
    assert!(err("short", "chrT\t5\n", PROBES).contains("line 1"));
    assert!(err("empty", "chrT\t5\t5\n", PROBES).contains("start < end"));
    assert!(err("num", "chrT\tx\t9\n", PROBES).contains("non-negative integer"));
    assert!(err("contig", "chrZ\t1\t9\n", PROBES).contains("\"chrZ\" is not in"));
    assert!(err("bounds", "chrT\t4990\t5001\n", PROBES).contains("past the contig end 5000"));
    let lib = "probes = { bed = \"BED\", overlap = 0.0, off_target = 2.0 }\n";
    let e = err("range", "chrT\t1\t9\n", lib);
    assert!(
        e.contains("probes.overlap") && e.contains("probes.off_target"),
        "{e}"
    );
    let missing = "probes = { bed = \"/nonexistent/x.bed\", off_target = 0.2 }\n";
    assert!(err("missing", "", missing).contains("/nonexistent/x.bed"));
}

/// `(hap, hap_start, hap_end)` of every read.
fn haps(out: &Path) -> Vec<(String, u64, u64)> {
    rows(out)
        .into_iter()
        .map(|(h, s, e)| (h.split(':').next().unwrap().to_owned(), s, e))
        .collect()
}

#[test]
fn background_bed_adds_reference_reads_per_interval() {
    // chrT [4000, 4800) lies past the toy locus window (3' flank ends at 3560).
    let bed = "chrT\t4000\t4400\nchrT\t4400\t4800\n";
    let lib = "background = \"BED\"\n";
    let plain = haps(&ok("bg-plain", bed, "", 1));
    let out = ok("bg", bed, lib, 1);
    let with = haps(&out);
    let is_bg = |r: &&(String, u64, u64)| r.0.starts_with("background");
    let bg: Vec<_> = with.iter().filter(is_bg).collect();
    // The two touching intervals merge into one haplotype `background1` of 800 bp.
    assert!(bg.len() > 50, "{}", bg.len());
    assert!(
        bg.iter()
            .all(|r| r.0 == "background1" && r.2 <= 800 && r.1 < r.2)
    );
    // The locus reads are those of the run without a background.
    let locus: Vec<_> = with.iter().filter(|r| !is_bg(r)).collect();
    assert_eq!(locus, plain.iter().collect::<Vec<_>>());
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).unwrap()).unwrap();
    let inputs = &prov["inputs"];
    assert!(inputs["background/0"].as_str().is_some(), "{prov}");
    let iv = &inputs["background/0/background1"];
    assert_eq!(iv["chrom"], "chrT");
    assert_eq!(
        (iv["start0"].as_u64(), iv["end"].as_u64()),
        (Some(4000), Some(4800))
    );
    // Background haplotypes carry no allele.
    let truth = fs::read_to_string(out.join("truth.json")).unwrap();
    assert!(!truth.contains("background"));
    // Bad backgrounds are hard errors.
    assert!(
        err("bg-alleles-alone", bed, "background_alleles = \"x.tsv\"\n")
            .contains("background_alleles needs background")
    );
    assert!(err("bg-contig", "chrZ\t1\t9\n", lib).contains("\"chrZ\" is not in"));
    assert!(err("bg-empty", "chrT\t5\t5\n", lib).contains("background: line 1"));
    // chrT [3500, 3600) overlaps the toy locus window (3' flank ends at 3560).
    let e = err("bg-locus", "chrT\t3500\t3600\n", lib);
    assert!(
        e.contains("chrT:3500-3600 overlaps") && e.contains("TOY_STR"),
        "{e}"
    );
}

#[test]
fn background_alleles_split_each_interval_into_two_half_coverage_copies() {
    let bed = "chrT\t4000\t4800\n";
    let al = std::env::temp_dir().join(format!("tralala-cap-alleles-{}.tsv", std::process::id()));
    // copy 1 carries 20 extra bp at chrT 4400, copy 2 is the reference
    fs::write(&al, "chrT\t4400\t4400\t.\t.\n").unwrap();
    assert!(
        err(
            "bg-al-empty",
            bed,
            &format!(
                "background = \"BED\"\nbackground_alleles = {:?}\n",
                al.display().to_string()
            )
        )
        .contains("start0 must be below end")
    );
    fs::write(&al, "chrT\t4400\t4401\tACGTACGTACGTACGTACGTA\t.\n").unwrap();
    let lib = format!(
        "background = \"BED\"\nbackground_alleles = {:?}\n",
        al.display().to_string()
    );
    let one = haps(&ok("bg-one", bed, "background = \"BED\"\n", 1));
    let out = ok("bg-al", bed, &lib, 1);
    let two = haps(&out);
    let count = |v: &[(String, u64, u64)], h: &str| v.iter().filter(|r| r.0 == h).count();
    let (c1, c2, n) = (
        count(&two, "background1.c1.1"),
        count(&two, "background1.c2.1"),
        count(&one, "background1"),
    );
    assert_eq!(count(&two, "background1"), 0);
    // each copy at half the coverage: together about the haploid background's reads (copy 1 is 20 bp longer)
    assert!(
        3 * c1 > n && 3 * c2 > n && 5 * (c1 + c2).abs_diff(n) < n,
        "{c1} {c2} {n}"
    );
    assert!(
        two.iter()
            .filter(|r| r.0 == "background1.c1.1")
            .all(|r| r.2 <= 820)
    );
    assert!(
        two.iter()
            .filter(|r| r.0 == "background1.c2.1")
            .all(|r| r.2 <= 800)
    );
    let prov = fs::read_to_string(out.join("provenance.json")).unwrap();
    assert!(prov.contains("background/0/alleles"), "{prov}");
    fs::write(&al, "chrT\t4790\t4810\tA\t.\n").unwrap();
    assert!(err("bg-al-out", bed, &lib).contains("is in no background interval"));
}

#[test]
fn background_alleles_are_truth_vcf_records() {
    let bed = "chrT\t4000\t4800\n";
    let al = std::env::temp_dir().join(format!("tralala-cap-altruth-{}.tsv", std::process::id()));
    fs::write(&al, "chrT\t4400\t4401\tACGTACGTACGTACGTACGTA\t.\n").unwrap();
    let lib = format!(
        "background = \"BED\"\nbackground_alleles = {:?}\n",
        al.display().to_string()
    );
    let out = ok("bg-al-truth", bed, &lib, 1);
    // truth.vcf: one phased record per row, AL in bp, sorted after the toy locus (chrT 4400 > its POS)
    let vcf = fs::read_to_string(out.join("truth.vcf")).unwrap();
    let rec: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    let bg = rec.last().unwrap();
    assert!(
        bg.starts_with("chrT\t4400\tchrT_4400\t") && bg.ends_with("\tGT:AL\t1|0:21,1"),
        "{bg}"
    );
    assert!(bg.contains("TRID=chrT_4400;END=4401"), "{bg}");
    let pos: Vec<u64> = rec
        .iter()
        .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
        .collect();
    assert!(pos.windows(2).all(|w| w[0] <= w[1]), "{pos:?}");
    // optional id and motif columns label the record
    fs::write(
        &al,
        "chrT\t4400\t4401\tACGTACGTACGTACGTACGTA\t.\tL9\tACGT\n",
    )
    .unwrap();
    let vcf = fs::read_to_string(ok("bg-al-id", bed, &lib, 1).join("truth.vcf")).unwrap();
    assert!(
        vcf.contains("\tL9\t") && vcf.contains("TRID=L9;END=4401;MOTIFS=ACGT"),
        "{vcf}"
    );
}
