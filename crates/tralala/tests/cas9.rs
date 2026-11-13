//! Cas9-targeted libraries (issue #62) end to end: guides located on each haplotype, reads
//! confined to the cut-to-cut (or cut-anchored) molecules, truth untouched.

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

fn revcomp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// A left guide (forward, PAM to the right) in the 5' flank and a right guide (minus strand,
/// PAM to the left) in the 3' flank of the toy locus (chrT:2000-2060, flank 300), each unique.
/// Returns the guides and their cuts on the reference.
fn guides() -> ([String; 2], [usize; 2]) {
    let fa = fs::read_to_string(root().join("fixtures/toy/toy.fa")).unwrap();
    let s: String = fa.lines().skip(1).collect::<String>().to_ascii_uppercase();
    let once = |g: &str| s.matches(g).count() + s.matches(&revcomp(g)).count() == 1;
    let i = (1700..1977)
        .find(|&i| &s[i + 21..i + 23] == "GG" && once(&s[i..i + 20]))
        .unwrap();
    let j = (2063..2340)
        .find(|&j| &s[j - 3..j - 1] == "CC" && once(&s[j..j + 20]))
        .unwrap();
    (
        [s[i..i + 20].to_string(), revcomp(&s[j..j + 20])],
        [i + 17, j + 3],
    )
}

fn run(tag: &str, library: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-cas9-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let text = format!(
        r#"[run]
seed = 5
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
  [[locus.haplotype]]
  copy = 1
  lengths = {{ aag = 8 }}
  [[locus.haplotype]]
  copy = 2
  lengths = {{ aag = 18 }}
[[library]]
adapters = ["native_basic"]
{library}"#,
        out.display().to_string(),
    );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["simulate", dir.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, library: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, library, threads);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn err(tag: &str, library: &str) -> String {
    let (o, _) = run(tag, library, 1);
    assert!(!o.status.success(), "{tag} succeeded");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn rows(out: &Path) -> Vec<Vec<String>> {
    let tsv = fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv")).unwrap();
    tsv.lines()
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

fn lib(mode: &str, extra: &str) -> String {
    let (g, _) = guides();
    format!(
        "kind = \"cas9\"\nguides = [{:?}, {:?}]\nmode = \"{mode}\"\nreads = 400\n{extra}",
        g[0], g[1]
    )
}

#[test]
fn both_ends_reads_stay_between_the_cuts_and_truth_is_untouched() {
    let (_, cuts) = guides();
    let wgs = ok("wgs", "kind = \"wgs\"\ncoverage = 2.0\n", 1);
    let out = ok("both", &lib("both_ends", ""), 1);
    for f in ["haplotypes.fa", "truth.json"] {
        assert_eq!(
            fs::read(wgs.join(f)).unwrap(),
            fs::read(out.join(f)).unwrap(),
            "{f}"
        );
    }
    let r = rows(&out);
    assert_eq!(r.len(), 400);
    // Haplotype = reference [1700, ...): the left cut is the same offset on every haplotype.
    let left = (cuts[0] - 1700) as u64;
    for row in &r {
        let (s, e): (u64, u64) = (row[3].parse().unwrap(), row[4].parse().unwrap());
        assert!(s >= left && e > s, "{row:?}");
        assert_eq!(row[10], ".");
    }
    assert!(r.iter().any(|row| row[3] == left.to_string()));
}

#[test]
fn one_end_with_off_target_is_independent_of_threads() {
    let l = lib(
        "one_end",
        "length = { mean = 250, sd = 60 }\noff_target_fraction = 0.25\n",
    );
    let (x, y) = (ok("t1", &l, 1), ok("t4", &l, 4));
    for f in [
        "reads/L0.native_basic.R1.fastq",
        "reads/L0.native_basic.manifest.tsv",
    ] {
        assert_eq!(
            fs::read(x.join(f)).unwrap(),
            fs::read(y.join(f)).unwrap(),
            "{f}"
        );
    }
    let r = rows(&x);
    assert_eq!(r.len(), 400);
    let off = r.iter().filter(|row| row[10] == "off_target").count();
    assert_eq!(off, 100);
    assert!(
        r.iter()
            .all(|row| row[10] == "." || row[10] == "off_target")
    );
}

#[test]
fn guide_and_config_errors() {
    let missing = "kind = \"cas9\"\nguides = [\"ACGTACGTACGTACGTACGT\", \"ACGTACGTACGTACGTACGA\"]\n\
                   mode = \"both_ends\"\nreads = 10\n";
    let e = err("missing", missing);
    assert!(
        e.contains("ACGTACGTACGTACGTACGT") && e.contains("matches 0 times"),
        "{e}"
    );
    let e = err("nolen", &lib("one_end", ""));
    assert!(e.contains("one_end needs length"), "{e}");
    let e = err("frac", &lib("both_ends", "off_target_fraction = 1.5\n"));
    assert!(e.contains("off_target_fraction"), "{e}");
    let e = err(
        "short",
        &lib("both_ends", "").replace("guides = [\"", "guides = [\"A"),
    );
    assert!(e.contains("20-nt protospacer"), "{e}");
    let e = err(
        "neither",
        "kind = \"cas9\"\nmode = \"both_ends\"\nreads = 10\n",
    );
    assert!(e.contains("exactly one of guides or cuts"), "{e}");
    let e = err("both", &lib("both_ends", "cuts = \"x.bed\"\n"));
    assert!(e.contains("exactly one of guides or cuts"), "{e}");
}

fn dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("tralala-cas9-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn cuts_bed_matches_guides_and_hashes_bed() {
    let (_, c) = guides();
    let d = dir("cuts-ok");
    let bed = d.join("cuts.bed");
    fs::write(
        &bed,
        format!("# panel cuts\nchrT\t{}\t{}\tTOY_STR\n", c[0], c[1]),
    )
    .unwrap();

    let via_guides = ok("via-guides", &lib("both_ends", ""), 1);
    let cut_lib = format!(
        "kind = \"cas9\"\ncuts = {:?}\nmode = \"both_ends\"\nreads = 400\n",
        bed.display().to_string()
    );
    let via_cuts = ok("via-cuts", &cut_lib, 1);
    let strip_id =
        |p: &Path| -> Vec<Vec<String>> { rows(p).into_iter().map(|r| r[1..].to_vec()).collect() };
    assert_eq!(strip_id(&via_guides), strip_id(&via_cuts));
    let bases = |p: &Path| -> Vec<String> {
        fs::read_to_string(p.join("reads/L0.native_basic.R1.fastq"))
            .unwrap()
            .lines()
            .enumerate()
            .filter(|(i, _)| i % 4 != 0)
            .map(|(_, l)| l.to_string())
            .collect()
    };
    assert_eq!(bases(&via_guides), bases(&via_cuts));

    let prov = |p: &Path| -> serde_json::Value {
        serde_json::from_slice(&fs::read(p.join("provenance.json")).unwrap()).unwrap()
    };
    let p1 = prov(&via_cuts);
    assert!(p1["inputs"]["cuts/0"].as_str().is_some(), "{p1}");
    fs::write(&bed, format!("# edited\nchrT\t{}\t{}\n", c[0], c[1])).unwrap();
    let p2 = prov(&ok("via-cuts2", &cut_lib, 1));
    assert_ne!(p1["fingerprint"], p2["fingerprint"]);
}

#[test]
fn cuts_bed_gives_each_locus_its_own_pair() {
    let d = dir("cuts-two");
    let pack1 = fs::read_to_string(root().join("fixtures/toy/toy.pack.json")).unwrap();
    let pack2 = pack1
        .replace("\"TOY_STR\"", "\"TOY_STR2\"")
        .replace("2000", "4000")
        .replace("2060", "4060");
    let pack2_path = d.join("toy2.pack.json");
    fs::write(&pack2_path, pack2).unwrap();
    let bed = d.join("two.bed");
    fs::write(&bed, "chrT\t1800\t2200\tl1\nchrT\t3850\t4210\tl2\n").unwrap();
    let out = d.join("out");
    let cfg = format!(
        "[run]\nseed = 5\nout_dir = {:?}\n[reference.toy]\nfasta = \"fixtures/toy/toy.fa\"\n\
         [sample]\nbuild = \"toy\"\nsex = \"XX\"\n\
         [[locus]]\npack = \"fixtures/toy/toy.pack.json\"\nflank_bp = 300\n\
         [[locus.haplotype]]\ncopy = 1\nlengths = {{ aag = 8 }}\n\
         [[locus.haplotype]]\ncopy = 2\nlengths = {{ aag = 8 }}\n\
         [[locus]]\npack = {:?}\nflank_bp = 300\n\
         [[locus.haplotype]]\ncopy = 1\nlengths = {{ aag = 10 }}\n\
         [[locus.haplotype]]\ncopy = 2\nlengths = {{ aag = 10 }}\n\
         [[library]]\nkind = \"cas9\"\ncuts = {:?}\nmode = \"both_ends\"\nreads = 200\n\
         adapters = [\"native_basic\"]\n",
        out.display().to_string(),
        pack2_path.display().to_string(),
        bed.display().to_string(),
    );
    fs::write(d.join("two.toml"), cfg).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["simulate", d.join("two.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let r = rows(&out);
    assert_eq!(r.len(), 200);
    for row in &r {
        let min_start = if row[1].starts_with("TOY_STR.") {
            100
        } else {
            150
        };
        assert!(row[3].parse::<u64>().unwrap() >= min_start, "{row:?}");
    }
}

#[test]
fn cuts_bed_hard_errors() {
    let d = dir("cuts-err");
    let cases = [
        ("malformed", "chrT\t1800\n", "line 1"),
        ("order", "chrT\t2200\t1800\n", "start < end"),
        ("contig", "chrNoSuch\t1800\t2200\n", "chrNoSuch"),
        ("none", "chrT\t100\t200\n", "0 intervals overlap"),
        (
            "several",
            "chrT\t1800\t2200\nchrT\t1850\t2250\n",
            "2 intervals overlap",
        ),
        ("in-left", "chrT\t2010\t2200\n", "inside the repeat"),
        ("in-right", "chrT\t1800\t2050\n", "inside the repeat"),
        ("outside", "chrT\t1650\t2200\n", "flank_bp"),
    ];
    for (name, body, needle) in cases {
        let bed = d.join(format!("{name}.bed"));
        fs::write(&bed, body).unwrap();
        let l = format!(
            "kind = \"cas9\"\ncuts = {:?}\nmode = \"both_ends\"\nreads = 10\n",
            bed.display().to_string()
        );
        let e = err(name, &l);
        assert!(e.contains(needle), "{name}: expected {needle:?} in {e}");
    }
}
