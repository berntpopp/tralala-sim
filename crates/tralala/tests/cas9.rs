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
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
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
fn stutter_carves_molecules_and_keeps_truth_and_threads() {
    let (_, cuts) = guides();
    let st = "stutter = { per_unit = 0.02 }\n";
    let (plain, one, four) = (
        ok("st0", &lib("both_ends", ""), 1),
        ok("st1", &lib("both_ends", st), 1),
        ok("st4", &lib("both_ends", st), 4),
    );
    for f in ["haplotypes.fa", "truth.json"] {
        assert_eq!(
            fs::read(plain.join(f)).unwrap(),
            fs::read(one.join(f)).unwrap()
        );
    }
    let f = "reads/L0.native_basic.manifest.tsv";
    assert_eq!(
        fs::read(one.join(f)).unwrap(),
        fs::read(four.join(f)).unwrap()
    );
    let r = rows(&one);
    assert_eq!(r.len(), 400);
    let left = (cuts[0] - 1700) as u64;
    let minus = r
        .iter()
        .filter(|x| x[10].starts_with("stutter:-1:"))
        .count();
    let plus = r
        .iter()
        .filter(|x| x[10].starts_with("stutter:+1:"))
        .count();
    // 8 and 18 aag units at 2 % per unit: about 15 % and 30 % of each haplotype's reads.
    assert!(minus + plus > 40 && minus > 3 * plus, "{minus} {plus}");
    // The left cut sits 5' of the repeat, so a stutter molecule starts at the same offset.
    assert!(r.iter().all(|x| x[3].parse::<u64>().unwrap() >= left));
    assert!(rows(&plain).iter().all(|x| x[10] == "."));
}

#[test]
fn one_end_with_off_target_is_independent_of_threads() {
    let l = lib(
        "one_end",
        "length = { mean = 250, sd = 60 }\noff_target_fraction = 0.25\n\
         off_target_length = { mean = 250, sd = 60 }\n",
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
    let off: Vec<_> = r.iter().filter(|row| row[10] == "off_target").collect();
    assert_eq!(off.len(), 100);
    assert!(off.iter().all(|row| row[1] == "chrT" && row[6] == "."));
    assert!(
        r.iter()
            .all(|row| row[10] == "." || row[10] == "off_target")
    );
    // Exact molecule lengths (no 100 bp BIN rounding) for both on-target one_end and off-target.
    let span = |row: &Vec<String>| row[4].parse::<u64>().unwrap() - row[3].parse::<u64>().unwrap();
    assert!(
        r.iter()
            .filter(|row| row[10] == ".")
            .any(|row| span(row) % 100 != 0)
    );
    assert!(off.iter().any(|row| span(row) % 100 != 0));
    // One job per haplotype + one off-target job = 3 jobs total.
    let prov: serde_json::Value =
        serde_json::from_slice(&fs::read(x.join("provenance.json")).unwrap()).unwrap();
    assert_eq!(prov["reads"][0]["argv"].as_array().unwrap().len(), 3);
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
        "no-offlen",
        &lib("both_ends", "off_target_fraction = 0.2\n"),
    );
    assert!(e.contains("off_target_length"), "{e}");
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
    let no_tpl = ok_or_err_with_adapter("fake", &lib("both_ends", ""));
    assert!(no_tpl.contains("multi-record template mapping"), "{no_tpl}");
}

fn ok_or_err_with_adapter(adapter: &str, library: &str) -> String {
    let d = dir("bad-adapter");
    let out = d.join("out");
    let cfg = format!(
        "[run]\nseed = 5\nout_dir = {:?}\n[reference.toy]\nfasta = \"fixtures/toy/toy.fa\"\n\
         [sample]\nbuild = \"toy\"\nsex = \"XX\"\n\
         [[locus]]\npack = \"fixtures/toy/toy.pack.json\"\nflank_bp = 300\n\
         [[library]]\nadapters = [{adapter:?}]\n{library}",
        out.display().to_string(),
    );
    fs::write(d.join("run.toml"), cfg).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", d.join("run.toml").to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(!o.status.success());
    String::from_utf8_lossy(&o.stderr).into_owned()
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
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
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

fn write_multi_ref(d: &Path) -> (PathBuf, std::collections::BTreeMap<String, String>) {
    let toy: String = fs::read_to_string(root().join("fixtures/toy/toy.fa"))
        .unwrap()
        .lines()
        .skip(1)
        .collect::<String>()
        .to_ascii_uppercase();
    let short = toy[..500].to_string();
    let n_contig = "N".repeat(5000);
    let fa = d.join("multi.fa");
    fs::write(
        &fa,
        format!(">chrT\n{toy}\n>chrN\n{n_contig}\n>chrShort\n{short}\n"),
    )
    .unwrap();
    // Byte offsets: ">chrT\n" = 6; 6 + 5001 + ">chrN\n" (6) = 5013; 5013 + 5001 + ">chrShort\n" (10) = 10024.
    fs::write(
        d.join("multi.fa.fai"),
        "chrT\t5000\t6\t5000\t5001\nchrN\t5000\t5013\t5000\t5001\nchrShort\t500\t10024\t500\t501\n",
    )
    .unwrap();
    let map = std::collections::BTreeMap::from([("chrT".into(), toy), ("chrShort".into(), short)]);
    (fa, map)
}

#[test]
fn genome_wide_off_target_skips_n_weights_contigs_and_tracks_origin() {
    let d = dir("off-bg");
    let (fa, contigs) = write_multi_ref(&d);
    let bed = d.join("cuts.bed");
    fs::write(&bed, "chrT\t1800\t2200\tTOY_STR\n").unwrap();
    let run_multi = |tag: &str, threads: u32| -> PathBuf {
        let out = d.join(tag);
        let cfg = format!(
            "[run]\nseed = 11\nout_dir = {:?}\nthreads = {threads}\n\
             [reference.toy]\nfasta = {:?}\n[sample]\nbuild = \"toy\"\nsex = \"XX\"\n\
             [[locus]]\npack = \"fixtures/toy/toy.pack.json\"\nflank_bp = 300\n\
             [[locus.haplotype]]\ncopy = 1\nlengths = {{ aag = 8 }}\n\
             [[locus.haplotype]]\ncopy = 2\nlengths = {{ aag = 12 }}\n\
             [[library]]\nkind = \"cas9\"\ncuts = {:?}\nmode = \"both_ends\"\nreads = 400\n\
             off_target_fraction = 0.5\noff_target_length = {{ mean = 220, sd = 30 }}\n\
             adapters = [\"native_basic\"]\n",
            out.display().to_string(),
            fa.display().to_string(),
            bed.display().to_string(),
        );
        let cfg_p = d.join(format!("{tag}.toml"));
        fs::write(&cfg_p, cfg).unwrap();
        let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
            .args(["simulate", cfg_p.to_str().unwrap()])
            .current_dir(root())
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        out
    };
    let (t1, t4) = (run_multi("t1", 1), run_multi("t4", 4));
    assert_eq!(
        fs::read(t1.join("reads/L0.native_basic.R1.fastq")).unwrap(),
        fs::read(t4.join("reads/L0.native_basic.R1.fastq")).unwrap(),
    );
    check_off_target_manifest(&t1, &contigs);
}

fn check_off_target_manifest(out: &Path, contigs: &std::collections::BTreeMap<String, String>) {
    let prov: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("provenance.json")).unwrap()).unwrap();
    assert!(prov["inputs"]["cas9_off_target/0"].as_str().is_some());
    let fastq = fs::read_to_string(out.join("reads/L0.native_basic.R1.fastq")).unwrap();
    let lines: Vec<&str> = fastq.lines().collect();
    let rs = rows(out);
    let off: Vec<_> = rs.iter().filter(|r| r[10] == "off_target").collect();
    assert_eq!(off.len(), 200);
    let mut long_n = 0;
    for r in &off {
        assert_ne!(r[1], "chrN", "N-only contig was not skipped");
        long_n += usize::from(r[1] == "chrT");
        let (s, e): (usize, usize) = (r[3].parse().unwrap(), r[4].parse().unwrap());
        let src = &contigs[&r[1]][s..e];
        let target = if r[5] == "+" {
            src.to_string()
        } else {
            revcomp(src)
        };
        let seq = lines.chunks(4).find(|c| c[0][1..] == r[0]).unwrap()[1];
        let mism = seq
            .bytes()
            .zip(target.bytes())
            .filter(|(a, b)| a != b)
            .count();
        assert!(mism <= 10, "{mism} mismatches on {r:?}");
    }
    assert!((155..198).contains(&long_n), "chrT got {long_n}/200");
}

fn fasta_map(path: &Path) -> std::collections::BTreeMap<String, String> {
    let (mut out, mut name, mut seq) = (
        std::collections::BTreeMap::new(),
        String::new(),
        String::new(),
    );
    for line in fs::read_to_string(path).unwrap().lines() {
        if let Some(h) = line.strip_prefix('>') {
            if !name.is_empty() {
                out.insert(std::mem::take(&mut name), std::mem::take(&mut seq));
            }
            name = h.split_whitespace().next().unwrap().to_string();
        } else {
            seq.push_str(line.trim());
        }
    }
    if !name.is_empty() {
        out.insert(name, seq);
    }
    out
}

#[test]
fn cas9_with_fake_template_adapter_emits_both_strands_and_traces_origins() {
    let work = dir("fake-tpl");
    let adapters = work.join("adapters");
    fs::create_dir_all(&adapters).unwrap();
    let exe = root().join("fixtures/fake-sim.sh").display().to_string();
    let base = fs::read_to_string(root().join("adapters/fake.toml")).unwrap();
    let head = base.split("[origin]").next().unwrap();
    let fake = format!(
        "{}\ntruth = \"{{out_dir}}/fake_reads.maf\"\n\n[origin]\nkind = \"maf\"\n\n\
         [template]\nargs = [\"--template\", \"--input\", \"{{input}}\", \"--seed\", \"{{seed}}\", \
         \"--out\", \"{{out_dir}}\"]\n",
        head.replace("\"../fixtures/fake-sim.sh\"", &format!("{exe:?}"))
            .trim_end(),
    );
    fs::write(adapters.join("fake.toml"), fake).unwrap();
    let (gs, cuts) = guides();
    let run_tpl = |tag: &str, threads: u32| -> PathBuf {
        let out = work.join(tag);
        let cfg = format!(
            "[run]\nseed = 7\nout_dir = {:?}\nthreads = {threads}\n\
             [reference.toy]\nfasta = \"fixtures/toy/toy.fa\"\n[sample]\nbuild = \"toy\"\nsex = \"XX\"\n\
             [[locus]]\npack = \"fixtures/toy/toy.pack.json\"\nflank_bp = 300\n\
             [[locus.haplotype]]\ncopy = 1\nlengths = {{ aag = 8 }}\n\
             [[locus.haplotype]]\ncopy = 2\nlengths = {{ aag = 18 }}\n\
             [[library]]\nkind = \"cas9\"\nguides = [{:?}, {:?}]\nmode = \"both_ends\"\nreads = 200\n\
             off_target_fraction = 0.25\noff_target_length = {{ mean = 200, sd = 30 }}\n\
             adapters = [\"fake\"]\n",
            out.display().to_string(),
            gs[0],
            gs[1],
        );
        let cfg_p = work.join(format!("{tag}.toml"));
        fs::write(&cfg_p, cfg).unwrap();
        let res = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
            .args([
                "simulate",
                cfg_p.to_str().unwrap(),
                "--adapters",
                adapters.to_str().unwrap(),
            ])
            .current_dir(root())
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "{}",
            String::from_utf8_lossy(&res.stderr)
        );
        out
    };
    let (t1, t4) = (run_tpl("t1", 1), run_tpl("t4", 4));
    for rel in ["reads/L0.fake.R1.fastq", "reads/L0.fake.manifest.tsv"] {
        assert_eq!(
            fs::read(t1.join(rel)).unwrap(),
            fs::read(t4.join(rel)).unwrap()
        );
    }
    check_fake_template_origins(&t1, cuts[0] - 1700);
}

fn check_fake_template_origins(out: &Path, left: usize) {
    let mut seqs = fasta_map(&out.join("haplotypes.fa"));
    seqs.extend(fasta_map(&root().join("fixtures/toy/toy.fa")));
    let fq = fs::read_to_string(out.join("reads/L0.fake.R1.fastq")).unwrap();
    let fq_lines: Vec<&str> = fq.lines().collect();
    let tsv = fs::read_to_string(out.join("reads/L0.fake.manifest.tsv")).unwrap();
    let (mut plus, mut minus) = (0usize, 0usize);
    for line in tsv.lines().skip(1) {
        let row: Vec<&str> = line.split('\t').collect();
        let (start, end): (usize, usize) = (row[3].parse().unwrap(), row[4].parse().unwrap());
        if row[10] == "." {
            assert_eq!(start, left, "hap_start unchanged on {}", row[5]);
        }
        let src = seqs[row[1]][start..end].to_ascii_uppercase();
        assert!(matches!(row[5], "+" | "-"), "unexpected strand {}", row[5]);
        let want = if row[5] == "+" {
            plus += 1;
            src
        } else {
            minus += 1;
            revcomp(&src)
        };
        let got = fq_lines
            .chunks(4)
            .find(|chunk| &chunk[0][1..] == row[0])
            .unwrap()[1];
        assert_eq!(got.to_ascii_uppercase(), want, "{row:?}");
    }
    assert_eq!(plus + minus, 200);
    assert!(plus > 60 && minus > 60, "plus={plus} minus={minus}");
}
