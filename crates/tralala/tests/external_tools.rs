//! Real PBSIM3 (single pass, and multi-pass + `ccs`) and ReSeq2 through `tralala simulate` on the toy fixture
//! (issues #21, #22).
//!
//! `#[ignore]`d: plain `make test` skips them, `make test-external` (and the CI `external` job)
//! runs them with `--run-ignored only`, where a missing tool, model or profile is a failure, not a
//! skip. Inputs: `pbsim`, `ccs`, `samtools` and `reseq2` on PATH, `TRALALA_PBSIM3_MODEL`
//! (ERRHMM-SEQUEL.model), `TRALALA_PBSIM3_ONT_MODEL` (QSHMM-ONT-HQ.model), `TRALALA_RESEQ2_PROFILE`
//! (a `.reseq` profile) and `TRALALA_RESEQ2_IPF` (its `.ipf`).

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    clippy::panic,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn need_env(var: &str) -> String {
    let v =
        std::env::var(var).unwrap_or_else(|_| panic!("{var} is not set (see docs/adapters.md)"));
    assert!(Path::new(&v).is_file(), "{var}={v} is not a file");
    v
}

fn need_tool(exe: &str, probe: &[&str]) {
    let ok = Command::new(exe).args(probe).output().is_ok();
    assert!(ok, "{exe} not found on PATH (see docs/adapters.md)");
}

/// The shipped adapter TOML with its `params = {...}` line replaced.
fn adapter_with(dir: &Path, id: &str, params: &str) {
    let text = fs::read_to_string(root().join(format!("adapters/{id}.toml"))).unwrap();
    let mut n = 0;
    let out: Vec<String> = text
        .lines()
        .map(|l| {
            if l.starts_with("params") {
                n += 1;
                format!("params = {{ {params} }}")
            } else {
                l.to_string()
            }
        })
        .collect();
    assert_eq!(n, 1, "{id}.toml: expected one params line");
    fs::write(dir.join(format!("{id}.toml")), out.join("\n") + "\n").unwrap();
}

/// Toy run (flanks widened to 1900 bp, haplotypes ~3.9 kb) with one adapter; returns out dir.
fn run(tag: &str, adapters: &Path, adapter: &str, threads: u32) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-ext-{tag}-{}", std::process::id()));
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
        .replace("flank_bp = 300", "flank_bp = 1900")
        .replace("[\"native_basic\", \"fake\"]", &format!("[\"{adapter}\"]"));
    assert!(text.contains(&format!("[\"{adapter}\"]")) && text.contains("1900"));
    let cfg = dir.join("run.toml");
    fs::write(&cfg, text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", cfg.to_str().unwrap(), "--adapters"])
        .arg(adapters)
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn fasta(p: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut m = BTreeMap::<String, Vec<u8>>::new();
    let mut name = String::new();
    for line in fs::read_to_string(p).unwrap().lines() {
        if let Some(n) = line.strip_prefix('>') {
            n.clone_into(&mut name);
        } else {
            m.entry(name.clone()).or_default().extend(line.bytes());
        }
    }
    m
}

fn fastq(p: &Path) -> Vec<(String, Vec<u8>)> {
    let text = fs::read_to_string(p).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    lines
        .chunks(4)
        .map(|c| {
            (
                c[0][1..].split('\t').next().unwrap().to_string(),
                c[1].as_bytes().to_vec(),
            )
        })
        .collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// How many of the read's 11-mers occur in `window` (both already in read orientation).
fn kmer_hits(read: &[u8], window: &[u8]) -> usize {
    let set: BTreeSet<&[u8]> = window.windows(11).collect();
    read.windows(11).filter(|k| set.contains(k)).count()
}

/// What `check_traceable` counted.
struct Trace {
    reads: usize,
    unplaced: usize,
    /// Reads whose two template ends match their origin exactly for 11 bases (catches off-by-one).
    exact_ends: usize,
}

/// Checks every read against its manifest row: one row per read, origin inside the haplotype,
/// and R1 (R2 on the opposite strand) sharing at least 10 % of its 11-mers with that span on its
/// own strand, and more than on the other strand.
fn check_traceable(out: &Path, adapter: &str) -> Trace {
    let haps = fasta(&out.join("haplotypes.fa"));
    let reads = out.join("reads");
    let r1 = fastq(&reads.join(format!("L0.{adapter}.R1.fastq")));
    let r2_path = reads.join(format!("L0.{adapter}.R2.fastq"));
    let r2 = r2_path.is_file().then(|| fastq(&r2_path));
    let tsv = fs::read_to_string(reads.join(format!("L0.{adapter}.manifest.tsv"))).unwrap();
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), r1.len(), "{adapter}: one manifest row per read");
    assert!(!r1.is_empty(), "{adapter}: no reads");
    let mut trace = Trace {
        reads: r1.len(),
        unplaced: 0,
        exact_ends: 0,
    };
    for (i, ((name, seq), row)) in r1.iter().zip(&rows).enumerate() {
        assert_eq!(name, row[0], "{adapter}: manifest order");
        assert!(name.starts_with("tll:") && name.contains(row[1]), "{name}");
        let hap = &haps[row[1]];
        if row[3] == "." {
            trace.unplaced += 1;
            continue;
        }
        let (start, end): (usize, usize) = (row[3].parse().unwrap(), row[4].parse().unwrap());
        assert!(
            start < end && end <= hap.len(),
            "{adapter} {name}: span {start}-{end} outside haplotype"
        );
        let fwd = hap[start..end].to_vec();
        let (w1, w2) = match row[5] {
            "+" => (fwd.clone(), revcomp(&fwd)),
            "-" => (revcomp(&fwd), fwd.clone()),
            st => panic!("{adapter} {name}: strand {st:?}"),
        };
        let check = |read: &[u8], own: &[u8], other: &[u8], mate: &str| {
            let (hits, wrong) = (kmer_hits(read, own), kmer_hits(read, other));
            let total = read.len().saturating_sub(10);
            assert!(
                hits * 10 >= total && hits > wrong,
                "{adapter} {name} {mate}: {hits}/{total} 11-mers on its strand, {wrong} on the other"
            );
        };
        check(seq, &w1, &w2, "R1");
        if let Some(r2) = &r2 {
            check(&r2[i].1, &w2, &w1, "R2");
        }
        // Both template ends: R1 and R2 heads when paired, R1 head and tail when single.
        let head = |r: &[u8], w: &[u8]| r.len() >= 11 && w.len() >= 11 && r[..11] == w[..11];
        let tail = |r: &[u8], w: &[u8]| {
            r.len() >= 11 && w.len() >= 11 && r[r.len() - 11..] == w[w.len() - 11..]
        };
        let other_end = r2.as_ref().map_or(tail(seq, &w1), |r2| head(&r2[i].1, &w2));
        trace.exact_ends += usize::from(head(seq, &w1) && other_end);
    }
    trace
}

fn read_files(out: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut m = BTreeMap::new();
    for e in fs::read_dir(out.join("reads")).unwrap() {
        let p = e.unwrap().path();
        m.insert(
            p.file_name().unwrap().to_string_lossy().into_owned(),
            fs::read(&p).unwrap(),
        );
    }
    m.insert(
        "haplotypes.fa".into(),
        fs::read(out.join("haplotypes.fa")).unwrap(),
    );
    m
}

/// `(header, seq, qual)` of every record in a plain or gzipped FASTQ (header: name and any tags).
fn fastq_full(p: &Path) -> Vec<(String, String, String)> {
    let bytes = fs::read(p).unwrap();
    let mut text = String::new();
    if p.extension().is_some_and(|e| e == "gz") {
        std::io::Read::read_to_string(
            &mut flate2::read::MultiGzDecoder::new(&bytes[..]),
            &mut text,
        )
        .unwrap();
    } else {
        text = String::from_utf8(bytes).unwrap();
    }
    let lines: Vec<&str> = text.lines().collect();
    lines
        .chunks(4)
        .map(|c| (c[0][1..].to_string(), c[1].to_string(), c[3].to_string()))
        .collect()
}

/// One recorded argv; paths under `out_dir` are relative to it (issue #38), so rejoin them.
fn recorded_argv(argv: &serde_json::Value, root: &Path) -> Vec<String> {
    let token = |a: &str| {
        if a.starts_with("work/") {
            root.join(a).display().to_string()
        } else {
            a.to_string()
        }
    };
    argv.as_array()
        .unwrap()
        .iter()
        .map(|a| token(a.as_str().unwrap()))
        .collect()
}

/// G13 (redefined, issue #21): rerun PBSIM3 directly with the argv tralala recorded for each
/// haplotype (only `--prefix` moved) and require tralala's reads to be the tool's reads, in order,
/// byte-equal in sequence and quality, with `orig_name` mapping tralala's names back.
fn check_passthrough(out: &Path, adapter: &str) {
    let prov: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).unwrap()).unwrap();
    let entry = prov["reads"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["adapter"] == adapter)
        .expect("provenance entry for the adapter");
    let root = Path::new(prov["out_dir"].as_str().unwrap());
    let ours = fastq_full(&out.join(format!("reads/L0.{adapter}.R1.fastq")));
    let tsv = fs::read_to_string(out.join(format!("reads/L0.{adapter}.manifest.tsv"))).unwrap();
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    let mut checked = 0;
    for (h, argv) in entry["argv"].as_array().unwrap().iter().enumerate() {
        let mut argv = recorded_argv(argv, root);
        let direct = out.join(format!("g13-direct-{h}"));
        fs::create_dir_all(&direct).unwrap();
        let i = argv.iter().position(|a| a == "--prefix").unwrap() + 1;
        argv[i] = direct.join("sim").display().to_string();
        let o = Command::new(&argv[0])
            .args(&argv[1..])
            .current_dir(&direct)
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "direct pbsim: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        let theirs = fastq_full(&direct.join("sim_0001.fq.gz"));
        let hap = argv
            .iter()
            .find(|a| Path::new(a).extension().is_some_and(|e| e == "fa"))
            .unwrap();
        let hap = Path::new(hap).file_stem().unwrap().to_str().unwrap();
        let mine: Vec<(String, String, String)> = ours
            .iter()
            .zip(&rows)
            .filter(|(_, r)| r[1] == hap)
            .map(|((_, s, q), r)| (r[2].to_string(), s.clone(), q.clone()))
            .collect();
        assert!(!theirs.is_empty(), "{hap}: direct run made no reads");
        assert_eq!(
            mine, theirs,
            "{hap}: tralala reads differ from a direct PBSIM3 run"
        );
        checked += theirs.len();
    }
    assert!(checked > 0, "G13 compared no reads");
}

fn adapters_dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("tralala-ext-adapters-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

#[test]
#[ignore = "needs pbsim (PBSIM3 3.0.5) and TRALALA_PBSIM3_MODEL; run: make test-external"]
fn pbsim3_reads_trace_to_their_haplotype() {
    need_tool("pbsim", &[]);
    let model = need_env("TRALALA_PBSIM3_MODEL");
    let dir = adapters_dir("pbsim3");
    adapter_with(
        &dir,
        "pbsim3_clr",
        &format!(
            "model = {model:?}, length_mean = \"2000\", length_sd = \"800\", accuracy_mean = \"0.99\""
        ),
    );
    let a = run("pb-a", &dir, "pbsim3_clr", 1);
    let t = check_traceable(&a, "pbsim3_clr");
    assert_eq!(t.unplaced, 0, "every PBSIM3 read has a MAF origin");
    assert!(
        t.reads >= 20,
        "{} reads for 10x over two ~3.9 kb haplotypes",
        t.reads
    );
    // Per-read accuracy varies (single pass), so only a third must match at both ends.
    eprintln!(
        "pbsim3: {} of {} reads match both ends exactly",
        t.exact_ends, t.reads
    );
    assert!(
        t.exact_ends * 3 >= t.reads,
        "{} of {} ends exact",
        t.exact_ends,
        t.reads
    );
    check_passthrough(&a, "pbsim3_clr");
    let b = run("pb-b", &dir, "pbsim3_clr", 3);
    assert_eq!(
        read_files(&a),
        read_files(&b),
        "PBSIM3 rerun is byte-identical"
    );
}

#[test]
#[ignore = "needs pbsim (PBSIM3 3.0.5) and TRALALA_PBSIM3_ONT_MODEL; run: make test-external"]
fn pbsim3_ont_reads_trace_and_carry_qualities() {
    need_tool("pbsim", &[]);
    let model = need_env("TRALALA_PBSIM3_ONT_MODEL");
    let dir = adapters_dir("pbsim3_ont");
    // Shorter reads than the shipped 18233 so the ~3.9 kb toy haplotypes give >= 20 reads.
    adapter_with(
        &dir,
        "pbsim3_ont",
        &format!(
            "model = {model:?}, length_mean = \"2000\", length_sd = \"800\", length_min = \"100\", \
             length_max = \"1000000\", accuracy_mean = \"0.95\", difference_ratio = \"39:24:36\""
        ),
    );
    let a = run("ont-a", &dir, "pbsim3_ont", 1);
    let t = check_traceable(&a, "pbsim3_ont");
    assert_eq!(t.unplaced, 0, "every PBSIM3 read has a MAF origin");
    assert!(
        t.reads >= 20,
        "{} reads for 10x over two ~3.9 kb haplotypes",
        t.reads
    );
    let quals = fastq_full(&a.join("reads/L0.pbsim3_ont.R1.fastq"));
    assert!(
        quals.iter().any(|(_, _, q)| q.bytes().any(|b| b != b'!')),
        "QSHMM qualities are all '!'"
    );
    check_passthrough(&a, "pbsim3_ont");
    let b = run("ont-b", &dir, "pbsim3_ont", 3);
    assert_eq!(
        read_files(&a),
        read_files(&b),
        "PBSIM3 ONT rerun is byte-identical"
    );
}

#[test]
#[ignore = "needs reseq2 (ReSeq2 2.0.3), TRALALA_RESEQ2_PROFILE and _IPF; run: make test-external"]
fn reseq2_reads_trace_to_their_haplotype() {
    need_tool("reseq2", &["--version"]);
    let stats = need_env("TRALALA_RESEQ2_PROFILE");
    let ipf = need_env("TRALALA_RESEQ2_IPF");
    let dir = adapters_dir("reseq2");
    // read_len: required with read_len_param (adapters/reseq2.toml); NovaSeq 2x151 profile.
    adapter_with(
        &dir,
        "reseq2",
        &format!("stats = {stats:?}, ipf = {ipf:?}, read_len = \"151\""),
    );
    let a = run("rs-a", &dir, "reseq2", 1);
    let t = check_traceable(&a, "reseq2");
    assert!(
        t.reads >= 100,
        "{} pairs for 10x over two ~3.9 kb haplotypes",
        t.reads
    );
    assert!(
        t.unplaced * 20 <= t.reads,
        "{} of {} pairs are adapter-only",
        t.unplaced,
        t.reads
    );
    eprintln!(
        "reseq2: {} of {} pairs match both ends exactly",
        t.exact_ends, t.reads
    );
    assert!(
        t.exact_ends * 5 >= t.reads * 4,
        "{} of {} ends exact",
        t.exact_ends,
        t.reads
    );
    // sorted_exact: -j 4 writes another order, tralala sorts by name, bytes are identical.
    let b = run("rs-b", &dir, "reseq2", 4);
    assert_eq!(
        read_files(&a),
        read_files(&b),
        "ReSeq2 -j 1 vs -j 4 is byte-identical"
    );
}

#[test]
#[ignore = "needs pbsim, ccs, samtools and TRALALA_PBSIM3_MODEL; run: make test-external"]
fn pbsim3_hifi_reads_trace_to_their_haplotype() {
    need_tool("pbsim", &[]);
    need_tool("ccs", &["--version"]);
    need_tool("samtools", &["--version"]); // PBSIM3 multi-pass pipes its SAM through it
    let model = need_env("TRALALA_PBSIM3_MODEL");
    let dir = adapters_dir("hifi");
    adapter_with(
        &dir,
        "pbsim3_hifi",
        &format!(
            "model = {model:?}, pass_num = \"10\", length_mean = \"2000\", length_sd = \"800\", \
             accuracy_mean = \"0.85\", min_passes = \"3\", min_rq = \"0.99\""
        ),
    );
    let a = run("hifi-a", &dir, "pbsim3_hifi", 1);
    let t = check_traceable(&a, "pbsim3_hifi");
    assert_eq!(t.unplaced, 0, "every HiFi read has its ZMW's MAF origin");
    assert!(
        t.reads >= 10,
        "{} HiFi reads for 10x over two ~3.9 kb haplotypes",
        t.reads
    );
    eprintln!(
        "pbsim3_hifi: {} of {} reads match both ends exactly",
        t.exact_ends, t.reads
    );
    assert!(
        t.exact_ends * 2 >= t.reads,
        "{} of {} ends exact",
        t.exact_ends,
        t.reads
    );
    // HiFi-like quality: real Phred values (not PBSIM3's all-'!'), mean at least Q20.
    let reads = fastq_full(&a.join("reads/L0.pbsim3_hifi.R1.fastq"));
    let (mut sum, mut n) = (0u64, 0u64);
    for (name, _, q) in &reads {
        assert!(q.bytes().any(|b| b != b'!'), "{name}: all-'!' qualities");
        // ccs's read quality survives as a SAM tag (minimap2_hifi -y copies it; TRGT needs it).
        let rq: f64 = name
            .split_once("\trq:f:")
            .expect("rq tag")
            .1
            .parse()
            .unwrap();
        assert!(rq >= 0.99, "{name}: rq under ccs --min-rq");
        sum += q.bytes().map(|b| u64::from(b - 33)).sum::<u64>();
        n += q.len() as u64;
    }
    eprintln!("pbsim3_hifi: Phred sum {sum} over {n} bases");
    assert!(sum >= 20 * n, "mean Phred below 20: {sum} over {n} bases");
    // Declared exact: PBSIM3 is seeded and ccs has no RNG, so -j 3 must not change a byte.
    let b = run("hifi-b", &dir, "pbsim3_hifi", 3);
    assert_eq!(
        read_files(&a),
        read_files(&b),
        "PBSIM3 + ccs rerun (-j 1 vs -j 3) is byte-identical"
    );
}
