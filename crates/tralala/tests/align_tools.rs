//! Real bwa mem, minimap2 and samtools through `tralala simulate` on `HD_HTT` (region mode).
//!
//! `#[ignore]`d like `external_tools.rs`: `make test-external` (and the CI `external` job) runs
//! them, and a missing tool is a failure there. Needs `bwa` (0.7.18), `minimap2` (2.30) and
//! `samtools` (1.23) on PATH. The reference is `fixtures/htt/hg38_chr4_3054876.fa`, 40 kb of
//! `GRCh38` chr4 around HTT; the test's pack copy moves the hg38 coordinates by -3054876 to it.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    clippy::panic,
    reason = "integration test: a failed expect is the assertion"
)]

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::{expected_indel, flank_ref_start, flanks, lead_clip, manifest, net_indel, records};

const OFFSET: u64 = 3_054_876;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn tool(exe: &str, args: &[&str]) -> String {
    let o = Command::new(exe)
        .args(args)
        .output()
        .unwrap_or_else(|e| panic!("{exe} not runnable ({e}); see docs/adapters.md"));
    assert!(
        o.status.success(),
        "{exe} {args:?}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    String::from_utf8(o.stdout).unwrap()
}

/// Temp dir with the HTT pack moved onto the fixture and `adapters/` holding `native_basic` with
/// `params`, plus the shipped aligners.
fn setup(tag: &str, params: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-aln-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("adapters/aligners")).unwrap();
    let mut pack: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(root().join("packs/HD_HTT/pack.json")).unwrap())
            .unwrap();
    let b = &mut pack["builds"]["hg38"];
    for k in ["start0", "end"] {
        b[k] = (b[k].as_u64().unwrap() - OFFSET).into();
    }
    fs::write(dir.join("pack.json"), pack.to_string()).unwrap();
    fs::write(
        dir.join("adapters/native_basic.toml"),
        format!("id = \"native_basic\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ {params} }}\n"),
    )
    .unwrap();
    for e in fs::read_dir(root().join("adapters/aligners")).unwrap() {
        let p = e.unwrap().path();
        fs::copy(
            &p,
            dir.join("adapters/aligners").join(p.file_name().unwrap()),
        )
        .unwrap();
    }
    dir
}

/// Run `HD_HTT` (copy 1 at 45 CAG, copy 2 sampled, 3 kb flanks) with `native_basic` aligned by `aligner`.
fn run(dir: &Path, name: &str, aligner: &str, threads: u32, coverage: u32) -> PathBuf {
    let out = dir.join(name);
    // minimap2 reads .fastq.gz natively: its runs also cover gzip output feeding the aligner.
    let gzip = aligner.starts_with("minimap2");
    let cfg = format!(
        "[run]\nseed = 7\nout_dir = \"{}\"\nthreads = {threads}\ngzip = {gzip}\n\n\
         [reference.hg38]\nfasta = \"{}\"\n\n\
         [sample]\nbuild = \"hg38\"\nsex = \"XX\"\nname = \"htt1\"\n\n\
         [[locus]]\npack = \"{}\"\nflank_bp = 3000\n\n  [[locus.haplotype]]\n  copy = 1\n  lengths = {{ cag = 45 }}\n\n\
         [[library]]\nkind = \"wgs\"\ncoverage = {coverage}.0\nadapters = [\"native_basic\"]\n\
         align = {{ native_basic = \"{aligner}\" }}\n",
        out.display(),
        root().join("fixtures/htt/hg38_chr4_3054876.fa").display(),
        dir.join("pack.json").display(),
    );
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, cfg).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", path.to_str().unwrap(), "--adapters"])
        .arg(dir.join("adapters"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

/// samtools checks every BAM must pass; returns its primary records.
fn check_bam(out: &Path, platform: &str) -> Vec<common::Rec> {
    let bam = out.join("reads/L0.native_basic.bam");
    let bam = bam.to_str().unwrap();
    tool("samtools", &["quickcheck", bam]);
    let idx = tool("samtools", &["idxstats", bam]);
    assert!(idx.starts_with("chr4\t40090\t"), "idxstats: {idx}");
    let header = tool("samtools", &["view", "-H", "--no-PG", bam]);
    assert!(header.contains("SO:coordinate"), "{header}");
    assert!(
        header.contains(&format!("@RG\tID:L0.native_basic\tSM:htt1\tPL:{platform}")),
        "{header}"
    );
    assert!(!header.contains("@PG"), "no @PG: {header}");
    let sq: Vec<&str> = header.lines().filter(|l| l.starts_with("@SQ")).collect();
    assert_eq!(sq, ["@SQ\tSN:chr4\tLN:40090"]);
    let recs = records(&tool("samtools", &["view", "-F", "0x900", bam]));
    let pos: Vec<u64> = recs
        .iter()
        .filter(|r| r.flag & 4 == 0)
        .map(|r| r.pos)
        .collect();
    assert!(pos.is_sorted(), "coordinate-sorted");
    recs
}

fn bam_bytes(out: &Path) -> (Vec<u8>, Vec<u8>) {
    let r = out.join("reads");
    (
        fs::read(r.join("L0.native_basic.bam")).unwrap(),
        fs::read(r.join("L0.native_basic.bam.bai")).unwrap(),
    )
}

#[test]
#[ignore = "needs bwa, samtools; run: make test-external"]
fn bwa_mem_places_paired_reads_on_the_reference() {
    let dir = setup(
        "bwa",
        "read_len = \"150\", fragment_mean = \"400\", fragment_sd = \"50\", error_rate = \"0.001\", qual = \"30\"",
    );
    let out = run(&dir, "a", "bwa_mem", 1, 30);
    let recs = check_bam(&out, "ILLUMINA");
    let rows = manifest(&out, "L0.native_basic");
    let names: BTreeSet<&str> = recs.iter().map(|r| r.qname.as_str()).collect();
    assert_eq!(recs.len(), 2 * rows.len(), "both mates of every pair");
    assert_eq!(
        names,
        rows.iter().map(|r| r.read.as_str()).collect(),
        "every read present"
    );
    // Pair the mates; the leftmost mapped mate starts the template.
    let mut mates: BTreeMap<&str, Vec<&common::Rec>> = BTreeMap::new();
    for r in &recs {
        mates.entry(&r.qname).or_default().push(r);
    }
    let fl = flanks(&out);
    let (mut flank_pairs, mut placed) = (0, 0);
    for row in &rows {
        let Some(want) = flank_ref_start(&fl[&row.hap], row.span.unwrap()) else {
            continue;
        };
        flank_pairs += 1;
        let m = &mates[row.read.as_str()];
        let start = m
            .iter()
            .filter(|r| r.flag & 4 == 0 && r.rname == "chr4")
            .map(|r| r.pos - 1 - lead_clip(&r.cigar))
            .min();
        if start.is_some_and(|s| s.abs_diff(want) <= 5) {
            placed += 1;
        }
    }
    eprintln!("bwa: {placed} of {flank_pairs} flank pairs at their reference position");
    assert!(
        flank_pairs >= 100 && placed * 100 >= flank_pairs * 98,
        "{placed}/{flank_pairs}"
    );
    let b = run(&dir, "b", "bwa_mem", 4, 30);
    assert_eq!(
        bam_bytes(&out),
        bam_bytes(&b),
        "bwa: rerun with -t 4 elsewhere is byte-identical"
    );
}

#[test]
#[ignore = "needs bwa, samtools; run: make test-external"]
fn bwa_mem_markdup_only_marks_duplicates() {
    let dir = setup(
        "bwamd",
        // duplicates by design (#217), not chance coincident fragments of one seed (#219 moved those)
        "read_len = \"150\", fragment_mean = \"400\", fragment_sd = \"50\", error_rate = \"0.001\", qual = \"30\", duplicate_rate = \"0.1\"",
    );
    let key = |r: &common::Rec| {
        (
            r.qname.clone(),
            r.flag & !0x400,
            r.mapq,
            r.pos,
            r.cigar.clone(),
        )
    };
    let plain: BTreeSet<_> = check_bam(&run(&dir, "p", "bwa_mem", 1, 30), "ILLUMINA")
        .iter()
        .map(key)
        .collect();
    let out = run(&dir, "a", "bwa_mem_markdup", 1, 30);
    let marked = check_bam(&out, "ILLUMINA");
    assert_eq!(
        marked.iter().map(key).collect::<BTreeSet<_>>(),
        plain,
        "same reads and placements as bwa_mem"
    );
    assert!(
        marked
            .iter()
            .filter(|r| r.flag & 1 != 0)
            .all(|r| r.tags.iter().any(|t| t.starts_with("ms:i:"))),
        "fixmate -m ran (ms:i: is fixmate's, bwa writes MC itself)"
    );
    let dups = marked.iter().filter(|r| r.flag & 0x400 != 0).count();
    eprintln!(
        "bwa_mem_markdup: {dups} of {} records flagged 0x400",
        marked.len()
    );
    assert!(dups > 0, "markdup flagged the duplicate_rate copies");
    let b = run(&dir, "b", "bwa_mem_markdup", 4, 30);
    assert_eq!(
        bam_bytes(&out),
        bam_bytes(&b),
        "rerun with -t 4 elsewhere is byte-identical"
    );
}

#[test]
#[ignore = "needs minimap2, samtools; run: make test-external"]
fn minimap2_shows_the_expanded_allele_as_an_insertion() {
    let dir = setup(
        "mm2",
        "read_len = \"1500\", error_rate = \"0.001\", qual = \"30\"",
    );
    let out = run(&dir, "a", "minimap2_hifi", 1, 20);
    let recs = check_bam(&out, "ILLUMINA");
    let rows = manifest(&out, "L0.native_basic");
    assert_eq!(recs.len(), rows.len(), "every read present once");
    let by_name: BTreeMap<&str, &common::Rec> =
        recs.iter().map(|r| (r.qname.as_str(), r)).collect();
    let fl = flanks(&out);
    let (mut flank, mut flank_ok, mut spanning, mut spanning_ok) = (0, 0, 0, 0);
    for row in &rows {
        let r = by_name[row.read.as_str()];
        let span = row.span.unwrap();
        let blocks = &fl[&row.hap];
        // Reads clipped short at a haplotype end (seen: 7 bp) are below map-hifi's reach.
        let long = span.1 - span.0 >= 500;
        if let Some(want) = flank_ref_start(blocks, span).filter(|_| long) {
            flank += 1;
            let ok = r.flag & 4 == 0 && (r.pos - 1 - lead_clip(&r.cigar)).abs_diff(want) <= 5;
            flank_ok += usize::from(ok);
        }
        // Reads covering the whole repeat and 100 bp of each flank carry the allele's net indel.
        let (f5_end, f3_start) = (blocks[0].1, blocks[blocks.len() - 1].0);
        if span.0 + 100 <= f5_end && f3_start + 100 <= span.1 && r.flag & 4 == 0 {
            spanning += 1;
            spanning_ok += usize::from(net_indel(&r.cigar) == expected_indel(blocks));
        }
    }
    let c1 = &fl[&rows.iter().find(|r| r.hap.contains(".c1.")).unwrap().hap];
    assert_eq!(expected_indel(c1), 78, "45 CAG vs hg38's 19 is +78 bp");
    eprintln!(
        "minimap2: {flank_ok}/{flank} flank reads placed, {spanning_ok}/{spanning} spanning reads with the expected indel"
    );
    assert!(
        flank >= 10 && flank_ok * 100 >= flank * 98,
        "{flank_ok}/{flank}"
    );
    assert!(
        spanning >= 10 && spanning_ok * 10 >= spanning * 9,
        "{spanning_ok}/{spanning}"
    );
    let b = run(&dir, "b", "minimap2_hifi", 4, 20);
    assert_eq!(
        bam_bytes(&out),
        bam_bytes(&b),
        "minimap2: rerun with -t 4 elsewhere is byte-identical"
    );
}
