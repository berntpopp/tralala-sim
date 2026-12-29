//! The alignment stage end to end with `fixtures/fake-align.sh` (no bwa, minimap2 or samtools):
//! wiring, the SAM lift to genome coordinates, read groups, provenance, determinism and errors.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

mod common;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::{flank_ref_start, flanks, manifest, records};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The toy run with both adapters aligned by `fake_align`, the region padded by 500 bp (so the
/// lift offset is 1500 on the 5 kb toy chromosome), edited by `edit`.
fn config(tag: &str, threads: u32, edit: impl Fn(String) -> String) -> (PathBuf, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-align-{tag}-{}", std::process::id()));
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
        .replace("[sample]", "align_pad_bp = 500\n\n[sample]")
        .replace("sex   = \"XX\"", "sex   = \"XX\"\nname  = \"toy1\"")
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_basic\", \"fake\"]\n\
             align    = { native_basic = \"fake_align\", fake = \"fake_align\" }",
        );
    let text = edit(text);
    let cfg = dir.join("run.toml");
    fs::write(&cfg, text).unwrap();
    (cfg, out)
}

fn simulate(cfg: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", cfg.to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap()
}

fn ok(cfg: &Path) {
    let o = simulate(cfg);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

fn err(cfg: &Path) -> String {
    let o = simulate(cfg);
    assert!(!o.status.success(), "expected failure");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

#[test]
fn fake_aligned_reads_land_on_their_flank_positions() {
    let (cfg, out) = config("pos", 1, |t| t);
    ok(&cfg);
    let reads = out.join("reads");
    // fake_align's "BAM" is the lifted SAM; its ".bai" is empty.
    let sam = fs::read_to_string(reads.join("L0.fake.bam")).unwrap();
    assert!(reads.join("L0.fake.bam.bai").is_file());
    let header: Vec<&str> = sam.lines().filter(|l| l.starts_with('@')).collect();
    assert_eq!(
        header,
        [
            "@SQ\tSN:chrT\tLN:5000",
            "@RG\tID:L0.fake\tSM:toy1\tPL:ILLUMINA"
        ],
        "genome @SQ from the .fai, read group kept, @PG dropped"
    );
    let flanks = flanks(&out);
    let rows = manifest(&out, "L0.fake");
    let recs = records(&sam);
    assert_eq!(recs.len(), rows.len(), "every read is in the BAM");
    let mut checked = 0;
    for (rec, row) in recs.iter().zip(&rows) {
        assert_eq!(rec.qname, row.read);
        checked += usize::from(check_fake(
            rec,
            flank_ref_start(&flanks[&row.hap], row.span.unwrap()),
        ));
    }
    assert!(checked >= 20, "{checked} flank reads checked");
}

/// One fake-aligned record against its truth position (`None` = not a flank read); true when
/// a flank read was checked.
fn check_fake(rec: &common::Rec, want: Option<u64>) -> bool {
    // Exact reads map unless they cross an allele that differs from the reference.
    if rec.flag & 4 != 0 {
        assert!(want.is_none(), "{}: flank read unmapped", rec.qname);
        return false;
    }
    assert_eq!(rec.rname, "chrT");
    // SA and XA name the record's own hit, lifted like POS.
    let p = rec.pos;
    let has = |prefix: &str, pos: &str| {
        rec.tags
            .iter()
            .any(|t| t.starts_with(prefix) && t.contains(pos))
    };
    assert!(has("SA:Z:chrT,", &format!(",{p},")), "{:?}", rec.tags);
    assert!(has("XA:Z:chrT,", &format!("{p},")), "{:?}", rec.tags);
    let Some(want) = want else { return false };
    assert_eq!(
        rec.pos - 1,
        want,
        "{}: aligned vs mapped reference start",
        rec.qname
    );
    true
}

#[test]
fn mates_and_provenance_are_recorded() {
    let (cfg, out) = config("prov", 1, |t| t);
    ok(&cfg);
    // Paired native reads: both mates present, mate flags set.
    let paired = records(&fs::read_to_string(out.join("reads/L0.native_basic.bam")).unwrap());
    assert_eq!(paired.len(), 2 * manifest(&out, "L0.native_basic").len());
    assert!(paired.iter().all(|r| r.flag & 1 == 1));
    let prov: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).unwrap()).unwrap();
    let a = prov["reads"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["adapter"] == "fake")
        .unwrap()["alignment"]
        .clone();
    assert_eq!(a["file"], "L0.fake.bam");
    assert_eq!(a["aligner"], "fake_align");
    let h = prov["inputs"]["aligner/fake_align"]
        .as_str()
        .unwrap_or_default();
    assert!(
        h.starts_with("sha256:"),
        "aligner definition hash in provenance inputs: {h:?}"
    );
    assert_eq!(a["reference"], "region");
    assert_eq!(a["determinism"], "exact");
    assert_eq!(
        a["versions"]["../../fixtures/fake-align.sh"],
        "fake-align 1.0"
    );
    assert_eq!(
        a["regions"],
        serde_json::json!([{"name": "tll_region0", "chrom": "chrT", "start0": 1500, "end": 2560}])
    );
    let argv = a["argv"].as_array().unwrap();
    assert_eq!(argv.len(), 3, "index, align, post: {argv:?}");
    assert_eq!(argv[1][1], "align");
}

#[test]
fn bams_are_identical_across_reruns_threads_and_output_dirs() {
    let (a_cfg, a) = config("rerun-a", 1, |t| t);
    let (b_cfg, b) = config("rerun-b", 3, |t| t);
    ok(&a_cfg);
    ok(&b_cfg);
    for f in ["L0.fake.bam", "L0.native_basic.bam"] {
        assert_eq!(
            fs::read(a.join("reads").join(f)).unwrap(),
            fs::read(b.join("reads").join(f)).unwrap(),
            "{f}"
        );
    }
    // --force reruns into the same directory (work/align is cleared).
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", "--force", a_cfg.to_str().unwrap()])
        .current_dir(root())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn wildtype_twin_is_aligned_too() {
    // Both adapters, including the command adapter, which needs its own twin job directories.
    let (cfg, out) = config("twin", 1, |t| t + "\n[emit]\nwildtype_twin = true\n");
    ok(&cfg);
    for f in ["reads/L0.native_basic.bam", "reads/L0.fake.bam"] {
        assert!(out.join(f).is_file(), "{f}");
        assert!(out.join("wildtype").join(f).is_file(), "wildtype/{f}");
    }
}

#[test]
fn reads_do_not_depend_on_alignment_settings() {
    let (a_cfg, a) = config("noalign-a", 1, |t| t);
    let (b_cfg, b) = config("noalign-b", 1, |t| {
        t.replace("align_pad_bp = 500\n", "")
            .replace("name  = \"toy1\"\n", "")
            .replace("\n             align    = { native_basic = \"fake_align\", fake = \"fake_align\" }", "")
            .replace("align    = { native_basic = \"fake_align\", fake = \"fake_align\" }\n", "")
    });
    assert!(
        !fs::read_to_string(&b_cfg).unwrap().contains("fake_align"),
        "align removed"
    );
    ok(&a_cfg);
    ok(&b_cfg);
    assert!(a.join("reads/L0.fake.bam").is_file() && !b.join("reads/L0.fake.bam").exists());
    for f in [
        "haplotypes.fa",
        "truth.json",
        "reads/L0.fake.R1.fastq",
        "reads/L0.fake.manifest.tsv",
        "reads/L0.native_basic.R1.fastq",
        "reads/L0.native_basic.manifest.tsv",
    ] {
        assert_eq!(
            fs::read(a.join(f)).unwrap(),
            fs::read(b.join(f)).unwrap(),
            "{f}"
        );
    }
    let fp = |d: &Path| {
        let v: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(d.join("provenance.json")).unwrap()).unwrap();
        v["fingerprint"].clone()
    };
    assert_eq!(fp(&a), fp(&b));
}

#[test]
fn alignment_errors_are_hard() {
    let e = err(&config("genome", 1, |t| {
        t.replace("align_pad_bp = 500", "align = \"genome\"")
    })
    .0);
    assert!(e.contains("no bwa index") && e.contains("bwa index"), "{e}");
    let e = err(&config("pad", 1, |t| {
        t.replace("align_pad_bp = 500", "align_pad_bp = 10")
    })
    .0);
    assert!(
        e.contains("align_pad_bp 10 is below the locus flank_bp 300"),
        "{e}"
    );
    let e = err(&config("noname", 1, |t| t.replace("name  = \"toy1\"", "")).0);
    assert!(e.contains("sample.name"), "{e}");
    let e = err(&config("badname", 1, |t| t.replace("\"toy1\"", "\"toy 1\"")).0);
    assert!(e.contains("sample.name"), "{e}");
    let e = err(&config("notlib", 1, |t| {
        t.replace("fake = \"fake_align\"", "reseq2 = \"fake_align\"")
    })
    .0);
    assert!(e.contains("not in its adapters"), "{e}");
    let e = err(&config("noaligner", 1, |t| {
        t.replace("fake = \"fake_align\"", "fake = \"nope\"")
    })
    .0);
    assert!(e.contains("aligners/nope.toml"), "{e}");
    // A failing aligner step stops the run and shows its stderr.
    let e = with_fake_flag("fail", "--fail");
    assert!(e.contains("failing on request"), "{e}");
}

#[test]
fn lost_aligner_output_is_hard() {
    // An aligner that writes headers only (lost output) is a hard error, not an empty BAM.
    let e = with_fake_flag("empty", "--empty");
    assert!(e.contains("0 alignment records"), "{e}");
}

/// stderr of a failed toy run whose `fake_align` gets the extra `flag`.
fn with_fake_flag(tag: &str, flag: &str) -> String {
    let dir = std::env::temp_dir().join(format!(
        "tralala-align-adapters-{tag}-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("aligners")).unwrap();
    for f in ["native_basic.toml", "fake.toml"] {
        let text = fs::read_to_string(root().join("adapters").join(f)).unwrap();
        // The fake adapter's executable is relative to adapters/; make it absolute.
        let text = text.replace(
            "\"../fixtures/",
            &format!("\"{}/fixtures/", root().display()),
        );
        fs::write(dir.join(f), text).unwrap();
    }
    let aligner = fs::read_to_string(root().join("adapters/aligners/fake_align.toml"))
        .unwrap()
        .replace(
            "\"../../fixtures/",
            &format!("\"{}/fixtures/", root().display()),
        )
        .replace("\"{r2}\"]", &format!("\"{{r2}}\", \"{flag}\"]"));
    fs::write(dir.join("aligners/fake_align.toml"), aligner).unwrap();
    let (cfg, _) = config(tag, 1, |t| t);
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", cfg.to_str().unwrap(), "--adapters"])
        .arg(&dir)
        .current_dir(root())
        .output()
        .unwrap();
    assert!(!o.status.success());
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// Read name, FLAG, `HP:i` value (`None` = untagged).
type HpRec = (String, u16, Option<String>);

/// `HP:i` per record of a fake-aligned SAM.
fn hp_tags(sam: &str) -> Vec<HpRec> {
    sam.lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let hp = f[11..]
                .iter()
                .find_map(|t| t.strip_prefix("HP:i:"))
                .map(String::from);
            (f[0].to_owned(), f[1].parse().unwrap(), hp)
        })
        .collect()
}

#[test]
fn haplotag_tags_reads_with_their_copy() {
    let tag = |t: &str| -> (Vec<HpRec>, std::collections::BTreeMap<String, String>) {
        let lib = format!(
            "align    = {{ native_basic = \"fake_align\", fake = \"fake_align\" }}\nhaplotag = {t}"
        );
        let (cfg, out) = config(&format!("hp{}", t.len()), 1, |x| {
            x.replacen(
                "align    = { native_basic = \"fake_align\", fake = \"fake_align\" }",
                &lib,
                1,
            )
        });
        ok(&cfg);
        let sam = fs::read_to_string(out.join("reads/L0.fake.bam")).unwrap();
        let man = fs::read_to_string(out.join("reads/L0.fake.manifest.tsv")).unwrap();
        let hap = man.lines().skip(1).map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_owned(), f[1].to_owned())
        });
        (hp_tags(&sam), hap.collect())
    };
    let (recs, hap) = tag("{ untagged = 0.0, wrong = 0.0 }");
    let mut n = 0;
    for (name, flag, hp) in &recs {
        if flag & 4 != 0 {
            assert!(hp.is_none(), "unmapped {name} tagged");
            continue;
        }
        let want = if hap[name].contains(".c1.") { "1" } else { "2" };
        assert_eq!(hp.as_deref(), Some(want), "{name} {}", hap[name]);
        n += 1;
    }
    assert!(n > 20, "{n} tagged records");
    assert!(
        tag("{ untagged = 1.0, wrong = 0.0 }")
            .0
            .iter()
            .all(|r| r.2.is_none())
    );
    // hard config errors: a bad rate, and tags without an aligner
    let a = "align    = { native_basic = \"fake_align\", fake = \"fake_align\" }";
    for (t, bad, want) in [
        (
            "hpbad1",
            format!("{a}\nhaplotag = {{ untagged = 2.0, wrong = 0.0 }}"),
            "haplotag.untagged",
        ),
        (
            "hpbad2",
            "haplotag = { untagged = 0.1, wrong = 0.0 }".to_owned(),
            "needs align",
        ),
    ] {
        let (cfg, _) = config(t, 1, |x| x.replacen(a, &bad, 1));
        let e = err(&cfg);
        assert!(e.contains(want), "{e}");
    }
}

#[test]
fn genome_mode_aligns_end_to_end_and_cleans_work_intermediates() {
    let (cfg, out) = config("genome-ok", 1, |t| t);
    let dir = cfg.parent().unwrap();
    let fa = dir.join("toy.fa");
    fs::copy(root().join("fixtures/toy/toy.fa"), &fa).unwrap();
    fs::copy(
        root().join("fixtures/toy/toy.fa.fai"),
        dir.join("toy.fa.fai"),
    )
    .unwrap();
    for ext in ["amb", "ann", "bwt", "pac", "sa"] {
        fs::write(dir.join(format!("toy.fa.{ext}")), b"").unwrap();
    }
    let text = fs::read_to_string(&cfg)
        .unwrap()
        .replace(
            "fasta = \"fixtures/toy/toy.fa\"",
            &format!("fasta = {:?}", fa.display().to_string()),
        )
        .replace("align_pad_bp = 500", "align = \"genome\"");
    fs::write(&cfg, text).unwrap();
    ok(&cfg);
    let sam = fs::read_to_string(out.join("reads/L0.fake.bam")).unwrap();
    assert!(out.join("reads/L0.fake.bam.bai").is_file());
    assert!(!records(&sam).is_empty());
    let prov: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).unwrap()).unwrap();
    let a = prov["reads"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["adapter"] == "fake")
        .unwrap()["alignment"]
        .clone();
    assert_eq!(a["reference"], "genome");
    assert_eq!(a["regions"], serde_json::json!([]));
    // Intermediates in work/align/ must be removed while logs stay.
    let work = out.join("work/align/L0.fake");
    assert!(
        !work.join("aligned.sam").exists(),
        "aligned.sam left behind"
    );
    assert!(
        !work.join("tralala.tmp").exists(),
        "tralala.tmp left behind"
    );
    assert!(work.join("tralala.align.stderr.log").is_file(), "log kept");
    let _ = fs::remove_dir_all(dir);
}
