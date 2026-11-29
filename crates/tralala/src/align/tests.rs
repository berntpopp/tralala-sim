//! Tests for the alignment stage helpers (index checks, argv contract). The stage itself runs
//! end to end with `fixtures/fake-align.sh` in `tests/align.rs`.

use super::*;
use crate::io::tests::TempDir;

fn adapters_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../adapters")
}

fn shipped(id: &str) -> AlignerDef {
    load(&adapters_dir(), id).unwrap()
}

/// A minimap2 index header: magic, w, k, b, `n_seq`, flag.
fn mmi(path: &Path, w: u32, k: u32, n_seq: u32, flag: u32) {
    let mut h = b"MMI\x02".to_vec();
    for v in [w, k, 14, n_seq, flag] {
        h.extend(v.to_le_bytes());
    }
    h.extend([0u8; 8]);
    fs::write(path, h).unwrap();
}

#[test]
fn mmi_header_must_match_the_preset() {
    let d = TempDir::new("mmi");
    let fa = d.0.join("g.fa");
    fs::write(&fa, ">a\nACGT\n").unwrap();
    let m = d.0.join("x.mmi");
    mmi(&m, 19, 19, 2, 0);
    assert_eq!(mmi_usable(&m, "map-hifi", 2, &fa), Ok(()));
    let e = mmi_usable(&m, "map-ont", 2, &fa).unwrap_err();
    assert!(
        e.contains("k=19 w=19") && e.contains("needs k=15 w=10"),
        "{e}"
    );
    assert!(
        mmi_usable(&m, "map-hifi", 3, &fa)
            .unwrap_err()
            .contains('3')
    );
    mmi(&m, 10, 19, 2, 1);
    assert_eq!(mmi_usable(&m, "map-pb", 2, &fa), Ok(()));
    assert!(mmi_usable(&m, "map-hifi", 2, &fa).is_err());
    fs::write(&m, b"not an index, but 24 bytes long").unwrap();
    assert!(
        mmi_usable(&m, "map-hifi", 2, &fa)
            .unwrap_err()
            .contains("not a minimap2")
    );
}

fn genome<'a>(fasta: &'a Path, mmi: Option<&'a Path>) -> Target<'a> {
    Target {
        fasta,
        mode: AlignTo::Genome,
        pieces: &[],
        mmi,
    }
}

#[test]
fn genome_mode_finds_a_matching_index_or_says_how_to_build_one() {
    let d = TempDir::new("genome");
    let fa = d.0.join("g.fa");
    fs::write(&fa, ">a\nACGT\n").unwrap();
    let hifi = shipped("minimap2_hifi");
    let t = |mmi| genome(&fa, mmi);
    let missing = d.0.join("missing.mmi");
    let e = genome_index(&hifi, &t(None), 1).unwrap_err();
    assert!(
        e.contains("none found") && e.contains("minimap2 -x map-hifi -d"),
        "{e}"
    );
    // A generic .mmi built with the ONT preset (like the hg38 one next to MucOneUp) is rejected.
    mmi(&d.0.join("g.fa.mmi"), 10, 15, 1, 0);
    let e = genome_index(&hifi, &t(None), 1).unwrap_err();
    assert!(e.contains("g.fa.mmi: built with k=15 w=10"), "{e}");
    assert_eq!(
        genome_index(&shipped("minimap2_ont"), &t(None), 1),
        Ok(d.0.join("g.fa.mmi"))
    );
    mmi(&d.0.join("g.fa.map-hifi.mmi"), 19, 19, 1, 0);
    assert_eq!(
        genome_index(&hifi, &t(None), 1),
        Ok(d.0.join("g.fa.map-hifi.mmi"))
    );
    // A declared index is the only candidate; a wrong one is an error, not skipped.
    let declared = d.0.join("g.fa.mmi");
    assert!(genome_index(&hifi, &t(Some(&declared)), 1).is_err());
    assert!(genome_index(&hifi, &t(Some(&missing)), 1).is_err());
    // bwa targets the FASTA itself; its index files are checked separately.
    assert_eq!(
        genome_index(&shipped("bwa_mem"), &t(None), 1),
        Ok(fa.clone())
    );
    let e = bwa_index_present(&fa, AlignTo::Genome).unwrap_err();
    assert!(
        e.contains("missing .amb .ann .bwt .pac .sa") && e.contains("bwa index"),
        "{e}"
    );
    for ext in ["amb", "ann", "bwt", "pac", "sa"] {
        fs::write(d.0.join(format!("g.fa.{ext}")), b"").unwrap();
    }
    assert_eq!(bwa_index_present(&fa, AlignTo::Genome), Ok(()));
}

#[test]
fn pieces_merge_when_they_overlap() {
    let p = |c: &str, s, e| Piece {
        chrom: c.into(),
        start0: s,
        end: e,
    };
    assert_eq!(
        merge(vec![
            p("chr2", 50, 60),
            p("chr1", 30, 40),
            p("chr1", 0, 30),
            p("chr1", 45, 50)
        ]),
        [p("chr1", 0, 40), p("chr1", 45, 50), p("chr2", 50, 60)]
    );
    assert_eq!(sam_platform("ont"), Ok("ONT"));
    assert!(sam_platform("sanger").is_err());
}

/// Argv contract: every shipped aligner renders this fixed job (paired and single-end, region
/// mode) to the argv in `fixtures/argv/aligners.json` (`argv[0]` as written in the TOML).
/// Re-bless with `TRALALA_BLESS=1 make test` after a deliberate template change.
#[test]
fn shipped_aligners_render_expected_argv() {
    let mut files: Vec<PathBuf> = fs::read_dir(adapters_dir().join("aligners"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "toml"))
        .collect();
    files.sort();
    let mut got = serde_json::Map::new();
    let (r1, r2, out) = (
        Path::new("/o/reads/L0.x.R1.fastq"),
        Path::new("/o/reads/L0.x.R2.fastq"),
        Path::new("/o/reads/L0.x.bam"),
    );
    for f in files {
        let id = f.file_stem().unwrap().to_str().unwrap().to_string();
        let def = shipped(&id);
        // Keep argv[0] as written: resolve against an empty dir, then compare names only.
        let cmd = Cmd {
            dir: Path::new(""),
            timeout_s: 0,
        };
        let mut per = serde_json::Map::new();
        let hp = BTreeMap::new();
        for (name, mate) in [("paired", Some(r2)), ("single", None)] {
            let job = Job {
                work: PathBuf::from("/w/L0.x"),
                r1,
                r2: mate,
                output: out,
                read_group: "@RG\\tID:L0.x\\tSM:s1\\tPL:ILLUMINA".into(),
                threads: 4,
                reads: 1,
                hp: &hp,
            };
            let reference = Path::new("/w/L0.x/region.fa");
            let plan = Plan::render(&def, &cmd, AlignTo::Region, &job, reference).unwrap();
            per.insert(
                name.into(),
                json!({"index": plan.index, "args": plan.args, "post": plan.post}),
            );
        }
        got.insert(id, per.into());
    }
    let path = adapters_dir().join("../fixtures/argv/aligners.json");
    let got = serde_json::to_string_pretty(&got).unwrap() + "\n";
    if std::env::var_os("TRALALA_BLESS").is_some() {
        fs::write(&path, &got).unwrap();
    }
    let want = fs::read_to_string(&path).unwrap_or_default();
    assert!(
        got == want,
        "aligner argv contract changed; re-bless with TRALALA_BLESS=1 if deliberate:\n{got}"
    );
}
