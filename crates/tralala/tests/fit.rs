//! `tralala fit-transitions` end to end on the toy pack, plus the opt-in MucOneUp parity check.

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

fn tralala(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run tralala")
}

fn temp(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("tralala-fit-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("temp dir");
    dir
}

#[test]
fn fits_toy_sequences_and_patches_the_pack() {
    let dir = temp("toy");
    let input = dir.join("seqs.txt");
    fs::write(&input, "# raw sequences\nAAGAAGAAG\naagaag\n").expect("write");
    let out = dir.join("pack.json");
    let (i, o) = (input.to_str().unwrap(), out.to_str().unwrap());
    let pack = "fixtures/toy/toy.pack.json";
    let r = tralala(&[
        "fit-transitions",
        pack,
        i,
        "--sequences",
        "--segment",
        "aag",
        "--write-pack",
        o,
    ]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(r.status.success(), "{err}");
    assert!(err.contains("2 alleles, 2-3 units"), "{err}");
    let chain: serde_json::Value = serde_json::from_slice(&r.stdout).expect("chain json");
    assert_eq!(chain["transitions"]["AAG"]["AAG"], 1.0);
    assert!(tralala(&["validate", o]).status.success());

    let r = tralala(&["fit-transitions", pack, i, "--sequences"]);
    assert!(String::from_utf8_lossy(&r.stderr).contains("--segment"));
    fs::write(&input, "AAG TTCC\nAAG ZZZ\n").expect("write");
    let r = tralala(&["fit-transitions", pack, i, "--segment", "aag"]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(!r.status.success() && err.contains("line 2"), "{err}");
}

/// MucOneUp's transition table is the MLE of the 36 distinct structure strings of its
/// `data/examples/vntr_database.tsv` (published, PMID 29520014). That file holds structures of real
/// individuals, so it is not committed (AGENTS.md rule 5); run with
/// `TRALALA_MUCONEUP=/path/to/MucOneUp cargo test -p tralala --test fit -- --ignored`.
#[test]
#[ignore = "needs a MucOneUp checkout in TRALALA_MUCONEUP"]
fn refit_reproduces_muconeup_table() {
    let muc = PathBuf::from(std::env::var("TRALALA_MUCONEUP").expect("TRALALA_MUCONEUP"));
    let tsv = fs::read_to_string(muc.join("data/examples/vntr_database.tsv")).expect("tsv");
    let mut seen = std::collections::BTreeSet::new();
    let lines: Vec<&str> = tsv
        .lines()
        .skip(1)
        .filter_map(|l| l.split('\t').nth(3).map(str::trim))
        .filter(|s| seen.insert(*s)) // MucOneUp deduplicates the raw strings
        .collect();
    let dir = temp("muc1");
    let input = dir.join("chains.txt");
    fs::write(&input, lines.join("\n")).expect("write");
    let out = dir.join("pack.json");
    let pack = "packs/ADTKD_MUC1/pack.json";
    let args = [
        "fit-transitions",
        pack,
        input.to_str().unwrap(),
        "--write-pack",
        out.to_str().unwrap(),
    ];
    let r = tralala(&args);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let want = fs::read_to_string(root().join(pack)).expect("pack");
    assert_eq!(
        fs::read_to_string(out).expect("patched"),
        want,
        "refit differs"
    );
}
