//! Native long reads on haplotype windows shorter than `read_len` are cut to the window: the run says so.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// stderr of the toy run (`flank_bp` 300) with `adapter` as its only adapter.
fn stderr(tag: &str, adapter: &str) -> String {
    let dir = std::env::temp_dir().join(format!("tralala-shortwin-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", dir.join("out").display().to_string()),
        )
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            &format!("adapters = [\"{adapter}\"]"),
        );
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", &dir.join("run.toml").display().to_string()])
        .current_dir(root())
        .output()
        .unwrap();
    let e = String::from_utf8_lossy(&o.stderr).into_owned();
    assert!(o.status.success(), "{e}");
    e
}

#[test]
fn long_reads_on_short_windows_get_a_note() {
    let e = stderr("hifi", "native_hifi");
    assert!(
        e.contains(
            "tralala: note: native_hifi: 2 of 2 haplotype windows are shorter than read_len 16700"
        ) && e.contains("set flank_bp"),
        "{e}"
    );
    // short reads fit the window: no note
    assert!(!stderr("basic", "native_basic").contains("note:"));
}
