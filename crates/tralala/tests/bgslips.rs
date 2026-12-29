//! Library `background_slips`: whole-unit slips on background reads (library stutter never reaches them), on a toy
//! reference with an extra contig `chrB` carrying a (CA)20 run between random flanks.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// chrT of the toy reference plus chrB = 500 bp + (CA)20 + 500 bp (fixed pseudo-random flanks), one line per contig.
fn reference(dir: &Path) -> PathBuf {
    let toy = fs::read_to_string(root().join("fixtures/toy/toy.fa")).unwrap();
    let t: String = toy.lines().filter(|l| !l.starts_with('>')).collect();
    let mut x: u32 = 7;
    let mut flank = || {
        (0..500)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                b"ACGT"[(x >> 16) as usize % 4] as char
            })
            .collect::<String>()
    };
    let b = format!("{}{}{}", flank(), "CA".repeat(20), flank());
    let fa = dir.join("ref.fa");
    let head_t = ">chrT\n";
    let off_b = head_t.len() + t.len() + 1 + ">chrB\n".len();
    fs::write(&fa, format!("{head_t}{t}\n>chrB\n{b}\n")).unwrap();
    fs::write(
        dir.join("ref.fa.fai"),
        format!(
            "chrT\t{}\t{}\t{}\t{}\nchrB\t{}\t{}\t{}\t{}\n",
            t.len(),
            head_t.len(),
            t.len(),
            t.len() + 1,
            b.len(),
            off_b,
            b.len(),
            b.len() + 1
        ),
    )
    .unwrap();
    fa
}

/// The toy run (`native_basic` only, 60x) with background chrB [0, 1040) and `lib` appended to its library.
fn run(tag: &str, lib: &str, threads: u32) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-bgslip-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let fa = reference(&dir);
    // same BED path in every run (it is part of the config): content is fixed
    let bed = std::env::temp_dir().join(format!("tralala-bgslip-{}.bed", std::process::id()));
    fs::write(&bed, "chrB\t0\t1040\n").unwrap();
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .unwrap()
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace(
            "fasta = \"fixtures/toy/toy.fa\"",
            &format!("fasta = {:?}", fa.display().to_string()),
        )
        .replace("threads = 1", &format!("threads = {threads}"))
        .replace("coverage = 10.0", "coverage = 60.0")
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_basic\"]",
        )
        + &format!("background = {:?}\n", bed.display().to_string())
        + lib;
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["simulate", &dir.join("run.toml").display().to_string()])
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, lib: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, lib, threads);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

/// Read name -> sequence over every FASTQ of the run (R1 and R2).
fn reads(out: &Path) -> BTreeMap<String, String> {
    let mut m = BTreeMap::new();
    for f in fs::read_dir(out.join("reads")).unwrap() {
        let p = f.unwrap().path();
        if p.to_string_lossy().ends_with(".fastq") {
            let r1 = p.to_string_lossy().contains(".R1.");
            let text = fs::read_to_string(&p).unwrap();
            let l: Vec<&str> = text.lines().collect();
            for k in (0..l.len()).step_by(4) {
                // tll:{run8}:{hap}:{n}: the run id differs between configs, the rest names the read
                let name = l[k][1..].splitn(3, ':').nth(2).unwrap_or_default();
                m.insert(format!("{name}/{}", u8::from(r1)), l[k + 1].to_owned());
            }
        }
    }
    m
}

const SLIPS: &str = "background_slips = { repeat_slip_2 = \"1\" }\n";

#[test]
fn background_slips_touch_only_background_reads() {
    let plain = reads(&ok("plain", "", 1));
    let slip = reads(&ok("slip", SLIPS, 1));
    assert_eq!(
        plain.len(),
        slip.len(),
        "slips change bases, not read counts"
    );
    let bg = |k: &String| k.starts_with("background1:");
    // locus reads (they cross the toy GAA / TTCC runs) are untouched
    assert!(
        plain
            .iter()
            .filter(|(k, _)| !bg(k))
            .all(|(k, v)| slip[k] == *v)
    );
    // background reads over the (CA)20 run lose one unit (rate 1, per run): 2 bp shorter, in qualities too
    let shorter = plain
        .iter()
        .filter(|(k, _)| bg(k))
        .filter(|(k, v)| slip[*k].len() + 2 == v.len())
        .count();
    let changed = plain
        .iter()
        .filter(|(k, v)| bg(k) && slip[*k] != **v)
        .count();
    // a read whose sequencing error splits the run into two runs of >= 12 bp loses a unit in each (4 bp)
    let not_units = plain
        .iter()
        .filter(|(k, v)| bg(k) && slip[*k] != **v)
        .filter(|(k, v)| ![2, 4].contains(&(v.len() - slip[*k].len().min(v.len()))))
        .count();
    assert!(
        shorter > 10 && not_units == 0,
        "{shorter} {changed} {not_units}"
    );
    let text =
        fs::read_to_string(ok("slip-q", SLIPS, 1).join("reads/L0.native_basic.R1.fastq")).unwrap();
    let l: Vec<&str> = text.lines().collect();
    assert!(
        (0..l.len())
            .step_by(4)
            .all(|k| l[k + 1].len() == l[k + 3].len()),
        "seq / qual lengths"
    );
    // deterministic for any thread count
    assert_eq!(slip, reads(&ok("slip-t4", SLIPS, 4)));
    // bad params are hard config errors
    for bad in [
        "background_slips = { foo = \"1\" }\n",
        "background_slips = { repeat_slip_2 = \"2\" }\n",
    ] {
        let (o, _) = run("bad", bad, 1);
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success() && e.contains("background_slips"), "{e}");
    }
}
