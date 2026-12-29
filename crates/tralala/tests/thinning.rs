//! Capture/GC read thinning and paralog background reads (issue #34), WGS stutter and the
//! `pcr`/`pcr_free` presets (issue #61) on the toy run.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Toy run (`native_basic` only, 400x) with `lib` appended to its library table, `threads`, and
/// `adapters` (default the shipped ones).
fn run(tag: &str, lib: &str, threads: u32, adapters: Option<&Path>) -> (Output, PathBuf) {
    run_with(tag, "", lib, threads, adapters)
}

/// [`run`] with `copy2` added to the second copy's table (e.g. a `flank_deletion`).
fn run_with(
    tag: &str,
    copy2: &str,
    lib: &str,
    threads: u32,
    adapters: Option<&Path>,
) -> (Output, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-thin-{tag}-{}", std::process::id()));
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
        .replace("coverage = 10.0", "coverage = 400.0") // enough flank-only reads to count (edges thin, #219)
        .replace(
            "adapters = [\"native_basic\", \"fake\"]",
            "adapters = [\"native_basic\"]",
        )
        .replace(
            "lengths = { aag = 18 }",
            &format!("lengths = {{ aag = 18 }}\n  {copy2}"),
        )
        + lib;
    assert!(text.contains("adapters = [\"native_basic\"]"));
    fs::write(dir.join("run.toml"), text).unwrap();
    let mut args = vec![
        "simulate".to_string(),
        dir.join("run.toml").display().to_string(),
    ];
    if let Some(a) = adapters {
        args.extend(["--adapters".into(), a.display().to_string()]);
    }
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(&args)
        .current_dir(root())
        .output()
        .unwrap();
    (o, out)
}

fn ok(tag: &str, lib: &str, threads: u32) -> PathBuf {
    let (o, out) = run(tag, lib, threads, None);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    out
}

fn err(tag: &str, lib: &str, adapters: Option<&Path>) -> String {
    let (o, _) = run(tag, lib, 1, adapters);
    assert!(!o.status.success(), "{tag}: run should fail");
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn rows(out: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(out.join("reads/L0.native_basic.manifest.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

#[test]
fn capture_thins_flank_reads_deterministically() {
    let plain = rows(&ok("plain", "", 1));
    let half = rows(&ok("half", "capture = { flank = 0.5 }\n", 1));
    // M = 1: the same reads are simulated, thinning keeps a subset of them in order.
    let names: Vec<&str> = plain.iter().map(|r| r[2].as_str()).collect();
    let kept: Vec<&str> = half.iter().map(|r| r[2].as_str()).collect();
    let mut it = names.iter();
    assert!(
        kept.iter().all(|k| it.any(|n| n == k)),
        "not an ordered subset"
    );
    // Read numbering stays dense per haplotype-ordered library: 1..=n.
    for (i, r) in half.iter().enumerate() {
        assert!(r[0].ends_with(&format!(":{}", i + 1)), "{}", r[0]);
    }
    let flank_only = |rs: &[Vec<String>]| rs.iter().filter(|r| r[6] == ".").count();
    let (p, h) = (flank_only(&plain), flank_only(&half));
    assert!(p > 50, "{p}");
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    let frac = h as f64 / p as f64;
    assert!((frac - 0.5).abs() < 0.2, "kept {h} of {p} flank reads");
    // Reads overlapping a unit average at least 0.5 and are kept more often than flank reads.
    let units = |rs: &[Vec<String>]| rs.iter().filter(|r| r[6] != ".").count();
    assert!(units(&half) * 2 >= units(&plain));

    // No flank capture: every kept template touches the units [300, len - 300) (flank 300); its
    // mates may both lie in the flanks, so `first_unit` can be `.`.
    let out = ok("none", "capture = { flank = 0.0 }\n", 1);
    let fa = fs::read_to_string(out.join("haplotypes.fa")).unwrap();
    let lens: BTreeMap<&str, u64> = fa
        .split('>')
        .skip(1)
        .map(|rec| {
            let (name, seq) = rec.split_once('\n').unwrap();
            (name, seq.lines().map(str::len).sum::<usize>() as u64)
        })
        .collect();
    let none = rows(&out);
    let touches = |r: &Vec<String>| {
        let (s, e): (u64, u64) = (r[3].parse().unwrap(), r[4].parse().unwrap());
        s < lens[r[1].as_str()] - 300 && e > 300
    };
    assert!(!none.is_empty() && none.iter().all(touches));
}

#[test]
fn thinning_is_independent_of_threads() {
    let lib = "capture = { aag = 3.0, flank = 0.5 }\ngc = [[0.0, 0.5], [0.5, 1.0], [1.0, 0.2]]\n";
    let (a, b) = (ok("t1", lib, 1), ok("t4", lib, 4));
    for f in [
        "L0.native_basic.R1.fastq",
        "L0.native_basic.R2.fastq",
        "L0.native_basic.manifest.tsv",
    ] {
        let (x, y) = (
            fs::read(a.join("reads").join(f)),
            fs::read(b.join("reads").join(f)),
        );
        assert_eq!(x.unwrap(), y.unwrap(), "{f}");
    }
    assert!(rows(&a).len() > 10);
}

#[test]
fn paralog_reads_are_background_on_the_reference() {
    let out = ok("para", "paralogs = true\n", 1);
    let rs = rows(&out);
    let haps: BTreeSet<&str> = rs.iter().map(|r| r[1].as_str()).collect();
    assert!(haps.contains("TOY_STR.paralog1"), "{haps:?}");
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).unwrap()).unwrap();
    let p = &prov["inputs"]["paralog/TOY_STR.paralog1"];
    // [3500, 3800) ± flank_bp 300.
    assert_eq!(
        (p["start0"].as_u64(), p["end"].as_u64()),
        (Some(3200), Some(4100))
    );
    assert_eq!(p["chrom"], "chrT");
    // Paralog reads come from the reference interval, are not truth haplotypes and touch no unit.
    let truth = fs::read_to_string(out.join("truth.json")).unwrap();
    assert!(!truth.contains("paralog"));
    let reference: String = fs::read_to_string(root().join("fixtures/toy/toy.fa"))
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    let reads = fs::read_to_string(out.join("reads/L0.native_basic.R1.fastq")).unwrap();
    let lines: Vec<&str> = reads.lines().collect();
    for r in rs.iter().filter(|r| r[1] == "TOY_STR.paralog1") {
        assert_eq!(r[6], ".");
        let (s, e): (usize, usize) = (r[3].parse().unwrap(), r[4].parse().unwrap());
        assert!(e <= 900);
        let seq = lines
            .chunks(4)
            .find(|c| c[0][1..] == r[0])
            .map(|c| c[1])
            .unwrap();
        let src = &reference[3200 + s..3200 + e];
        // R1 reads the template from its 5' end on its strand (as in cli.rs).
        let target: String = if r[5] == "+" {
            src.to_owned()
        } else {
            src.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    _ => 'A',
                })
                .collect()
        };
        let mism = seq
            .bytes()
            .zip(target.bytes())
            .filter(|(a, b)| a != b)
            .count();
        assert!(mism <= 5, "{}: {mism} mismatches", r[0]);
    }
    // Without the opt-in the pack's paralogs are not simulated and not fingerprinted.
    let plain = ok("nopara", "", 1);
    let prov: Value =
        serde_json::from_str(&fs::read_to_string(plain.join("provenance.json")).unwrap()).unwrap();
    assert!(prov["inputs"].get("paralog/TOY_STR.paralog1").is_none());
}

/// Reads of `rs` per (parent hap, molecule kind: `.`, `-1` or `+1`).
fn per_molecule(rs: &[Vec<String>]) -> BTreeMap<(String, String), usize> {
    let mut m = BTreeMap::new();
    for r in rs {
        let kind = r[10].split(':').nth(1).unwrap_or(".").to_owned();
        *m.entry((r[1].clone(), kind)).or_default() += 1;
    }
    m
}

#[test]
fn wgs_stutter_splits_coverage_and_keeps_truth() {
    let lib = "stutter = { per_unit = 0.02 }\n";
    let (plain, st, st4) = (ok("st0", "", 1), ok("st1", lib, 1), ok("st4", lib, 4));
    for f in ["haplotypes.fa", "truth.json"] {
        assert_eq!(
            fs::read(plain.join(f)).unwrap(),
            fs::read(st.join(f)).unwrap()
        );
    }
    for f in ["R1.fastq", "R2.fastq", "manifest.tsv"] {
        let f = format!("reads/L0.native_basic.{f}");
        assert_eq!(
            fs::read(st.join(&f)).unwrap(),
            fs::read(st4.join(&f)).unwrap()
        );
    }
    let rs = rows(&st);
    for r in rs.iter().filter(|r| r[10] != ".") {
        let record = r[0].split(':').nth(2).unwrap();
        assert!(!r[10].contains(":spacer:"), "a fixed spacer cannot slip");
        let kind = if r[10].starts_with("stutter:-1:") {
            "stutter_minus"
        } else {
            assert!(r[10].starts_with("stutter:+1:"), "{}", r[10]);
            "stutter_plus"
        };
        assert_eq!(record, format!("{}.{kind}", r[1]));
    }
    let m = per_molecule(&rs);
    let haps: BTreeSet<&String> = m.keys().map(|k| &k.0).collect();
    assert_eq!(haps.len(), 2, "{m:?}");
    // 8 + 6 and 18 + 6 units (aag + ttcc) at 2 % per unit: 1 - 0.98^n = 24.6 % and 38.4 % of
    // the coverage on ±1 variants, split 9:1.
    for (h, want) in haps.into_iter().zip([0.246, 0.384]) {
        let n = |k: &str| m.get(&(h.clone(), k.to_owned())).copied().unwrap_or(0);
        let total = n(".") + n("-1") + n("+1");
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let frac = (n("-1") + n("+1")) as f64 / total as f64;
        // 3 binomial sd: a fixed ±0.05 was ~1.5 sd at this read count and broke on any redraw
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let tol = 3.0 * (want * (1.0 - want) / total as f64).sqrt();
        assert!(
            (frac - want).abs() < tol,
            "{h}: {frac} of {total} (tol {tol})"
        );
        assert!(n("-1") > 3 * n("+1"), "{h}: contraction-biased");
    }
}

#[test]
fn wgs_length_bias_shifts_whole_units_and_keeps_truth() {
    // Issue #222: 14 and 24 counted units, μ = −1.4 / −2.4 units, σ = 1.4 / 2.4 units.
    let lib = "length_bias = { mean_per_unit = -0.1, sd_per_unit = 0.1 }\n";
    let (plain, b) = (ok("lb0", "", 1), ok("lb1", lib, 1));
    for f in ["haplotypes.fa", "truth.json"] {
        assert_eq!(
            fs::read(plain.join(f)).unwrap(),
            fs::read(b.join(f)).unwrap()
        );
    }
    let rs = rows(&b);
    let mut shifted = 0;
    for r in rs.iter().filter(|r| r[10] != ".") {
        let f: Vec<&str> = r[10].split(':').collect();
        assert_eq!(f[0], "bias", "{}", r[10]);
        assert!(f[2] != "spacer", "a fixed spacer cannot shift");
        let k: i64 = f[1].parse().unwrap();
        let kind = if k < 0 { "minus" } else { "plus" };
        let record = r[0].split(':').nth(2).unwrap();
        assert_eq!(record, format!("{}.bias_{kind}{}", r[1], k.abs()));
        shifted += 1;
    }
    assert!(shifted * 4 > rs.len(), "{shifted} of {}", rs.len());
    for (tag, bad, want) in [
        (
            "lb_sd",
            "sd_per_unit = -0.1",
            "length_bias.sd_per_unit must be in [0, 1]",
        ),
        (
            "lb_max",
            "sd_per_unit = 0.1, max_sd = 0",
            "length_bias.max_sd must be in (0, 38]",
        ),
        (
            "lb_mean",
            "sd_per_unit = 0.1, mean = 0",
            "unknown field `mean`",
        ),
    ] {
        let e = err(
            tag,
            &format!("length_bias = {{ mean_per_unit = 0.0, {bad} }}\n"),
            None,
        );
        assert!(e.contains(want), "{tag}: {e}");
    }
}

#[test]
fn presets_parse_and_unknown_names_are_errors() {
    // A preset is its values: same fingerprint, same reads as the explicit form.
    let out = ok("preset", "stutter = \"pcr\"\ngc = \"pcr\"\n", 1);
    let explicit = ok(
        "explicit",
        "stutter = { per_unit = 0.004 }\ngc = [[0.7, 1.0], [0.9, 0.1], [1.0, 0.05]]\n",
        1,
    );
    let f = "reads/L0.native_basic.manifest.tsv";
    assert_eq!(
        fs::read(out.join(f)).unwrap(),
        fs::read(explicit.join(f)).unwrap()
    );
    assert!(rows(&out).iter().any(|r| r[10] != "."));
    let free = ok(
        "preset_free",
        "stutter = \"pcr_free\"\ngc = \"pcr_free\"\n",
        1,
    );
    let free_explicit = ok(
        "explicit_free",
        "stutter = { per_unit = 0.002, expand_fraction = 0.35 }\ngc = [[0.0, 0.922], [0.35, 0.937], [0.45, 1.0], [0.55, 1.072], [0.65, 1.131], [0.75, 1.093], [0.825, 0.847], [0.8625, 0.829], [0.8875, 0.695], [0.925, 0.651], [1.0, 0.651]]\n",
        1,
    );
    assert_eq!(
        fs::read(free.join(f)).unwrap(),
        fs::read(free_explicit.join(f)).unwrap()
    );
    let hifi = ok("preset_hifi", "gc = \"hifi_revio\"\n", 1);
    let hifi_explicit = ok(
        "explicit_hifi",
        "gc = [[0.3125, 1.122], [0.3375, 1.11], [0.3625, 1.088], [0.3875, 1.049], [0.4125, 0.987], [0.4375, 0.916], [0.4625, 0.852], [0.4875, 0.803], [0.5125, 0.744], [0.5375, 0.699], [0.5625, 0.658], [0.5875, 0.616], [0.6125, 0.566], [0.6375, 0.512]]\n",
        1,
    );
    assert_eq!(
        fs::read(hifi.join(f)).unwrap(),
        fs::read(hifi_explicit.join(f)).unwrap()
    );
    for (tag, lib, want) in [
        (
            "bad_st",
            "stutter = \"pcr-free\"\n",
            "unknown stutter preset \"pcr-free\"",
        ),
        (
            "bad_gc",
            "gc = \"wgs\"\n",
            "unknown gc preset \"wgs\"; expected \"pcr_free\", \"pcr\" or \"hifi_revio\"",
        ),
        (
            "bad_key",
            "stutter = { rate = 0.1 }\n",
            "unknown field `rate`",
        ),
    ] {
        let e = err(tag, lib, None);
        assert!(e.contains(want), "{tag}: {e}");
    }
}

#[test]
fn bad_thinning_and_paralog_configs_are_errors() {
    assert!(err("seg", "capture = { nope = 0.5 }\n", None).contains("capture.nope"));
    assert!(err("neg", "capture = { aag = -1.0 }\n", None).contains("finite and >= 0"));
    assert!(err("gc", "gc = [[0.5, 1.0], [0.2, 1.0]]\n", None).contains("strictly increasing"));
    assert!(err("ins-len", "insert = [[0.0, 1.0]]\n", None).contains("insert[0]: length"));
    assert!(err("ins0", "insert = [[100.0, 0.0]]\n", None).contains("insert: at least one"));
    let e = err(
        "align",
        "paralogs = true\nalign = { native_basic = \"bwa_mem\" }\n",
        None,
    );
    assert!(e.contains("align = \"genome\""), "{e}");

    // Thinning is a WGS option: an amplicon library rejects the key.
    let text = "[run]\nseed = 1\nout_dir = \"x\"\n[reference.toy]\nfasta = \"f\"\n[sample]\n\
                build = \"toy\"\nsex = \"XX\"\n[[locus]]\npack = \"p\"\n[[library]]\n\
                kind = \"amplicon\"\nassay = \"a\"\nreads = 10\nadapters = [\"native_basic\"]\n\
                capture = { flank = 0.5 }\n";
    let dir = std::env::temp_dir().join(format!("tralala-thin-amp-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("run.toml"), text).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(["validate", dir.join("run.toml").to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("capture"));

    // An adapter that only knows the haplotype cannot be thinned.
    let adapters = dir.join("adapters");
    fs::create_dir_all(&adapters).unwrap();
    let fake = fs::read_to_string(root().join("adapters/fake.toml")).unwrap();
    let cut = fake.find("[origin]").unwrap();
    let blind = fake[..cut]
        .replace("id          = \"fake\"", "id = \"native_basic\"")
        .replace(
            "\"../fixtures/fake-sim.sh\"",
            &format!(
                "{:?}",
                root().join("fixtures/fake-sim.sh").display().to_string()
            ),
        )
        + "[origin]\nkind = \"haplotype_only\"\n";
    fs::write(adapters.join("native_basic.toml"), blind).unwrap();
    let e = err("blind", "capture = { flank = 0.5 }\n", Some(&adapters));
    assert!(e.contains("only knows the haplotype"), "{e}");
}

#[test]
fn insert_curve_drops_long_templates() {
    // native_basic with a wide fragment spread, so template lengths straddle the curve.
    let dir = std::env::temp_dir().join(format!("tralala-thin-ins-{}", std::process::id()));
    let adapters = dir.join("adapters");
    fs::create_dir_all(&adapters).unwrap();
    let wide = fs::read_to_string(root().join("adapters/native_basic.toml"))
        .unwrap()
        .replace("read_len = \"150\"", "read_len = \"100\"")
        .replace("fragment_mean = \"400\"", "fragment_mean = \"300\"")
        .replace("fragment_sd = \"50\"", "fragment_sd = \"150\"");
    assert!(wide.contains("fragment_sd = \"150\""));
    fs::write(adapters.join("native_basic.toml"), wide).unwrap();
    let go = |tag, lib| {
        let (o, out) = run(tag, lib, 1, Some(&adapters));
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        rows(&out)
            .iter()
            .map(|r| r[4].parse::<u64>().unwrap() - r[3].parse::<u64>().unwrap())
            .collect::<Vec<_>>()
    };
    let plain = go("ins-plain", "");
    let short = go("ins-short", "insert = [[150.0, 1.0], [300.0, 0.0]]\n");
    assert!(plain.iter().filter(|&&l| l > 300).count() > 50, "{plain:?}");
    assert!(short.iter().all(|&l| l <= 300), "{short:?}");
    // Weight 1 below 150 bp and M = 1: every short template of the plain run is still kept.
    let n = |v: &[u64]| v.iter().filter(|&&l| l <= 150).count();
    assert!(
        n(&plain) > 20 && n(&short) == n(&plain),
        "{} vs {}",
        n(&short),
        n(&plain)
    );
}

/// `aag` extent `[first unit start, last unit end)` per haplotype, from `truth.json`.
fn aag_extents(out: &Path) -> BTreeMap<String, (u64, u64)> {
    let truth: Value =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).unwrap()).unwrap();
    let mut ext = BTreeMap::new();
    for h in truth.as_array().unwrap() {
        let units: Vec<&Value> = h["map"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|m| m["segment"] == "aag")
            .collect();
        let at = |m: &Value, i: usize| m["hap"][i].as_u64().unwrap();
        let (first, last) = (units.first().unwrap(), units.last().unwrap());
        ext.insert(
            h["haplotype"].as_str().unwrap().to_string(),
            (at(first, 0), at(last, 1)),
        );
    }
    ext
}

#[test]
fn span_weight_zero_drops_templates_containing_the_whole_segment() {
    let count = |out: &Path| {
        let ext = aag_extents(out);
        let (mut whole, mut part) = (0, 0);
        for r in rows(out) {
            let (s, e): (u64, u64) = (r[3].parse().unwrap(), r[4].parse().unwrap());
            let (a, b) = ext[r[1].as_str()];
            if s <= a && e >= b {
                whole += 1;
            } else if s < b && e > a {
                part += 1;
            }
        }
        (whole, part)
    };
    let (whole, _) = count(&ok("span-plain", "", 1));
    assert!(whole > 10, "{whole}");
    let (whole, part) = count(&ok("span-zero", "span_weight = { aag = 0.0 }\n", 1));
    assert_eq!(whole, 0);
    assert!(part > 0, "{part}");
    // `tract` = the locus interval between the 300 bp flanks: no kept template contains it,
    // also on a stutter molecule, whose tract is one unit shorter or longer than its parent's.
    let st = "stutter = { per_unit = 0.05 }\n";
    let (plain, _, stutter, _) = tract_counts(&ok("span-tract-plain", st, 1));
    assert!(
        plain > 10 && stutter > 3,
        "{plain} whole, {stutter} on stutter molecules"
    );
    let lib = format!("{st}span_weight = {{ tract = 0.0 }}\n");
    let (whole, part, _, _) = tract_counts(&ok("span-tract", &lib, 1));
    assert_eq!(whole, 0);
    assert!(part > 0, "{part}");
    assert!(err("span-seg", "span_weight = { nope = 0.5 }\n", None).contains("span_weight.nope"));
    assert!(err("span-neg", "span_weight = { aag = -1.0 }\n", None).contains("finite and >= 0"));
}

#[test]
fn span_weight_tract_follows_a_flank_deletion() {
    // Copy 2 loses 50 bases of its 300 bp 5' flank, so its tract starts at 250, not 300.
    let del = "flank_deletion = { side = \"left\", distance = 30, length = 50 }";
    let go = |tag, lib| {
        let (o, out) = run_with(tag, del, lib, 1, None);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        (tract_counts(&out), out)
    };
    let ((whole, _, _, blind), plain) = go("span-fdel-plain", "");
    assert!(whole > 10 && blind > 3, "{whole} whole, {blind} blind");
    let ((whole, part, _, blind), span) = go("span-fdel", "span_weight = { tract = 0.0 }\n");
    assert_eq!(whole, 0);
    // Templates missing only the shifted tract start do not contain the tract: they are kept.
    assert!(part > 0 && blind > 3, "{part} partial, {blind} blind");
    // M = 1, so the same reads are simulated and thinning drops exactly the templates that
    // contain their haplotype's tract: every other template survives, on both copies.
    let kept: Vec<String> = rows(&span).into_iter().map(|r| r[2].clone()).collect();
    assert_eq!(kept, outside_tract(&plain));
    assert!(
        rows(&span).iter().any(|r| r[1].contains(".c2.")),
        "copy 2 lost every read"
    );
}

/// Simulator names of a stutter-free run's templates that do not contain their haplotype's tract.
fn outside_tract(out: &Path) -> Vec<String> {
    let (tract, _) = tracts(out);
    rows(out)
        .into_iter()
        .filter(|r| {
            let (start, end, _) = tract[r[1].as_str()];
            let (s, e): (i64, i64) = (r[3].parse().unwrap(), r[4].parse().unwrap());
            !(s <= start && e >= end)
        })
        .map(|r| r[2].clone())
        .collect()
}

/// (templates containing the whole tract, templates overlapping it partially, the first count
/// on stutter molecules, partial templates that contain `[300, tract end)`, i.e. the tract as a
/// flank-deletion-blind 300 bp flank would place it). A stutter row's coordinates are on its
/// molecule: the tract end ± one unit of the slipped segment (`stutter:<sign>:<segment>:<index>`).
fn tract_counts(out: &Path) -> (usize, usize, usize, usize) {
    let (tract, unit) = tracts(out);
    let (mut whole, mut part, mut stutter, mut blind) = (0, 0, 0, 0);
    for r in rows(out) {
        let (start, mut end, mut len) = tract[r[1].as_str()];
        let slipped = r[10] != ".";
        if slipped {
            let f: Vec<&str> = r[10].split(':').collect();
            assert_eq!(f[0], "stutter", "{}", r[10]);
            let d = f[1].parse::<i64>().unwrap() * unit[f[2]];
            (end, len) = (end + d, len + d);
        }
        let (s, e): (i64, i64) = (r[3].parse().unwrap(), r[4].parse().unwrap());
        assert!(e <= len, "{}: end {e} past molecule length {len}", r[0]);
        if s <= start && e >= end {
            whole += 1;
            stutter += usize::from(slipped);
        } else if s < end && e > start {
            part += 1;
            blind += usize::from(s <= 300 && e >= end);
        }
    }
    (whole, part, stutter, blind)
}

/// Per haplotype `(tract start, tract end, length)`, the tract being its map's non-flank
/// records, and per segment its unit length, from `truth.json`.
#[expect(clippy::type_complexity, reason = "two plain lookup tables")]
fn tracts(out: &Path) -> (BTreeMap<String, (i64, i64, i64)>, BTreeMap<String, i64>) {
    let truth: Value =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).unwrap()).unwrap();
    let (mut tract, mut unit) = (BTreeMap::new(), BTreeMap::new());
    for h in truth.as_array().unwrap() {
        let name = h["haplotype"].as_str().unwrap().to_string();
        let (mut a, mut b) = (i64::MAX, 0);
        for m in h["map"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|m| m.get("flank_ref_start0").is_none())
        {
            let (s, e) = (m["hap"][0].as_i64().unwrap(), m["hap"][1].as_i64().unwrap());
            (a, b) = (a.min(s), b.max(e));
            if let Some(seg) = m.get("segment") {
                unit.insert(seg.as_str().unwrap().to_string(), e - s);
            }
        }
        tract.insert(name, (a, b, h["length_bp"].as_i64().unwrap()));
    }
    (tract, unit)
}
