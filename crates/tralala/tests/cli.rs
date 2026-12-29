//! End-to-end tests of the `tralala` binary on the synthetic toy fixture (no external tools).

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

fn tralala(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run tralala")
}

/// A copy of the toy run config writing to a fresh temp dir with `threads`.
fn toy_config(tag: &str, threads: u32) -> (PathBuf, PathBuf) {
    let dir = std::env::temp_dir().join(format!("tralala-cli-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("temp dir");
    let out = dir.join("out");
    let text = fs::read_to_string(root().join("fixtures/toy/toy.run.toml"))
        .expect("toy config")
        .replace(
            "out_dir = \"out/toy\"",
            &format!("out_dir = {:?}", out.display().to_string()),
        )
        .replace("threads = 1", &format!("threads = {threads}"));
    assert!(
        text.contains(&out.display().to_string()),
        "out_dir not replaced"
    );
    let cfg = dir.join("run.toml");
    fs::write(&cfg, text).expect("write config");
    (cfg, out)
}

fn read_fasta(p: &Path) -> BTreeMap<String, String> {
    let mut m = BTreeMap::new();
    let mut name = String::new();
    for line in fs::read_to_string(p).expect("fasta").lines() {
        if let Some(n) = line.strip_prefix('>') {
            n.clone_into(&mut name);
            m.insert(name.clone(), String::new());
        } else if let Some(s) = m.get_mut(&name) {
            s.push_str(line);
        }
    }
    m
}

fn read_fastq(p: &Path) -> BTreeMap<String, String> {
    let text = fs::read_to_string(p).expect("fastq");
    let lines: Vec<&str> = text.lines().collect();
    lines
        .chunks(4)
        .map(|r| (r[0][1..].to_owned(), r[1].to_owned()))
        .collect()
}

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

#[test]
fn validate_accepts_shipped_inputs_and_rejects_garbage() {
    let ok = tralala(&[
        "validate",
        "packs/ADTKD_MUC1/pack.json",
        "packs/HD_HTT/pack.json",
        "fixtures/toy/toy.pack.json",
        "fixtures/toy/toy.run.toml",
        "adapters/native_basic.toml",
        "adapters/fake.toml",
        "adapters/reseq2.toml",
        "adapters/pbsim3_clr.toml",
        "adapters/pbsim3_hifi.toml",
        "adapters/nanosim.toml",
        "adapters/pbsim3_ont.toml",
    ]);
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );
    let bad = std::env::temp_dir().join(format!("tralala-bad-{}.json", std::process::id()));
    fs::write(&bad, "{\"schema\": \"nope\"}").expect("write");
    let out = tralala(&["validate", bad.to_str().expect("utf8")]);
    assert_eq!(out.status.code(), Some(1));
    assert_eq!(tralala(&["frobnicate"]).status.code(), Some(2));
    let _ = fs::remove_file(bad);
}

#[test]
fn every_read_is_traceable_to_its_haplotype() {
    let (cfg, out) = toy_config("trace", 1);
    let run = tralala(&["simulate", cfg.to_str().expect("utf8")]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let haps = read_fasta(&out.join("haplotypes.fa"));
    assert_eq!(haps.len(), 2, "two copies of an autosomal locus");
    for adapter in ["native_basic", "fake"] {
        let reads = read_fastq(&out.join(format!("reads/L0.{adapter}.R1.fastq")));
        let manifest =
            fs::read_to_string(out.join(format!("reads/L0.{adapter}.manifest.tsv"))).expect("tsv");
        let rows: Vec<Vec<&str>> = manifest
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(
            rows.len(),
            reads.len(),
            "{adapter}: one manifest row per read"
        );
        assert!(!rows.is_empty(), "{adapter}: no reads");
        for r in &rows {
            let (id, hap, start, end, strand) = (r[0], r[1], r[3], r[4], r[5]);
            let seq = &reads[id];
            let (s, e): (usize, usize) = (start.parse().expect("start"), end.parse().expect("end"));
            let src = &haps[hap][s..e];
            let target = if strand == "+" {
                src.to_owned()
            } else {
                revcomp(src)
            };
            let mism = seq
                .bytes()
                .zip(target.bytes())
                .filter(|(a, b)| a != b)
                .count();
            // native_basic substitutes at 0.1 %; 150-bp reads should carry <= 5 errors.
            assert!(
                mism <= 5,
                "{adapter} {id}: {mism} mismatches against {hap}:{s}-{e}{strand}"
            );
        }
    }
    let prov: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).expect("prov"))
            .expect("json");
    assert_eq!(prov["determinism"], "exact");
    assert!(
        prov["fingerprint"]
            .as_str()
            .expect("fp")
            .starts_with("sha256:")
    );
}

fn content_hashes(out: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut m = BTreeMap::new();
    for name in ["haplotypes.fa", "truth.json", "truth.vcf"] {
        m.insert(name.to_owned(), fs::read(out.join(name)).expect("read"));
    }
    for sub in ["reads", "catalogs"] {
        for e in fs::read_dir(out.join(sub)).expect(sub) {
            let p = e.expect("entry").path();
            m.insert(
                format!("{sub}/{}", p.file_name().expect("name").to_string_lossy()),
                fs::read(&p).expect("read"),
            );
        }
    }
    m
}

#[test]
fn output_is_independent_of_threads_and_reruns() {
    let (c1, o1) = toy_config("det1", 1);
    let (c4, o4) = toy_config("det4", 4);
    for c in [&c1, &c4] {
        let r = tralala(&["simulate", c.to_str().expect("utf8")]);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    }
    let first = content_hashes(&o1);
    assert_eq!(first, content_hashes(&o4), "threads changed output bytes");

    let again = tralala(&["simulate", c1.to_str().expect("utf8")]);
    assert_eq!(
        again.status.code(),
        Some(1),
        "non-empty out_dir must be refused"
    );
    let forced = tralala(&["simulate", c1.to_str().expect("utf8"), "--force"]);
    assert!(
        forced.status.success(),
        "{}",
        String::from_utf8_lossy(&forced.stderr)
    );
    assert_eq!(first, content_hashes(&o1), "rerun changed output bytes");
}

/// Each VCF allele, by its GT index, is the haplotype between its flanks (from truth.json),
/// and REF is the reference from the padding base to END.
#[test]
fn truth_vcf_alleles_match_the_haplotypes() {
    let (cfg, out) = toy_config("vcf", 1);
    let r = tralala(&["simulate", cfg.to_str().expect("utf8")]);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let haps = read_fasta(&out.join("haplotypes.fa"));
    let truth: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).expect("truth"))
            .expect("json");
    let reference = read_fasta(&root().join("fixtures/toy/toy.fa"));
    let vcf = fs::read_to_string(out.join("truth.vcf")).expect("vcf");
    let rec: Vec<&str> = vcf.lines().last().expect("record").split('\t').collect();
    let pos: usize = rec[1].parse().expect("pos");
    let end: usize = rec[7]
        .split(';')
        .find_map(|f| f.strip_prefix("END="))
        .expect("END")
        .parse()
        .expect("end");
    let chrom_ref = &reference[&format!("{} synthetic toy reference", rec[0])];
    assert_eq!(rec[3], chrom_ref[pos - 1..end].to_ascii_uppercase());
    let alleles: Vec<&str> = std::iter::once(rec[3]).chain(rec[4].split(',')).collect();
    let gt: Vec<usize> = rec[9]
        .split(':')
        .next()
        .expect("gt")
        .split('|')
        .map(|g| g.parse().expect("idx"))
        .collect();
    let rows = truth.as_array().expect("rows");
    assert_eq!(gt.len(), rows.len());
    for (row, idx) in rows.iter().zip(gt) {
        let map = row["map"].as_array().expect("map");
        let (a, b) = (
            map[0]["hap"][1].as_u64().expect("f5"),
            map[map.len() - 1]["hap"][0].as_u64().expect("f3"),
        );
        let seq = &haps[row["haplotype"].as_str().expect("name")];
        assert_eq!(
            &alleles[idx][1..],
            &seq[usize::try_from(a).expect("a")..usize::try_from(b).expect("b")],
            "{}",
            row["haplotype"]
        );
    }
}

#[test]
fn coverage_is_converted_for_a_reads_only_adapter() {
    let (cfg, out) = toy_config("conv", 1);
    let adapters = cfg.with_file_name("adapters");
    fs::create_dir_all(&adapters).expect("adapters dir");
    let exe = root().join("fixtures/fake-sim.sh").display().to_string();
    let fake = fs::read_to_string(root().join("adapters/fake.toml"))
        .expect("fake.toml")
        .replace("\"../fixtures/fake-sim.sh\"", &format!("{exe:?}"))
        .replace(
            "quantity    = [\"coverage\", \"reads\"]",
            "quantity = [\"reads\"]\nread_len_param = \"read_len\"",
        );
    assert!(fake.contains("read_len_param"), "fake.toml layout changed");
    fs::write(adapters.join("fake.toml"), fake).expect("write adapter");
    let text = fs::read_to_string(&cfg)
        .expect("cfg")
        .replace("[\"native_basic\", \"fake\"]", "[\"fake\"]");
    fs::write(&cfg, text).expect("write cfg");
    let run = tralala(&[
        "simulate",
        cfg.to_str().expect("utf8"),
        "--adapters",
        adapters.to_str().expect("utf8"),
    ]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let read = |f: &str| -> serde_json::Value {
        serde_json::from_str(&fs::read_to_string(out.join(f)).expect(f)).expect("json")
    };
    let (prov, truth) = (read("provenance.json"), read("truth.json"));
    let conv = prov["reads"][0]["conversions"]
        .as_array()
        .expect("conversions");
    assert_eq!(conv.len(), 2, "{conv:?}");
    for (c, t) in conv.iter().zip(truth.as_array().expect("truth")) {
        assert_eq!(c["haplotype"], t["haplotype"]);
        assert_eq!(c["bases_per_read"], 50);
        let asked = c["requested"]["coverage"].as_f64().expect("coverage");
        let len = t["length_bp"].as_f64().expect("len");
        assert_eq!(
            c["passed"]["reads"].as_f64(),
            Some((asked * len / 50.0).ceil())
        );
    }
}

/// `m` with every `*.gz` entry gunzipped and renamed without `.gz`.
fn gunzipped(m: &BTreeMap<String, Vec<u8>>) -> BTreeMap<String, Vec<u8>> {
    m.iter()
        .map(|(name, bytes)| match name.strip_suffix(".gz") {
            Some(plain) => {
                let mut text = Vec::new();
                std::io::Read::read_to_end(
                    &mut flate2::read::GzDecoder::new(&bytes[..]),
                    &mut text,
                )
                .expect("gunzip");
                (plain.to_owned(), text)
            }
            None => (name.clone(), bytes.clone()),
        })
        .collect()
}

#[test]
fn gzip_output_decodes_to_the_plain_run() {
    let (plain_cfg, plain) = toy_config("gz-plain", 1);
    let mut gz = Vec::new();
    for (tag, threads) in [("gz1", 1), ("gz4", 4)] {
        let (cfg, out) = toy_config(tag, threads);
        let text = fs::read_to_string(&cfg).expect("cfg");
        let text = text.replacen("[run]\n", "[run]\ngzip = true\n", 1);
        assert!(text.contains("gzip = true"), "toy config has no [run] line");
        fs::write(&cfg, text).expect("write cfg");
        gz.push((cfg, out));
    }
    for c in [&plain_cfg, &gz[0].0, &gz[1].0] {
        let r = tralala(&["simulate", c.to_str().expect("utf8")]);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    }
    let (want, got) = (content_hashes(&plain), content_hashes(&gz[0].1));
    assert_eq!(got, content_hashes(&gz[1].1), "threads changed .gz bytes");
    let gz_names: Vec<&String> = got.keys().filter(|n| n.contains(".fastq")).collect();
    assert!(
        gz_names.len() >= 2 && gz_names.iter().all(|n| n.ends_with(".fastq.gz")),
        "{gz_names:?}"
    );
    assert_eq!(
        gunzipped(&got),
        want,
        "gzip run does not decode to the plain run"
    );
    let prov = |o: &Path| -> serde_json::Value {
        serde_json::from_str(&fs::read_to_string(o.join("provenance.json")).expect("prov"))
            .expect("json")
    };
    let (p, g) = (prov(&plain), prov(&gz[0].1));
    assert_eq!(
        p["fingerprint"], g["fingerprint"],
        "gzip changed the fingerprint"
    );
    assert_eq!(
        (p.get("gzip"), &g["gzip"]),
        (None, &serde_json::json!(true))
    );
    let again = tralala(&["simulate", gz[0].0.to_str().expect("utf8"), "--force"]);
    assert!(
        again.status.success(),
        "{}",
        String::from_utf8_lossy(&again.stderr)
    );
    assert_eq!(got, content_hashes(&gz[0].1), "gzip rerun changed bytes");
}

/// Two haplotype jobs of one locus run concurrently (`threads = 2`); every command (simulator
/// and post) gets its own existing TMPDIR inside its job directory, so tools that name scratch
/// files after their input (ccs) cannot collide.
#[test]
fn concurrent_jobs_get_their_own_tmpdir() {
    let (cfg, out) = toy_config("tmpdir", 2);
    let adapters = cfg.with_file_name("adapters");
    fs::create_dir_all(&adapters).expect("adapters dir");
    let exe = root().join("fixtures/fake-sim.sh").display().to_string();
    let post =
        r#"post = [["sh", "-c", "test -d \"$TMPDIR\" && printf %s \"$TMPDIR\" > tmpdir.txt"]]"#;
    let fake = fs::read_to_string(root().join("adapters/fake.toml"))
        .expect("fake.toml")
        .replace("\"../fixtures/fake-sim.sh\"", &format!("{exe:?}"))
        .replace("quantity    =", &format!("{post}\nquantity ="));
    assert!(fake.contains("post ="), "fake.toml layout changed");
    fs::write(adapters.join("fake.toml"), fake).expect("write adapter");
    let text = fs::read_to_string(&cfg)
        .expect("cfg")
        .replace("[\"native_basic\", \"fake\"]", "[\"fake\"]");
    fs::write(&cfg, text).expect("write cfg");
    let run = tralala(&[
        "simulate",
        cfg.to_str().expect("utf8"),
        "--adapters",
        adapters.to_str().expect("utf8"),
    ]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let mut seen = Vec::new();
    for job in fs::read_dir(out.join("work/fake")).expect("work dir") {
        let job = job.expect("entry").path();
        let tmp = fs::read_to_string(job.join("tmpdir.txt")).expect("tmpdir.txt");
        assert_eq!(Path::new(&tmp), job.join("tralala.tmp"));
        seen.push(tmp);
    }
    seen.sort();
    seen.dedup();
    assert_eq!(seen.len(), 2, "one TMPDIR per haplotype job: {seen:?}");
}

#[test]
fn two_wgs_libraries_sharing_fake_adapter_succeed_with_unique_read_names() {
    let run_two = |tag: &str, threads: u32| -> PathBuf {
        let (cfg, out) = toy_config(tag, threads);
        let text = fs::read_to_string(&cfg)
            .expect("cfg")
            .replace(
                "coverage = 10.0\nadapters = [\"native_basic\", \"fake\"]",
                "coverage = 3.0\nadapters = [\"fake\"]\n\n[[library]]\nkind = \"wgs\"\ncoverage = 5.0\nadapters = [\"fake\"]",
            );
        assert_eq!(
            text.matches("[[library]]").count(),
            2,
            "expected 2 libraries"
        );
        fs::write(&cfg, text).expect("write cfg");
        let r = tralala(&["simulate", cfg.to_str().expect("utf8")]);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        out
    };
    let (o1, o4) = (run_two("two-lib1", 1), run_two("two-lib4", 4));
    assert_eq!(content_hashes(&o1), content_hashes(&o4));
    let haps = read_fasta(&o1.join("haplotypes.fa"));
    let mut all_ids = std::collections::BTreeSet::new();
    for li in [0, 1] {
        let reads = read_fastq(&o1.join(format!("reads/L{li}.fake.R1.fastq")));
        assert!(!reads.is_empty(), "L{li} has no reads");
        for id in reads.keys() {
            assert!(all_ids.insert(id.clone()), "duplicate read id {id}");
        }
        let manifest =
            fs::read_to_string(o1.join(format!("reads/L{li}.fake.manifest.tsv"))).expect("tsv");
        for line in manifest.lines().skip(1) {
            let r: Vec<&str> = line.split('\t').collect();
            let (s, e): (usize, usize) = (r[3].parse().expect("s"), r[4].parse().expect("e"));
            let src = &haps[r[1]][s..e];
            let want = if r[5] == "+" {
                src.to_owned()
            } else {
                revcomp(src)
            };
            assert_eq!(&reads[r[0]], &want, "L{li} {}", r[0]);
        }
    }
}

#[test]
fn validate_checks_all_shipped_adapters_aligners_native_params_and_dup_loci() {
    let mut args = vec!["validate".to_owned()];
    for sub in ["adapters", "adapters/aligners"] {
        let mut files: Vec<PathBuf> = fs::read_dir(root().join(sub))
            .expect(sub)
            .map(|e| e.expect("entry").path())
            .filter(|p| p.extension().is_some_and(|e| e == "toml"))
            .collect();
        files.sort();
        assert!(!files.is_empty(), "{sub}");
        args.extend(files.into_iter().map(|p| p.display().to_string()));
    }
    let refs: Vec<&str> = args.iter().map(String::as_str).collect();
    let ok = tralala(&refs);
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );

    let dir = std::env::temp_dir().join(format!("tralala-val-bad-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("dir");
    // Broken native adapter params must fail `tralala validate`.
    let bad_native = dir.join("bad_native.toml");
    fs::write(
        &bad_native,
        "id = \"bad_native\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"banana\", bogus = \"1\" }\n",
    )
    .expect("write");
    let out = tralala(&["validate", bad_native.to_str().expect("utf8")]);
    assert_eq!(out.status.code(), Some(1));
    // Duplicate pack.id across [[locus]] must fail `tralala validate`.
    let dup_cfg = dir.join("dup.toml");
    let toy = fs::read_to_string(root().join("fixtures/toy/toy.run.toml")).expect("toy");
    let dup = format!("{toy}\n[[locus]]\npack = \"fixtures/toy/toy.pack.json\"\n");
    fs::write(&dup_cfg, dup).expect("write");
    let out = tralala(&["validate", dup_cfg.to_str().expect("utf8")]);
    assert_eq!(
        out.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("duplicate"),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn subcommand_help_exits_zero() {
    for sub in ["validate", "simulate", "assay", "fit-transitions"] {
        for flag in ["-h", "--help"] {
            let out = tralala(&[sub, flag]);
            assert!(
                out.status.success(),
                "{sub} {flag}: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            assert!(
                String::from_utf8_lossy(&out.stdout).contains("USAGE:"),
                "{sub} {flag}"
            );
        }
    }
}

fn run_cwd_sim(base: &Path, tag: &str, cwd: &Path, adapters: &Path) -> PathBuf {
    let out = base.join(format!("out_{tag}"));
    let (pack, fa, out_s) = (
        root()
            .join("fixtures/toy/toy.pack.json")
            .display()
            .to_string(),
        root().join("fixtures/toy/toy.fa").display().to_string(),
        out.display().to_string(),
    );
    let cfg = base.join(format!("{tag}.toml"));
    fs::write(
        &cfg,
        format!(
            "[run]\nseed = 7\nthreads = 1\nout_dir = {out_s:?}\n[reference.toy]\nfasta = {fa:?}\n\
             [sample]\nbuild = \"toy\"\nsex = \"XX\"\n[[locus]]\npack = {pack:?}\nflank_bp = 200\n\
             [[library]]\nkind = \"wgs\"\ncoverage = 5.0\nadapters = [\"native_cwd\"]\n"
        ),
    )
    .expect("cfg");
    let run = Command::new(env!("CARGO_BIN_EXE_tralala-sim"))
        .args([
            "simulate",
            cfg.to_str().unwrap(),
            "--adapters",
            adapters.to_str().unwrap(),
        ])
        .current_dir(cwd)
        .output()
        .expect("run");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    out
}

#[test]
fn native_fingerprint_and_read_ids_ignore_cwd_files() {
    let base = std::env::temp_dir().join(format!("tralala-cwd-det-{}", std::process::id()));
    let _ = fs::remove_dir_all(&base);
    let (clean, dirty, adapters) = (
        base.join("clean"),
        base.join("dirty"),
        base.join("adapters"),
    );
    for d in [&clean, &dirty, &adapters] {
        fs::create_dir_all(d).expect("mkdir");
    }
    for name in ["run", "unit", "true", "20"] {
        fs::write(dirty.join(name), format!("distractor-{name}")).expect("write");
    }
    fs::write(
        adapters.join("native_cwd.toml"),
        "id = \"native_cwd\"\nplatform = \"ont\"\nkind = \"native\"\n\
         params = { read_len = \"150\", error_rate = \"0.001\", del_rate = \"0.001\", \
         ins_rate = \"0.001\", repeat_del_rate = \"0.01\", repeat_ins_rate = \"0.01\", \
         repeat_indel_scale = \"run\", repeat_slip_2 = \"0.01\", repeat_slip_scale = \"unit\", \
         qual = \"20\" }\n",
    )
    .expect("adapter");
    let out_c = run_cwd_sim(&base, "c", &clean, &adapters);
    let out_d = run_cwd_sim(&base, "d", &dirty, &adapters);
    assert_eq!(content_hashes(&out_c), content_hashes(&out_d));
    let fp = |o: &Path| {
        serde_json::from_str::<serde_json::Value>(
            &fs::read_to_string(o.join("provenance.json")).unwrap(),
        )
        .unwrap()["fingerprint"]
            .clone()
    };
    assert_eq!(fp(&out_c), fp(&out_d));
    let _ = fs::remove_dir_all(&base);
}

#[test]
fn zero_job_paired_library_writes_empty_r2_and_tool_version() {
    let (cfg, out) = toy_config("zero-pe", 1);
    let dir = cfg.parent().unwrap();
    let y_pack = dir.join("toy_y.pack.json");
    let pack_text = fs::read_to_string(root().join("fixtures/toy/toy.pack.json"))
        .expect("pack")
        .replace("\"autosome\"", "\"Y\"");
    assert!(pack_text.contains("\"Y\""), "chrom_class not replaced");
    fs::write(&y_pack, pack_text).expect("y pack");
    let (y_s, out_s) = (y_pack.display().to_string(), out.display().to_string());
    fs::write(
        &cfg,
        format!(
            "[run]\nseed = 42\nout_dir = {out_s:?}\nthreads = 1\n\
             [reference.toy]\nfasta = \"fixtures/toy/toy.fa\"\n\
             [sample]\nbuild = \"toy\"\nsex = \"XX\"\n\
             [[locus]]\npack = {y_s:?}\nflank_bp = 300\n\
             [[library]]\nkind = \"wgs\"\ncoverage = 10.0\nadapters = [\"native_basic\"]\n"
        ),
    )
    .expect("cfg");
    let run = tralala(&["simulate", cfg.to_str().unwrap()]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    for mate in ["R1", "R2"] {
        let p = out.join(format!("reads/L0.native_basic.{mate}.fastq"));
        assert!(p.is_file(), "missing {}", p.display());
        assert_eq!(fs::read(&p).expect("read").len(), 0);
    }
    let prov: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("provenance.json")).expect("prov"))
            .expect("json");
    let ver = prov["reads"][0]["tool_version"].as_str().unwrap_or("");
    assert!(ver.starts_with("tralala-native/"), "tool_version={ver:?}");
    let _ = fs::remove_dir_all(dir);
}

#[test]
fn binary_is_named_tralala_sim_and_reports_version() {
    let bin = Path::new(env!("CARGO_BIN_EXE_tralala-sim"));
    assert_eq!(
        bin.file_stem().and_then(|s| s.to_str()),
        Some("tralala-sim")
    );
    let out = Command::new(bin)
        .arg("--version")
        .output()
        .expect("version");
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8_lossy(&out.stdout),
        concat!("tralala ", env!("CARGO_PKG_VERSION"), "\n")
    );
}

#[test]
fn sweep_and_gzip_outputs_match_across_thread_counts() {
    let run = |t: u32| -> Vec<(String, Vec<u8>)> {
        let (cfg, out) = toy_config(&format!("sw{t}"), t);
        let s = fs::read_to_string(&cfg).unwrap();
        let s = s.replacen("[run]\n", "[run]\ngzip = true\n", 1);
        let s = s.replace("native_basic\", \"fake", "native_illumina_pcrfree")
            + "\n[sweep]\n\"locus.0.haplotype.1.lengths.aag\" = [5, 7, 9, 11]\n";
        fs::write(&cfg, s).unwrap();
        let o = tralala(&["simulate", cfg.to_str().unwrap()]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let mut v = vec![("tsv".into(), fs::read(out.join("sweep.tsv")).unwrap())];
        for i in 0..4 {
            v.extend(content_hashes(&out.join(format!("sweep-{i:04}"))));
        }
        v
    };
    let base = run(1);
    for t in [2, 7, 16] {
        assert_eq!(base, run(t), "threads={t}");
    }
}
