//! Tests for `CommandAdapter` (fake simulator, origins, failures).

use super::*;
use crate::io::tests::TempDir;

fn adapters_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../adapters")
}

fn fake(edit: impl Fn(&mut AdapterDef), work: &TempDir) -> CommandAdapter {
    let mut def = AdapterDef::from_toml(include_str!("../../../../adapters/fake.toml")).unwrap();
    edit(&mut def);
    CommandAdapter::new(def, &adapters_dir(), &work.0).unwrap()
}

fn seq() -> Vec<u8> {
    (0..300u32)
        .map(|i| b"ACGT"[((i * 7 + i.div_euclid(5)) % 4) as usize])
        .collect()
}

fn job(seq: &[u8], quantity: Quantity) -> HaploidJob<'_> {
    HaploidJob {
        record: "hap1",
        sequence: seq,
        quantity,
        seed: 99,
        threads: 1,
    }
}

#[test]
fn render_drops_optional_pairs() {
    let work = TempDir::new("render");
    let a = fake(|_| {}, &work);
    let s = seq();
    let v = a
        .values(
            &job(&s, Quantity::Coverage(2.5)),
            Path::new("/o"),
            Path::new("/o/hap1.fa"),
        )
        .unwrap();
    let argv = a.render(&v).unwrap();
    assert!(
        argv[0].ends_with("adapters/../fixtures/fake-sim.sh"),
        "{argv:?}"
    );
    let expect = [
        "--input",
        "/o/hap1.fa",
        "--seed",
        "100",
        "--out",
        "/o",
        "--coverage",
        "2.5",
        "--len",
        "50",
    ];
    assert_eq!(&argv[1..], expect);
    let q = a
        .values(
            &job(&s, Quantity::Reads(3)),
            Path::new("/o"),
            Path::new("/o/h.fa"),
        )
        .unwrap();
    assert_eq!(
        a.render(&q).unwrap()[7..9],
        ["--reads".to_string(), "3".into()]
    );
    // A required placeholder that is unset is an error, not a silently dropped token.
    let strict = fake(|d| d.optional_pairs.clear(), &work);
    assert!(strict.render(&q).is_err());
    // A coverage-only tool with a declared read length gets reads converted to coverage.
    let cov_only = fake(
        |d| {
            d.quantity = vec!["coverage".into()];
            d.read_len_param = Some("read_len".into());
        },
        &work,
    );
    let v = cov_only
        .values(
            &job(&s, Quantity::Reads(3)),
            Path::new("/o"),
            Path::new("/o/h.fa"),
        )
        .unwrap();
    assert_eq!(v["coverage"], "0.5"); // 3 * 50 / 300
    assert!(!v.contains_key("reads"));
}

#[test]
fn quantity_conversion() {
    let def = |accepts: &str, len: Option<&str>, mates: usize| {
        let mut d = AdapterDef::from_toml(include_str!("../../../../adapters/fake.toml")).unwrap();
        d.quantity = vec![accepts.into()];
        d.read_len_param = len.map(String::from);
        d.outputs.as_mut().unwrap().reads = vec!["{out_dir}/r.fq".into(); mates];
        d
    };
    let reads_only = def("reads", Some("read_len"), 1);
    // ceil(2.5 * 300 / 50) = 15 exactly; 2.51 rounds up to 16; native quantities pass through.
    let q = |d: &AdapterDef, q, len| tool_quantity(d, q, len).unwrap();
    assert_eq!(
        q(&reads_only, Quantity::Coverage(2.5), 300),
        (Quantity::Reads(15), Some(50))
    );
    assert_eq!(
        q(&reads_only, Quantity::Coverage(2.51), 300),
        (Quantity::Reads(16), Some(50))
    );
    assert_eq!(
        q(&reads_only, Quantity::Reads(4), 300),
        (Quantity::Reads(4), None)
    );
    // Paired output: a read is a pair, 2 x 50 bases.
    assert_eq!(
        q(
            &def("reads", Some("read_len"), 2),
            Quantity::Coverage(1.0),
            1000
        ),
        (Quantity::Reads(10), Some(100))
    );
    assert_eq!(
        q(
            &def("coverage", Some("read_len"), 2),
            Quantity::Reads(3),
            400
        ),
        (Quantity::Coverage(0.75), Some(100))
    );
    // A 30 bp haplotype clips 50 bp reads to 30: 4 reads are 4x depth, not 4 * 50 / 30.
    assert_eq!(
        q(
            &def("coverage", Some("read_len"), 1),
            Quantity::Reads(4),
            30
        ),
        (Quantity::Coverage(4.0), Some(30))
    );
    let e = tool_quantity(&def("coverage", None, 1), Quantity::Reads(3), 300).unwrap_err();
    assert!(
        e.contains("not accepted") && e.contains("set read_len_param"),
        "{e}"
    );
    assert!(tool_quantity(&reads_only, Quantity::Coverage(f64::NAN), 300).is_err());
    assert!(tool_quantity(&reads_only, Quantity::Coverage(1.0), 0).is_err());
}

/// gzip `parts` as one member each, concatenated (multi-member, as some tools write).
fn gz(parts: &[&str]) -> Vec<u8> {
    use std::io::Write;
    let mut out = Vec::new();
    for p in parts {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(p.as_bytes()).unwrap();
        out.extend(e.finish().unwrap());
    }
    out
}

#[test]
fn gzip_fastq_and_maf() {
    let s = seq();
    let (src, w) = (TempDir::new("gzsrc"), TempDir::new("gz"));
    let fq = "@S1_1\nACGTA\n+\nIIIII\n";
    let fq2 = "@S1_2\nACG\n+\nIII\n";
    fs::write(src.0.join("sim_0001.fq.gz"), gz(&[fq, fq2])).unwrap();
    let maf = "a\ns hap1 10 5 + 300 ACGTA\ns S1_1 0 5 + 5 ACGTA\n\n\
               a\ns hap1 40 3 + 300 ACG\ns S1_2 0 3 - 3 ACG\n";
    fs::write(src.0.join("sim_0001.maf.gz"), gz(&[maf])).unwrap();
    let script = format!("cp {}/* \"$0\"", src.0.display());
    let copy = sh(&["-c", &script, "{out_dir}"], 0);
    let maf_adapter = |d: &mut AdapterDef| {
        copy(d);
        d.outputs.as_mut().unwrap().truth = Some("{out_dir}/*.maf.gz".into());
        d.origin.as_mut().unwrap().kind = "maf".into();
    };
    let out = fake(maf_adapter, &w)
        .simulate(&job(&s, Quantity::Reads(2)))
        .unwrap();
    let names: Vec<&str> = out.r1.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(names, ["S1_1", "S1_2"]);
    assert_eq!(out.origins, [Some((10, 15, '+')), Some((40, 43, '-'))]);
    // A corrupt .gz is a hard error naming the file.
    fs::write(src.0.join("sim_0001.maf.gz"), b"not gzip").unwrap();
    let e = fake(maf_adapter, &w)
        .simulate(&HaploidJob {
            record: "bad",
            ..job(&s, Quantity::Reads(2))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("bad/sim_0001.maf.gz"), "{e}");
}

#[test]
fn zmw_spans_from_subreads() {
    assert_eq!(zmw("S1/7/ccs"), Ok("S1/7"));
    assert_eq!(zmw("m64011_190830/12/0_812"), Ok("m64011_190830/12"));
    assert!(zmw("S1_7").is_err() && zmw("7/ccs").is_err());
    // PBSIM3 multi-pass: one block per pass, all on the ZMW's template.
    let maf = "a\ns hap1 10 5 + 300 ACGTA\ns S1/1/0 0 5 + 5 ACGTA\n\n\
               a\ns hap1 10 5 + 300 ACGTA\ns S1/1/1 0 5 + 5 ACGTA\n\n\
               a\ns hap1 40 3 + 300 ACG\ns S1/2/0 0 3 - 3 ACG\n";
    let spans = zmw_spans(&parse_maf(maf).unwrap()).unwrap();
    assert_eq!(
        spans,
        BTreeMap::from([
            ("S1/1".to_string(), (10, 15, '+')),
            ("S1/2".to_string(), (40, 43, '-'))
        ])
    );
    let split = maf.replace("S1/2/0", "S1/1/2");
    let e = zmw_spans(&parse_maf(&split).unwrap()).unwrap_err();
    assert!(e.contains("ZMW S1/1: subreads disagree"), "{e}");
    let flat = maf.replace("S1/2/0", "S1_2");
    assert!(zmw_spans(&parse_maf(&flat).unwrap()).is_err());
}

#[test]
fn maf_zmw_maps_ccs_reads_to_their_zmw() {
    let s = seq();
    let (src, w) = (TempDir::new("zmwsrc"), TempDir::new("zmw"));
    let fq = "@S1/2/ccs np=10 rq=0.999\nACG\n+\n~~~\n@S1/1/ccs np=9 rq=0.998\nACGTA\n+\n~~~~~\n";
    fs::write(src.0.join("sim.hifi.fastq"), fq).unwrap();
    let maf = "a\ns hap1 10 5 + 300 ACGTA\ns S1/1/0 0 5 + 5 ACGTA\n\n\
               a\ns hap1 10 5 + 300 ACGTA\ns S1/1/1 0 5 + 5 ACGTA\n\n\
               a\ns hap1 40 3 + 300 ACG\ns S1/2/0 0 3 - 3 ACG\n";
    fs::write(src.0.join("sim_0001.maf.gz"), gz(&[maf])).unwrap();
    let copy = sh(
        &[
            "-c",
            &format!("cp {}/* \"$0\"", src.0.display()),
            "{out_dir}",
        ],
        0,
    );
    let hifi = |d: &mut AdapterDef| {
        copy(d);
        d.outputs.as_mut().unwrap().reads = vec!["{prefix}.hifi.fastq".into()];
        d.outputs.as_mut().unwrap().truth = Some("{prefix}_0001.maf.gz".into());
        d.origin.as_mut().unwrap().kind = "maf_zmw".into();
    };
    let out = fake(hifi, &w)
        .simulate(&job(&s, Quantity::Reads(2)))
        .unwrap();
    let names: Vec<&str> = out.r1.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(names, ["S1/2/ccs", "S1/1/ccs"]);
    assert_eq!(out.origins, [Some((40, 43, '-')), Some((10, 15, '+'))]);
    // A consensus read whose ZMW has no subread in the MAF is a hard error.
    fs::write(src.0.join("sim.hifi.fastq"), "@S1/3/ccs\nA\n+\n~\n").unwrap();
    let e = fake(hifi, &w)
        .simulate(&HaploidJob {
            record: "lost",
            ..job(&s, Quantity::Reads(1))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("read S1/3/ccs not in the truth file"), "{e}");
}

#[test]
fn fake_sim_end_to_end() {
    let s = seq();
    let (w1, w2) = (TempDir::new("e2e1"), TempDir::new("e2e2"));
    let out = fake(|_| {}, &w1)
        .simulate(&job(&s, Quantity::Reads(8)))
        .unwrap();
    assert_eq!(out.r1.len(), 8);
    assert!(out.r2.is_none());
    assert_eq!(
        (out.determinism, out.tool_version.as_str()),
        (Determinism::Exact, "fake-sim 1.0")
    );
    for (r, o) in out.r1.iter().zip(&out.origins) {
        let (start, end, strand) = o.unwrap();
        let t = &s[usize::try_from(start).unwrap()..usize::try_from(end).unwrap()];
        assert_eq!(
            r.seq,
            if strand == '+' {
                t.to_vec()
            } else {
                revcomp(t)
            },
            "{}",
            r.name
        );
    }
    let again = fake(|_| {}, &w2)
        .simulate(&job(&s, Quantity::Reads(8)))
        .unwrap();
    assert_eq!((out.r1, out.origins), (again.r1, again.origins));
    // The job directory must be fresh: a second run into the same one is refused.
    assert!(
        fake(|_| {}, &w1)
            .simulate(&job(&s, Quantity::Reads(8)))
            .is_err()
    );
}

#[test]
fn sorted_exact_sorts_by_name() {
    let s = seq();
    let w = TempDir::new("sorted");
    let a = fake(
        |d| d.seed.as_mut().unwrap().determinism = Determinism::SortedExact,
        &w,
    );
    let out = a.simulate(&job(&s, Quantity::Reads(12))).unwrap();
    let names: Vec<&str> = out.r1.iter().map(|r| r.name.as_str()).collect();
    assert!(names.is_sorted() && names.len() == 12, "{names:?}");
    assert!(
        names[0].starts_with("fake10:"),
        "byte order, not numeric: {names:?}"
    );
    let parsed: Vec<Origin> = out
        .r1
        .iter()
        .map(|r| a.def.origin.as_ref().unwrap().name_origin(&r.name).unwrap())
        .collect();
    assert_eq!(parsed, out.origins);
}

#[test]
fn zero_expected_reads_skip_the_tool() {
    // A job that rounds to 0 reads yields none without running the tool (here one that fails).
    let (s, w) = (seq(), TempDir::new("zero"));
    let mut a = fake(|d| d.args.push("--fail".into()), &w);
    a.def.read_len_param = Some("read_len".into());
    // 0.08 * 300 / 50 = 0.48 rounds to 0; 0.09 -> 0.54 rounds to 1 and runs the (failing) tool.
    for q in [Quantity::Reads(0), Quantity::Coverage(0.08)] {
        let out = a.simulate(&job(&s, q)).unwrap();
        let empty = out.r1.is_empty() && out.r2.is_none() && out.origins.is_empty();
        assert!(empty && out.argv.is_empty() && out.post_argv.is_empty());
        assert_eq!(out.determinism, Determinism::Exact);
        assert_eq!(out.tool_version, "fake-sim 1.0");
    }
    assert_eq!(
        expected_reads(&a.def, Quantity::Coverage(0.09), 300),
        Some(1)
    );
    assert!(a.simulate(&job(&s, Quantity::Coverage(0.09))).is_err());
}

/// Turn the fake adapter into `sh -c <script>` with a gz output glob.
fn sh(args: &[&str], timeout_s: u64) -> impl Fn(&mut AdapterDef) + use<> {
    let args: Vec<String> = args.iter().map(|a| (*a).to_string()).collect();
    move |d: &mut AdapterDef| {
        d.executable = Some("sh".into());
        d.version_cmd.clear();
        d.optional_pairs.clear();
        d.args.clone_from(&args);
        d.timeout_s = timeout_s;
        d.outputs.as_mut().unwrap().reads = vec!["{out_dir}/*.fq.gz".into()];
    }
}

#[test]
fn failures_are_simulator_errors() {
    let s = seq();
    let w = TempDir::new("fail");
    let failing = fake(|d| d.args.push("--fail".into()), &w);
    let e = failing
        .simulate(&job(&s, Quantity::Reads(1)))
        .unwrap_err()
        .to_string();
    assert!(e.contains("failing on request"), "{e}");
    let slow = fake(sh(&["-c", "sleep 10"], 1), &w);
    let e = slow
        .simulate(&HaploidJob {
            record: "t",
            ..job(&s, Quantity::Reads(1))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("timed out"), "{e}");
    let none = fake(sh(&["-c", "true"], 0), &w);
    let e = none
        .simulate(&HaploidJob {
            record: "n",
            ..job(&s, Quantity::Reads(1))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("no output matches"), "{e}");
    // A version flag the tool rejects (PBSIM3 3.0.5 and `--version`) is an error, not "unknown".
    let probe = fake(
        |d| {
            sh(&["-c", "true"], 0)(d);
            d.version_cmd = vec!["-c".into(), "echo bad flag >&2; exit 3".into()];
        },
        &w,
    );
    let e = probe
        .simulate(&HaploidJob {
            record: "v",
            ..job(&s, Quantity::Reads(1))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("version probe") && e.contains("bad flag"), "{e}");
    assert!(
        fake(|_| {}, &w)
            .simulate(&HaploidJob {
                record: "../x",
                ..job(&s, Quantity::Reads(1))
            })
            .is_err()
    );
}

#[test]
fn toy_run_config_parses() {
    let cfg = tralala_core::config::RunConfig::from_toml(include_str!(
        "../../../../fixtures/toy/toy.run.toml"
    ))
    .unwrap();
    let tralala_core::config::Library::Wgs { adapters, .. } = &cfg.library[0] else {
        panic!("expected wgs library");
    };
    for id in adapters {
        let text = fs::read_to_string(adapters_dir().join(format!("{id}.toml"))).unwrap();
        assert_eq!(&AdapterDef::from_toml(&text).unwrap().id, id);
    }
}

#[test]
fn globbing() {
    assert!(glob_match(
        "sim_*aligned_reads.fastq",
        "sim_aligned_reads.fastq"
    ));
    assert!(glob_match(
        "sim_*aligned_reads.fastq",
        "sim_unaligned_reads.fastq"
    ));
    assert!(glob_match("sim*.fq", "sim_0001.fq"));
    assert!(glob_match("a*b*c", "abc") && glob_match("a*b*c", "aXbYc"));
    assert!(!glob_match("sim*.fq", "sim_0001.fq.gz"));
    assert!(!glob_match("a*b*c", "acb"));
    assert!(glob_match("exact", "exact") && !glob_match("exact", "exact2"));
}

#[test]
fn maf_origins() {
    let maf = "##maf version=1\n\
               a\ns hap1 10 5 + 100 ACGTA\ns S1_1 0 5 + 5 ACGTA\n\n\
               a\ns hap1 40 3 + 100 ACG\ns S1_2 0 3 - 3 ACG\n\n\
               a\ns hap1 90 5 - 100 ACGTA\ns S1_3 0 5 + 5 ACGTA\n";
    let m = parse_maf(maf).unwrap();
    assert_eq!(m["S1_1"], (10, 15, '+'));
    assert_eq!(m["S1_2"], (40, 43, '-'));
    assert_eq!(m["S1_3"], (5, 10, '-'));
    assert!(parse_maf("a\ns hap1 x 5 + 100 A\n").is_err());
}

/// G14 argv contract: every shipped command adapter renders this fixed job to the argv in
/// `fixtures/argv/expected.json` (`argv[0]` as written in the TOML). Re-bless with
/// `TRALALA_BLESS=1 make test` after a deliberate template change.
#[test]
fn shipped_adapters_render_expected_argv() {
    let seq = vec![b'A'; 1000];
    let (out, input) = (Path::new("/w/hap1"), Path::new("/w/hap1/hap1.fa"));
    let work = TempDir::new("g14");
    let mut got = serde_json::Map::new();
    let mut files: Vec<PathBuf> = fs::read_dir(adapters_dir())
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "toml"))
        .collect();
    files.sort();
    for f in files {
        let def = AdapterDef::from_toml(&fs::read_to_string(&f).unwrap()).unwrap();
        if def.kind != AdapterKind::Command {
            continue;
        }
        let exe = def.executable.clone().unwrap();
        let a = CommandAdapter::new(def, &adapters_dir(), &work.0).unwrap();
        let mut per = serde_json::Map::new();
        for (name, q) in [
            ("coverage", Quantity::Coverage(12.5)),
            ("reads", Quantity::Reads(40)),
        ] {
            let j = HaploidJob {
                seed: 12_345_678_901_234_567_890,
                threads: 2,
                ..job(&seq, q)
            };
            let values = a.values(&j, out, input).unwrap();
            let mut argv = a.render(&values).unwrap();
            argv[0].clone_from(&exe);
            per.insert(name.into(), argv.into());
            // `post` steps are part of the contract too (only when present).
            if !a.def.post.is_empty() && name == "coverage" {
                per.insert("post".into(), a.render_post(&values).unwrap().into());
            }
        }
        got.insert(a.def.id.clone(), per.into());
    }
    let path = adapters_dir().join("../fixtures/argv/expected.json");
    let got = serde_json::to_string_pretty(&got).unwrap() + "\n";
    if std::env::var_os("TRALALA_BLESS").is_some() {
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, &got).unwrap();
    }
    let want = fs::read_to_string(&path).unwrap_or_default();
    assert!(
        got == want,
        "argv contract changed; re-bless with TRALALA_BLESS=1 if deliberate:\n{got}"
    );
}

#[test]
fn post_commands_run_in_order_and_fail_hard() {
    let s = seq();
    let w = TempDir::new("post");
    // The tool writes fake_reads.fq; two post steps move it to the declared output.
    let moved = fake(
        |d| {
            d.outputs.as_mut().unwrap().reads = vec!["{out_dir}/final.fq".into()];
            d.post = vec![
                vec![
                    "mv".into(),
                    "{out_dir}/fake_reads.fq".into(),
                    "{out_dir}/mid.fq".into(),
                ],
                vec![
                    "mv".into(),
                    "{out_dir}/mid.fq".into(),
                    "{out_dir}/final.fq".into(),
                ],
            ];
        },
        &w,
    );
    let out = moved.simulate(&job(&s, Quantity::Reads(5))).unwrap();
    assert_eq!(out.r1.len(), 5);
    assert_eq!(out.post_argv.len(), 2);
    assert!(
        out.post_argv[1][2].ends_with("hap1/final.fq"),
        "{:?}",
        out.post_argv
    );
    let failing = fake(|d| d.post = vec![vec!["false".into()]], &w);
    let e = failing
        .simulate(&HaploidJob {
            record: "p",
            ..job(&s, Quantity::Reads(1))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("false") && e.contains("exit status"), "{e}");
}

#[test]
fn mates_pair_by_name() {
    let w = TempDir::new("mates");
    let a = fake(|_| {}, &w);
    let rec = |n: &str| FastqRecord {
        name: n.into(),
        seq: b"A".to_vec(),
        qual: b"I".to_vec(),
        tags: String::new(),
    };
    let r1 = [rec("x/1"), rec("y")];
    assert!(a.check_mates(&r1, &[rec("x/2"), rec("y")]).is_ok());
    let e = a
        .check_mates(&r1, &[rec("x/2"), rec("z")])
        .unwrap_err()
        .to_string();
    assert!(e.contains("mate 2") && e.contains("\"z\""), "{e}");
    assert!(a.check_mates(&r1, &[rec("x/2")]).is_err(), "count");
}

#[test]
fn sam_origins() {
    // Pair p: R1 + at 11 (10M), R2 - at 41 (5M2D3M -> 10 bp); secondary record ignored.
    // Single s: reverse, soft clip and insertion do not consume the reference. Unmapped u.
    let sam = "@HD\tVN:1.6\n\
        p\t99\thap\t11\t60\t10M\t=\t41\t40\tACGTACGTAC\t*\n\
        p\t147\thap\t41\t60\t5M2D3M\t=\t11\t-40\tACGTACGT\t*\n\
        p\t355\thap\t90\t0\t10M\t*\t0\t0\tACGTACGTAC\t*\n\
        s\t16\thap\t5\t60\t2S3M1I4M\t*\t0\t0\tACGTACGTAC\t*\n\
        u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n";
    let m = parse_sam(sam).unwrap();
    assert_eq!(m["p"], Some((10, 50, '+')));
    assert_eq!(m["s"], Some((4, 11, '-')));
    assert_eq!(m["u"], None);
    assert_eq!(mate_key("p/1"), "p");
    assert!(
        parse_sam("r\t0\thap\t0\t60\t3M\t*\t0\t0\tACG\t*\n").is_err(),
        "POS 0"
    );
    assert!(
        parse_sam("r\t0\thap\t1\t60\t3Q\t*\t0\t0\tACG\t*\n").is_err(),
        "CIGAR"
    );
    assert!(parse_sam("r\t0\thap\n").is_err(), "short");
}

#[test]
fn multi_record_templates_map_back_even_when_zmw_is_filtered() {
    let (src, w) = (TempDir::new("tplsrc"), TempDir::new("tpl"));
    // Pick a seed where t0 (5 bp) draws '-' and t2 (4 bp) draws '+'; t1 is filtered by ccs.
    let seed = (0..100)
        .find(|&s| {
            let mut r = tralala_core::rng::Stream::new(s, "template_strand");
            let (a, _, c) = (r.below(2), r.below(2), r.below(2));
            a == 1 && c == 0
        })
        .unwrap();
    let fq = "@S/3/ccs\trq:f:0.999\nACGT\n+\n~~~~\n@S/1/ccs\trq:f:0.998\ntAC\n+\n~~~\n";
    fs::write(src.0.join("sim.hifi.fastq"), fq).unwrap();
    let maf = "a\ns t0 0 3 + 5 tAC\ns S/1/0 0 3 + 3 tAC\n\n\
               a\ns t1 0 6 + 6 AAAAAA\ns S/2/0 0 6 + 6 AAAAAA\n\n\
               a\ns t2 0 4 + 4 ACGT\ns S/3/0 0 4 + 4 ACGT\n";
    fs::write(src.0.join("sim.maf.gz"), gz(&[maf])).unwrap();
    let script = format!("cp {}/* \"$0\"", src.0.display());
    let adapter = fake(
        |d| {
            d.executable = Some("sh".into());
            d.version_cmd.clear();
            d.outputs.as_mut().unwrap().reads = vec!["{prefix}.hifi.fastq".into()];
            d.outputs.as_mut().unwrap().truth = Some("{prefix}_0001.maf.gz".into());
            d.origin.as_mut().unwrap().kind = "maf_zmw".into();
            d.template = Some(tralala_core::adapter::TemplateSpec {
                args: vec!["-c".into(), script.clone(), "{out_dir}".into()],
                post: Vec::new(),
                reads: Vec::new(),
                truth: Some("{prefix}.maf.gz".into()),
            });
        },
        &w,
    );
    let seqs: [&[u8]; 3] = [b"ACGTa", b"TTTTTT", b"ACGT"];
    let out = adapter
        .simulate_templates(&TemplateJob {
            record: "hap1",
            templates: &seqs,
            seed,
            threads: 1,
        })
        .unwrap();
    let written = fs::read_to_string(w.0.join("hap1/hap1.fa")).unwrap();
    assert!(written.contains(">t0\ntACGT\n") && written.contains(">t2\nACGT\n"));
    assert_eq!(out.templates, [2, 0]);
    assert_eq!(out.reads.origins, [Some((0, 4, '+')), Some((2, 5, '-'))]);

    // Out-of-range template index in truth is a hard error.
    let bad = adapter.simulate_templates(&TemplateJob {
        record: "hap2",
        templates: &seqs[..2],
        seed,
        threads: 1,
    });
    assert!(
        bad.unwrap_err()
            .to_string()
            .contains("unknown template record \"t2\"")
    );
}

#[test]
fn version_probe_is_cached_across_jobs() {
    let w = TempDir::new("vercache");
    let hits = w.0.join("hits");
    let sim = adapters_dir().join("../fixtures/fake-sim.sh");
    let a = fake(
        |d| {
            d.executable = Some("sh".into());
            d.version_cmd = vec![
                "-c".into(),
                format!("echo x >> {} && echo v1.2", hits.display()),
            ];
            d.args.insert(0, sim.to_str().unwrap().into());
        },
        &w,
    );
    let s = seq();
    for r in ["hap1", "hap2"] {
        let out = a
            .simulate(&HaploidJob {
                record: r,
                ..job(&s, Quantity::Reads(1))
            })
            .unwrap();
        assert_eq!(out.tool_version, "v1.2");
    }
    assert_eq!(fs::read_to_string(hits).unwrap().lines().count(), 1);
}
