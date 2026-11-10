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

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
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
    let cov_only = fake(|d| d.quantity = vec!["coverage".into()], &work);
    assert!(
        cov_only
            .values(
                &job(&s, Quantity::Reads(3)),
                Path::new("/o"),
                Path::new("/o/h.fa")
            )
            .is_err()
    );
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

/// Turn the fake adapter into `sh -c <script>` with a gz output glob.
fn sh(args: &'static [&'static str], timeout_s: u64) -> impl Fn(&mut AdapterDef) {
    move |d: &mut AdapterDef| {
        d.executable = Some("sh".into());
        d.version_cmd.clear();
        d.optional_pairs.clear();
        d.args = args.iter().map(|a| (*a).to_string()).collect();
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
    let gz = fake(sh(&["-c", "touch {out_dir}/x.fq.gz"], 0), &w);
    let e = gz
        .simulate(&HaploidJob {
            record: "g",
            ..job(&s, Quantity::Reads(1))
        })
        .unwrap_err()
        .to_string();
    assert!(e.contains("gzip output is unsupported"), "{e}");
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
