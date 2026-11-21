//! Tests for adapter definitions, name templates and `NativeBasic`.

use super::native::revcomp;
use super::*;

fn read_adapter(name: &str) -> &'static str {
    match name {
        "native_basic" => include_str!("../../../../adapters/native_basic.toml"),
        "fake" => include_str!("../../../../adapters/fake.toml"),
        "reseq2" => include_str!("../../../../adapters/reseq2.toml"),
        "pbsim3_clr" => include_str!("../../../../adapters/pbsim3_clr.toml"),
        "pbsim3_hifi" => include_str!("../../../../adapters/pbsim3_hifi.toml"),
        "nanosim" => include_str!("../../../../adapters/nanosim.toml"),
        "pbsim3_ont" => include_str!("../../../../adapters/pbsim3_ont.toml"),
        _ => unreachable!(),
    }
}

#[test]
fn shipped_adapters_parse() {
    let names = [
        "native_basic",
        "fake",
        "reseq2",
        "pbsim3_clr",
        "pbsim3_hifi",
        "nanosim",
        "pbsim3_ont",
    ];
    for name in names {
        let def = AdapterDef::from_toml(read_adapter(name)).unwrap();
        assert_eq!(def.id, name);
    }
    let nanosim = AdapterDef::from_toml(read_adapter("nanosim")).unwrap();
    assert_eq!(nanosim.seed.unwrap().determinism, Determinism::None);
    let native = AdapterDef::from_toml(read_adapter("native_basic")).unwrap();
    let nb = NativeBasic::from_def(&native).unwrap();
    assert_eq!(
        (nb.read_len, nb.fragment_mean, nb.qual),
        (150, Some(400), 30)
    );
}

const FAKE: &str = r#"
id = "t"
platform = "illumina"
kind = "command"
executable = "x"
args = ["--in", "{input}", "--seed", "{seed}", "-p", "{param.opt}"]
optional_pairs = [["-p", "{param.opt}"]]
quantity = ["coverage"]
[seed]
mode = "flag"
min = 5
max = 9
determinism = "exact"
[outputs]
reads = ["{out_dir}/r.fq"]
format = "fastq"
[origin]
kind = "haplotype_only"
"#;

fn problems(text: &str) -> Vec<String> {
    match AdapterDef::from_toml(text) {
        Err(crate::Error::InvalidAdapter { problems, .. }) => problems,
        other => panic!("expected InvalidAdapter, got {other:?}"),
    }
}

#[test]
fn validation_rejects_bad_templates() {
    assert!(AdapterDef::from_toml(FAKE).is_ok());
    let p = problems(&FAKE.replace("{seed}\"", "{sed}\""));
    assert!(p[0].contains("unknown placeholder {sed}"), "{p:?}");
    let p = problems(&FAKE.replace("optional_pairs = [[\"-p\", \"{param.opt}\"]]", ""));
    assert!(p[0].contains("{param.opt} is not in params"), "{p:?}");
    let p = problems(&FAKE.replace("min = 5", "min = 10"));
    assert!(p[0].contains("seed.min 10 > seed.max 9"), "{p:?}");
    assert!(
        problems(&FAKE.replace(
            "[seed]\nmode = \"flag\"\nmin = 5\nmax = 9\ndeterminism = \"exact\"\n",
            ""
        ))
        .contains(&"command adapter needs [seed]".to_string())
    );
    let p = problems(&FAKE.replace("executable = \"x\"\n", ""));
    assert!(
        p.contains(&"command adapter needs executable".to_string()),
        "{p:?}"
    );
    let p = problems(&FAKE.replace(
        "kind = \"command\"",
        "kind = \"command\"\nread_len_param = \"l\"",
    ));
    assert!(p[0].contains("read_len_param \"l\""), "{p:?}");
    let p = problems(&FAKE.replace(
        "kind = \"command\"",
        "kind = \"command\"\nskip_rounded_zero = true",
    ));
    assert!(
        p.contains(&"skip_rounded_zero needs read_len_param".to_string()),
        "{p:?}"
    );
    let p = problems(&FAKE.replace(
        "kind = \"haplotype_only\"",
        "kind = \"haplotype_only\"\ndescending_is_reverse = true",
    ));
    assert!(p[0].contains("needs kind name_regex"), "{p:?}");
    let p = problems(&format!("post = [[]]\n{FAKE}"));
    assert!(p[0].contains("post commands must not be empty"), "{p:?}");
    let p = problems(&format!("post = [[\"ccs\", \"{{bogus}}\"]]\n{FAKE}"));
    assert!(p[0].contains("unknown placeholder {bogus}"), "{p:?}");
    let p = problems("id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nexecutable = \"y\"\n");
    assert_eq!(
        p,
        vec!["native adapter must not set executable".to_string()]
    );
    // Unknown keys are TOML errors, not silently ignored.
    assert!(matches!(
        AdapterDef::from_toml(&format!("bogus = 1\n{FAKE}")),
        Err(crate::Error::Toml(_))
    ));
}

#[test]
fn maf_zmw_needs_truth() {
    let p = problems(&FAKE.replace("haplotype_only", "maf_zmw"));
    assert_eq!(p, vec!["origin maf_zmw needs outputs.truth".to_string()]);
    let zmw = FAKE.replace(
        "format = \"fastq\"",
        "format = \"fastq\"\ntruth = \"{out_dir}/s.maf\"",
    );
    assert!(AdapterDef::from_toml(&zmw.replace("haplotype_only", "maf_zmw")).is_ok());
}

#[test]
fn map_seed_ranges() {
    let mut def = AdapterDef::from_toml(FAKE).unwrap();
    assert_eq!(def.map_seed(0), 5);
    assert_eq!(def.map_seed(4), 9);
    assert_eq!(def.map_seed(u64::MAX), 5); // u64::MAX % 5 == 0
    let s = def.seed.as_mut().unwrap();
    (s.min, s.max) = (0, u64::MAX);
    assert_eq!(def.map_seed(u64::MAX), u64::MAX);
    let s = def.seed.as_mut().unwrap();
    (s.min, s.max) = (1, u64::MAX);
    assert_eq!(def.map_seed(u64::MAX), 1); // u64::MAX % u64::MAX == 0
    assert_eq!(def.map_seed(3), 4);
    let s = def.seed.as_mut().unwrap();
    (s.min, s.max) = (7, 7);
    assert_eq!(def.map_seed(123_456), 7);
}

fn origin(t: &str, base: u8) -> OriginSpec {
    OriginSpec {
        kind: "name_regex".into(),
        regex: Some(t.into()),
        coord_base: base,
        descending_is_reverse: false,
    }
}

#[test]
fn name_templates() {
    let fake = origin("fake{_}:{start}-{end}:{strand}", 0);
    assert_eq!(
        fake.name_origin("fake12:599-639:-"),
        Ok(Some((599, 639, '-')))
    );
    assert!(fake.name_origin("fake1:5-x:+").is_err());
    assert!(fake.name_origin("other1:5-9:+").is_err());
    let mut reseq = origin("tll{_}_{_}:{start}:{_}:{end}:{_}", 1);
    let name = "tll0_17:101:hap_1:250:1:1337:1337";
    assert_eq!(reseq.name_origin(name), Ok(Some((100, 250, '.'))));
    assert!(reseq.name_origin("tll1_1:562:hap1:1:0:1337:1337").is_err());
    // Real ReSeq2 2.0.3 names: a reverse-strand fragment prints its end first.
    reseq.descending_is_reverse = true;
    assert_eq!(reseq.name_origin(name), Ok(Some((100, 250, '+'))));
    let rev = "tll1_1:562:TOY_STR.c1.1:1:0:1337:1337";
    assert_eq!(reseq.name_origin(rev), Ok(Some((0, 562, '-'))));
    assert_eq!(
        reseq.name_origin("tll0_3:0:Adapter:0:1:1337:1337"),
        Ok(None)
    );
    // Backtracking: `{_}` may contain the delimiter.
    let nano = origin("{_}_{start}_aligned_{_}_{strand}_{_}_{len}_{_}", 0);
    assert_eq!(
        nano.name_origin("hap_1_40_aligned_7_R_0_120_3"),
        Ok(Some((40, 160, '-')))
    );
    assert!(parse_template("{start}").is_err());
    assert!(parse_template("{start}{end}{foo}").is_err());
    assert!(parse_template("{start}-{end}-{len}").is_err());
}

fn us(x: u64) -> usize {
    usize::try_from(x).unwrap()
}

fn native(fragment_mean: Option<u32>, error_rate: f64) -> NativeBasic {
    let toml = "id = \"nb\"\nplatform = \"illumina\"\nkind = \"native\"\n\
                params = { read_len = \"50\", fragment_sd = \"20\" }\n";
    let mut nb = NativeBasic::from_def(&AdapterDef::from_toml(toml).unwrap()).unwrap();
    (nb.fragment_mean, nb.error_rate) = (fragment_mean, error_rate);
    nb
}

#[test]
fn native_from_def_validates() {
    let def = |params: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ {params} }}\n"
        ))
        .unwrap()
    };
    let nb = NativeBasic::from_def(&def("read_len = \"100\"")).unwrap();
    let hifi = NativeBasic::from_def(&def("read_len = \"100\", tags = \"rq:f:0.999\"")).unwrap();
    assert_eq!(hifi.tags, "rq:f:0.999");
    assert_eq!((nb.fragment_mean, nb.fragment_sd, nb.qual), (None, 0, 30));
    for bad in [
        "read_len = \"0\"",
        "read_len = \"x\"",
        "read_len = \"9\", error_rate = \"2\"",
        "read_len = \"9\", qual = \"94\"",
        "read_len = \"9\", foo = \"1\"",
        "read_len = \"9\", ins_rate = \"-0.1\"",
        "read_len = \"9\", error_rate = \"0.6\", del_rate = \"0.6\"",
        "read_len = \"9\", fragment_mean = \"300\", read_len_sd = \"5\"",
        "read_len = \"9\", tags = \"rq=0.9\"",
        "read_len = \"9\", read_len_sd = \"2\", end_junk = \"0.1\", junk_gc = \"1.5\"",
        "read_len = \"9\", read_len_sd = \"2\", junk_gc = \"0.8\"",
        "read_len = \"9\", read_len_sd = \"2\", fold_error = \"0.1\"",
        "read_len = \"9\", fragment_mean = \"300\", fragment_shape = \"lognormal\"",
        "read_len = \"9\", duplicate_rate = \"1\"",
        "read_len = \"9\", duplicate_clip = \"0.5\"",
        "read_len = \"9\", gc_run_bp = \"8\"",
        "read_len = \"9\", read_len_sd = \"2\", gc_run_stall = \"0.1\", gc_run_bp = \"0\"",
        "read_len = \"9\", read_len_sd = \"2\", end_junk = \"0.1\", end_junk_pct = \"25-10\"",
        "read_len = \"9\", read_len_sd = \"2\", end_junk = \"0.1\", end_junk_pct = \"0-10\"",
        "read_len = \"9\", read_len_sd = \"2\", foldback = \"0.1\", foldback_pct = \"50-101\"",
        "read_len = \"9\", read_len_sd = \"2\", foldback = \"0.1\", foldback_pct = \"50\"",
        "read_len = \"9\", foldback_pct = \"50-100\"",
        "read_len = \"9\", duplicate_rate = \"0.1\", duplicate_clip_bp = \"5-15\"",
        "read_len = \"9\", fragment_mean = \"300\", fragment_sd = \"9\", fragment_shape = \"gamma\"",
    ] {
        assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
    }
}

#[test]
fn native_indels_and_read_length_spread() {
    let seq: Vec<u8> = (0..20_000u32)
        .map(|i| b"ACGT"[(i * 7 % 13 % 4) as usize])
        .collect();
    let job = HaploidJob {
        record: "hap1",
        sequence: &seq,
        quantity: Quantity::Reads(200),
        seed: 7,
        threads: 1,
    };
    let mut nb = native(None, 0.0);
    nb.read_len = 2000;
    nb.read_len_sd = 500;
    nb.ins_rate = 0.01;
    nb.del_rate = 0.01;
    let a = nb.simulate(&job).unwrap();
    assert_eq!(a, nb.simulate(&job).unwrap()); // deterministic
    let spans: Vec<u64> = a
        .origins
        .iter()
        .map(|o| o.unwrap().1 - o.unwrap().0)
        .collect();
    assert!(spans.iter().min() < spans.iter().max(), "lengths vary");
    for (r, span) in a.r1.iter().zip(&spans) {
        assert_eq!(r.seq.len(), r.qual.len());
        let d = r.seq.len().abs_diff(us(*span));
        assert!(
            d * 20 < us(*span),
            "indels change length by ~1 %: {d} of {span}"
        );
    }
    assert!(a.r1.iter().zip(&spans).any(|(r, s)| r.seq.len() != us(*s)));
    // rates of 0 draw nothing: the reads equal the substitution-only model's
    let (plain, mut zero) = (native(None, 0.01), native(None, 0.01));
    zero.ins_rate = 0.0;
    assert_eq!(plain.simulate(&job).unwrap(), zero.simulate(&job).unwrap());
}

#[test]
fn native_read_counts() {
    let mut rng = crate::rng::Stream::new(1, "count");
    let n = native(None, 0.0);
    // a template >= 2 reads drops off-end reads (no scaling); shorter, single-end reads are
    // clipped and n grows by (L + read_len - 1) / L (#219): 10 x 80 / 50 x 129 / 80 = 25.8
    assert_eq!(
        n.count(Quantity::Coverage(10.0), 1000, &mut rng).unwrap(),
        200
    );
    let c = n.count(Quantity::Coverage(10.0), 80, &mut rng).unwrap();
    assert!(c == 25 || c == 26, "{c}");
    let k = native(Some(300), 0.0)
        .count(Quantity::Coverage(10.0), 1001, &mut rng)
        .unwrap();
    assert!(k == 100 || k == 101, "{k}");
    assert_eq!(n.count(Quantity::Reads(7), 1000, &mut rng).unwrap(), 7);
    assert!(n.count(Quantity::Coverage(f64::NAN), 10, &mut rng).is_err());
    // A template shorter than a read: each read covers it, so 10x = 10 reads (not 10 * 20 / 50).
    assert_eq!(n.count(Quantity::Coverage(10.0), 20, &mut rng).unwrap(), 10);
    // 0.3 expected reads per job: the mean over many jobs stays 0.3 (ceil gave 1 each).
    let total: u64 = (0..10_000)
        .map(|_| n.count(Quantity::Coverage(0.3), 50, &mut rng).unwrap())
        .sum();
    assert!((2_700..=3_300).contains(&total), "{total}");
    assert_eq!(revcomp(b"AACGT"), b"ACGTT");
}

#[test]
fn native_reads_match_origins() {
    let seq: Vec<u8> = (0..2000u32)
        .map(|i| b"ACGT"[(i * 7 % 13 % 4) as usize])
        .collect();
    let job = HaploidJob {
        record: "hap1",
        sequence: &seq,
        quantity: Quantity::Coverage(5.0),
        seed: 42,
        threads: 1,
    };
    let sim = native(Some(120), 0.0);
    let out = sim.simulate(&job).unwrap();
    assert_eq!(out, sim.simulate(&job).unwrap(), "same seed, same reads");
    let r2 = out.r2.as_ref().unwrap();
    // a 100-pair budget; fragments running off the 2 kb ends (~120/2000 of them) are dropped (#219)
    assert!((88..100).contains(&out.r1.len()), "{}", out.r1.len());
    for ((a, b), o) in out.r1.iter().zip(r2).zip(&out.origins) {
        let (s, e, strand) = o.unwrap();
        let frag = &seq[us(s)..us(e)];
        let rl = frag.len().min(50);
        let (fwd, rev) = (&frag[..rl], revcomp(&frag[frag.len() - rl..]));
        let (x, y) = if strand == '+' {
            (fwd.to_vec(), rev)
        } else {
            (rev, fwd.to_vec())
        };
        assert_eq!((&a.seq, &b.seq), (&x, &y));
        assert_eq!(a.name, b.name);
    }
    let noisy = native(None, 0.5).simulate(&job).unwrap();
    let diffs = noisy.r1.iter().zip(&noisy.origins).filter(|(r, o)| {
        let (s, e, strand) = o.unwrap();
        let t = &seq[us(s)..us(e)];
        let truth = if strand == '+' {
            t.to_vec()
        } else {
            revcomp(t)
        };
        r.seq != truth
    });
    assert!(diffs.count() > 0);
}

#[test]
fn native_fragments_do_not_pile_up_at_the_template_end() {
    fn origins(sim: &NativeBasic, sequence: &[u8]) -> Vec<(u64, u64, char)> {
        let job = HaploidJob {
            record: "hap1",
            sequence,
            quantity: Quantity::Reads(5000),
            seed: 7,
            threads: 1,
        };
        let out = sim.simulate(&job).unwrap();
        out.origins.into_iter().map(Option::unwrap).collect()
    }
    let seq = vec![b'A'; 2000];
    // Uniform starts put ~5000/1881 fragments at the end; the old clamped draw put ~300 there.
    let at_end = origins(&native(Some(120), 0.0), &seq)
        .iter()
        .filter(|o| o.1 == 2000)
        .count();
    assert!(at_end < 20, "{at_end} fragments end at the template end");
    assert!(
        origins(&native(None, 0.0), &seq)
            .iter()
            .all(|&(s, e, _)| e - s == 50)
    );
    // A molecule shorter than read_len (amplicon) is read whole from its start.
    assert!(
        origins(&native(None, 0.0), &seq[..30])
            .iter()
            .all(|&(s, e, _)| (s, e) == (0, 30))
    );
}

#[test]
fn seed_bounds_accept_decimal_strings() {
    let with = |max: &str| FAKE.replace("max = 9", &format!("max = {max}"));
    assert!(FAKE.contains("max = 9"), "FAKE layout changed");
    let def = AdapterDef::from_toml(&with("\"18446744073709551615\"")).unwrap();
    assert_eq!(def.seed.unwrap().max, u64::MAX);
    assert!(AdapterDef::from_toml(&with("\"18446744073709551616\"")).is_err());
    assert!(AdapterDef::from_toml(&with("\"ten\"")).is_err());
    assert!(AdapterDef::from_toml(&with("-1")).is_err());
}

#[test]
fn origin_kinds() {
    let p = problems(&FAKE.replace("haplotype_only", "bam"));
    assert!(p[0].contains("unsupported"), "{p:?}");
    let p = problems(&FAKE.replace("haplotype_only", "sam"));
    assert_eq!(p, ["origin sam needs outputs.truth"]);
    assert!(AdapterDef::from_toml(&FAKE.replace("haplotype_only", "nanosim")).is_ok());
}

#[test]
fn nanosim_names() {
    // The reference name may hold `_` and digits (`_12_`): the suffix is parsed from the right.
    let ok = |n: &str| nanosim_origin(n, 1000).unwrap();
    assert_eq!(
        ok("HD_12_HTT_920_aligned_0_F_5_80_7"),
        Some((920, 1000, '+'))
    );
    assert_eq!(ok("HD_12_HTT_20_aligned_0_F_5_300_7"), Some((20, 320, '+')));
    assert_eq!(ok("HD_HTT_0_perfect_3_R_0_40_0"), Some((0, 40, '-')));
    assert_eq!(ok("h_unaligned_x_17_unaligned_2_F_0_512_0"), None);
    for bad in [
        "h_1000_aligned_0_F_0_10_0",         // past the haplotype
        "h_10_aligned_0_chimeric_F_0_5;6_0", // chimeric
        "h_10_mapped_0_F_0_5_0",             // unknown kind
        "h_x_aligned_0_F_0_5_0",             // position not a number
        "h_10_aligned_0_+_0_5_0",            // strand
        "aligned_0_F_0_5_0",                 // too few fields
    ] {
        assert!(nanosim_origin(bad, 1000).is_err(), "{bad}");
    }
}

#[test]
fn template_spec_validation_and_native_templates() {
    for yes in ["native_basic", "pbsim3_clr", "pbsim3_ont", "pbsim3_hifi"] {
        assert!(
            AdapterDef::from_toml(read_adapter(yes))
                .unwrap()
                .supports_templates()
        );
    }
    for no in ["fake", "reseq2", "nanosim"] {
        assert!(
            !AdapterDef::from_toml(read_adapter(no))
                .unwrap()
                .supports_templates()
        );
    }
    let bad_origin = format!("{FAKE}\n[template]\nargs = [\"--template\", \"{{input}}\"]\n");
    assert!(problems(&bad_origin)[0].contains("origin.kind maf"));
    let maf_base = FAKE.replace("haplotype_only", "maf").replace(
        "format = \"fastq\"",
        "format = \"fastq\"\ntruth = \"{out_dir}/s.maf\"",
    );
    assert!(
        problems(&format!("{maf_base}\n[template]\nargs = []\n"))[0]
            .contains("template.args must not be empty")
    );
    assert!(
        problems(&format!(
            "{maf_base}\n[template]\nargs = [\"--depth\", \"{{coverage}}\"]\n"
        ))[0]
            .contains("must not use {coverage}")
    );

    let nb = NativeBasic::from_def(&AdapterDef::from_toml(read_adapter("native_basic")).unwrap())
        .unwrap();
    let seqs: [&[u8]; 2] = [b"ACGTACGTACGT", b"TTTTAAAACCCCGGGG"];
    let out = nb
        .simulate_templates(&TemplateJob {
            record: "h1",
            templates: &seqs,
            seed: 7,
            threads: 1,
        })
        .unwrap();
    assert_eq!(out.templates, [0, 1]);
    assert_eq!(out.reads.origins[0].unwrap().1, 12);
    assert_eq!(out.reads.origins[1].unwrap().1, 16);
}

#[test]
fn native_gc_run_stall_stops_reads_inside_gc_runs() {
    // 4 kb AT flank, a 3 kb GGGGCC tract, 4 kb AT flank
    let mut seq = b"ATTA".repeat(1000);
    seq.extend(b"GGGGCC".repeat(500));
    seq.extend(b"TAAT".repeat(1000));
    let job = HaploidJob {
        record: "hap1",
        sequence: &seq,
        quantity: Quantity::Reads(400),
        seed: 3,
        threads: 1,
    };
    let mut nb = native(None, 0.0);
    nb.read_len = 9000;
    nb.read_len_sd = 1;
    let off = nb.simulate(&job).unwrap();
    nb.gc_run_stall = 0.002;
    let on = nb.simulate(&job).unwrap();
    assert_eq!(on, nb.simulate(&job).unwrap()); // deterministic
    let (t0, t1) = (4000u64, 7000u64);
    let spans = |r: &SimReads| {
        r.origins
            .iter()
            .filter(|o| {
                let (s, e, _) = o.unwrap();
                s < t0 && e > t1
            })
            .count()
    };
    assert!(
        spans(&on) * 3 < spans(&off),
        "stalls cut spanning reads: {} vs {}",
        spans(&on),
        spans(&off)
    );
    for (r, o) in on.r1.iter().zip(&on.origins) {
        let (s, e, strand) = o.unwrap();
        assert_eq!(r.seq.len() as u64, e - s); // the origin follows the cut
        let want = &seq[usize::try_from(s).unwrap()..usize::try_from(e).unwrap()];
        assert_eq!(
            r.seq,
            if strand == '+' {
                want.to_vec()
            } else {
                revcomp(want)
            }
        ); // right end kept
        if e - s < 8000 {
            // a stalled read ends inside the tract, at its 3' end (end on +, start on -)
            let stop = if strand == '+' { e } else { s };
            assert!((t0..=t1).contains(&stop), "stalled at {stop} ({strand})");
        }
    }
    let def = |v: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"x\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"100\", gc_run_stall = \"{v}\" }}\n"
        ))
    };
    assert!(NativeBasic::from_def(&def("0.001").unwrap()).is_err()); // needs read_len_sd (single-end spread)
}

#[test]
fn native_end_junk_adds_clippable_ends_only_when_set() {
    let seq: Vec<u8> = b"ACGTTGCA".repeat(2000);
    let job = HaploidJob {
        record: "hap1",
        sequence: &seq,
        quantity: Quantity::Reads(300),
        seed: 5,
        threads: 1,
    };
    let mut nb = native(None, 0.0);
    nb.read_len = 3000;
    nb.read_len_sd = 500;
    let off = nb.simulate(&job).unwrap();
    for (r, o) in off.r1.iter().zip(&off.origins) {
        let (s, e, _) = o.unwrap();
        assert_eq!(r.seq.len() as u64, e - s);
    }
    nb.end_junk = 0.5;
    let on = nb.simulate(&job).unwrap();
    assert_eq!(on, nb.simulate(&job).unwrap()); // deterministic
    let longer = on
        .r1
        .iter()
        .zip(&on.origins)
        .filter(|(r, o)| {
            let (s, e, _) = o.unwrap();
            r.seq.len() as u64 > e - s
        })
        .count();
    assert!(
        (100..200).contains(&longer),
        "about half carry junk: {longer}"
    );
    for (r, o) in on.r1.iter().zip(&on.origins) {
        let (s, e, _) = o.unwrap();
        let span = e - s;
        assert!(r.seq.len() as u64 * 100 <= span * 126 && r.qual.len() == r.seq.len());
        let want = &seq[usize::try_from(s).unwrap()..usize::try_from(e).unwrap()];
        let want = if o.unwrap().2 == '+' {
            want.to_vec()
        } else {
            revcomp(want)
        };
        assert!(
            r.seq.starts_with(&want),
            "template first, junk only at the 3' end"
        );
    }
}

#[test]
fn native_foldback_appends_the_reverse_complement_of_the_read_end() {
    let seq: Vec<u8> = b"ACGTTGCAAGT".repeat(2000);
    let job = HaploidJob {
        record: "hap1",
        sequence: &seq,
        quantity: Quantity::Reads(300),
        seed: 9,
        threads: 1,
    };
    let mut nb = native(None, 0.0);
    nb.read_len = 3000;
    nb.read_len_sd = 500;
    nb.foldback = 0.5;
    let on = nb.simulate(&job).unwrap();
    assert_eq!(on, nb.simulate(&job).unwrap()); // deterministic
    let mut folded = 0;
    for (r, o) in on.r1.iter().zip(&on.origins) {
        let (s, e, strand) = o.unwrap();
        let want = &seq[usize::try_from(s).unwrap()..usize::try_from(e).unwrap()];
        let want = if strand == '+' {
            want.to_vec()
        } else {
            revcomp(want)
        };
        assert!(r.seq.starts_with(&want), "template first");
        let extra = r.seq.len() - want.len();
        if extra > 0 {
            folded += 1;
            assert!(
                extra * 2 + 1 >= want.len() && extra <= want.len(),
                "fold of 50-100 %"
            );
            assert_eq!(
                &r.seq[want.len()..],
                &revcomp(&want[want.len() - extra..])[..]
            );
        }
    }
    assert!(
        (100..200).contains(&folded),
        "about half fold back: {folded}"
    );
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "small test counts")]
fn native_fold_error_and_junk_gc() {
    let seq: Vec<u8> = b"ACGTTGCAAGT".repeat(2000);
    let job = HaploidJob {
        record: "hap1",
        sequence: &seq,
        quantity: Quantity::Reads(200),
        seed: 11,
        threads: 1,
    };
    let mut nb = native(None, 0.0);
    nb.read_len = 3000;
    nb.read_len_sd = 500;
    nb.foldback = 0.999;
    nb.fold_error = 0.2;
    let r = nb.simulate(&job).unwrap();
    let (mut diff, mut total) = (0usize, 0usize);
    for (rec, o) in r.r1.iter().zip(&r.origins) {
        let (s, e, strand) = o.unwrap();
        let want = &seq[usize::try_from(s).unwrap()..usize::try_from(e).unwrap()];
        let want = if strand == '+' {
            want.to_vec()
        } else {
            revcomp(want)
        };
        assert!(rec.seq.starts_with(&want), "template stays exact");
        let back = &rec.seq[want.len()..];
        let truth = revcomp(&want[want.len() - back.len()..]);
        diff += back.iter().zip(&truth).filter(|(a, b)| a != b).count();
        total += back.len();
    }
    let rate = diff as f64 / total as f64;
    assert!((0.17..0.23).contains(&rate), "fold return error {rate}");
    let mut nb = native(None, 0.0);
    nb.read_len = 3000;
    nb.read_len_sd = 500;
    nb.end_junk = 0.999;
    nb.junk_gc = Some(0.8);
    let r = nb.simulate(&job).unwrap();
    let (mut gc, mut n) = (0usize, 0usize);
    for (rec, o) in r.r1.iter().zip(&r.origins) {
        let (s, e, _) = o.unwrap();
        let junk = &rec.seq[usize::try_from(e - s).unwrap()..];
        gc += junk.iter().filter(|b| matches!(b, b'G' | b'C')).count();
        n += junk.len();
    }
    let share = gc as f64 / n as f64;
    assert!((0.77..0.83).contains(&share), "junk GC {share}");
}
