//! Native adapter unit tests: fragment shapes, PCR duplicates and read-shape ranges.
use super::*;

fn nb(shape: &str) -> NativeBasic {
    let def = AdapterDef::from_toml(&format!(
        "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ read_len = \"151\", \
         fragment_mean = \"411\", fragment_sd = \"177\", fragment_shape = \"{shape}\" }}\n"
    ))
    .unwrap();
    NativeBasic::from_def(&def).unwrap()
}

#[expect(clippy::cast_precision_loss, reason = "a few thousand lengths")]
fn moments(a: &NativeBasic) -> (f64, f64, u64) {
    let mut rng = Stream::new(3, "frag");
    let mut v: Vec<u64> = (0..20_000)
        .map(|_| a.fragment_len(&mut rng, 100_000))
        .collect();
    let n = v.len() as f64;
    let mean = v.iter().sum::<u64>() as f64 / n;
    let sd = (v.iter().map(|&x| (x as f64 - mean).powi(2)).sum::<f64>() / n).sqrt();
    v.sort_unstable();
    (mean, sd, v[v.len() >> 1])
}

#[test]
fn lognormal_fragments_keep_mean_and_sd_and_skew_right() {
    // the HG002 NovaSeq PCR-free ReSeq2 profile: mean 411, sd 177, median 373 (#162-style fit)
    let (mean, sd, median) = moments(&nb("lognormal"));
    assert!(
        (400.0..422.0).contains(&mean) && (165.0..190.0).contains(&sd),
        "{mean} {sd}"
    );
    assert!(
        (360..390).contains(&median),
        "median {median} below the mean: right skew"
    );
    let (mean, _, median) = moments(&nb("normal"));
    assert!(
        (405.0..417.0).contains(&mean) && (405..417).contains(&median),
        "{mean} {median}"
    );
}

#[test]
fn duplicate_rate_repeats_molecules_and_keeps_the_read_count() {
    let seq: Vec<u8> = (0..20_000u32)
        .map(|i| b"ACGT"[(i * 7 % 13 % 4) as usize])
        .collect();
    let job = |q| HaploidJob {
        record: "h",
        sequence: &seq,
        quantity: q,
        seed: 5,
        threads: 1,
    };
    let mut a = nb("normal");
    let base = a.simulate(&job(Quantity::Reads(4000))).unwrap();
    a.duplicate_rate = 0.3;
    let dup = a.simulate(&job(Quantity::Reads(4000))).unwrap();
    assert_eq!(dup.origins.len(), 4000);
    let distinct =
        |o: &[Option<(u64, u64, char)>]| o.iter().collect::<std::collections::BTreeSet<_>>().len();
    let share = 1.0 - f64::from(u32::try_from(distinct(&dup.origins)).unwrap()) / 4000.0;
    assert!((0.27..0.33).contains(&share), "duplicate share {share}");
    assert!(distinct(&base.origins) > 3990, "rate 0 draws no duplicates");
    let names: std::collections::BTreeSet<_> = dup.r1.iter().map(|r| &r.name).collect();
    assert_eq!(names.len(), 4000, "every duplicate is its own read");
    a.duplicate_clip = 1.0;
    let clip = a.simulate(&job(Quantity::Reads(4000))).unwrap();
    let cshare = 1.0 - f64::from(u32::try_from(distinct(&clip.origins)).unwrap()) / 4000.0;
    assert!(
        (0.27..0.33).contains(&cshare) && clip.origins.len() == 4000,
        "clip keeps the duplicate share {cshare}"
    );
    let starts = |r: &[FastqRecord]| {
        r.iter()
            .map(|x| x.seq.iter().take(15).copied().collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    assert_ne!(
        starts(&clip.r1),
        starts(&dup.r1),
        "duplicate copies get clippable 5' junk"
    );
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "a few thousand positions")]
fn coverage_interior_depth_equals_the_configured_coverage() {
    // #219: starts confined to the fit positions put ~L/(L-f) x the coverage in the interior
    let seq: Vec<u8> = (0..6000u32)
        .map(|i| b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 13) as usize % 4])
        .collect();
    let job = HaploidJob {
        record: "h",
        sequence: &seq,
        quantity: Quantity::Coverage(30.0),
        seed: 11,
        threads: 1,
    };
    let sim = nb("normal").simulate(&job).unwrap();
    let mut depth = vec![0u32; seq.len()];
    for (r, o) in sim.r1.iter().zip(&sim.origins) {
        let (s, e, _) = o.unwrap();
        let rl = r.seq.len() as u64;
        for p in (s..s + rl).chain(e - rl..e) {
            depth[usize::try_from(p).unwrap()] += 1;
        }
    }
    let mid = &depth[1500..4500];
    let mean = f64::from(mid.iter().sum::<u32>()) / mid.len() as f64;
    assert!((28.5..31.5).contains(&mean), "interior depth {mean}");
    let edge = f64::from(depth[..100].iter().sum::<u32>()) / 100.0;
    assert!(
        edge < 0.8 * mean,
        "left edge thins like the right one: {edge}"
    );
}

#[test]
fn shape_ranges_set_junk_and_foldback_lengths() {
    let seq: Vec<u8> = b"ACGTTGCAAGT".repeat(2000);
    let job = HaploidJob {
        record: "h",
        sequence: &seq,
        quantity: Quantity::Reads(200),
        seed: 9,
        threads: 1,
    };
    let sim = |extra: &str| {
        let def = AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"3000\", \
             read_len_sd = \"500\", {extra} }}\n"
        ))
        .unwrap();
        NativeBasic::from_def(&def).unwrap().simulate(&job).unwrap()
    };
    let lens = |r: &SimReads| -> Vec<(u64, u64)> {
        r.r1.iter()
            .zip(&r.origins)
            .map(|(x, o)| (x.seq.len() as u64, o.unwrap().1 - o.unwrap().0))
            .collect()
    };
    // a fixed 40 % junk end: every read is its span or span + 40 %
    let junk = sim("end_junk = \"0.5\", end_junk_pct = \"40-40\"");
    assert!(
        lens(&junk)
            .iter()
            .all(|&(l, s)| l == s || l == s + (s * 40).div_euclid(100))
    );
    assert!(lens(&junk).iter().any(|&(l, s)| l > s));
    // a whole-read fold-back: every read is its span or twice it
    let fold = sim("foldback = \"0.5\", foldback_pct = \"100-100\"");
    assert!(lens(&fold).iter().all(|&(l, s)| l == s || l == 2 * s));
    assert!(lens(&fold).iter().any(|&(l, s)| l == 2 * s));
    // explicit defaults give the same bytes as no shape params
    assert_eq!(
        sim("end_junk = \"0.5\", end_junk_pct = \"10-25\""),
        sim("end_junk = \"0.5\"")
    );
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "a few thousand positions")]
fn single_end_long_reads_keep_depth_on_short_templates() {
    // review of #219: dropping off-end long reads halved the depth on templates < 2 reads long
    let seq: Vec<u8> = (0..4500u32)
        .map(|i| b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 13) as usize % 4])
        .collect();
    let def = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"pacbio\"\nkind = \"native\"\nparams = { read_len = \"3000\", read_len_sd = \"500\" }\n",
    )
    .unwrap();
    // 300x: 3 kb reads make 30x depth too lumpy to test (a few reads span each bin)
    let job = HaploidJob {
        record: "h",
        sequence: &seq,
        quantity: Quantity::Coverage(300.0),
        seed: 13,
        threads: 1,
    };
    let sim = NativeBasic::from_def(&def).unwrap().simulate(&job).unwrap();
    let mut depth = vec![0u32; seq.len()];
    for (r, o) in sim.r1.iter().zip(&sim.origins) {
        let (s, e, _) = o.unwrap();
        assert_eq!(
            r.seq.len() as u64,
            e - s,
            "a single-end read is its clipped span"
        );
        for p in s..e {
            depth[usize::try_from(p).unwrap()] += 1;
        }
    }
    let mean = |r: std::ops::Range<usize>| {
        f64::from(depth[r.clone()].iter().sum::<u32>()) / r.len() as f64
    };
    let (mid, left) = (mean(1500..3000), mean(0..500));
    assert!((240.0..360.0).contains(&mid), "centre depth {mid}");
    assert!(
        (240.0..360.0).contains(&left),
        "no edge loss for clipped reads: {left}"
    );
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "a few thousand positions")]
fn hifi_spread_keeps_depth_near_one_and_two_read_lengths() {
    // review of #219: a read count from the mean length missed by -30..+45 % at L ~ 1-2 reads
    let def = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"pacbio\"\nkind = \"native\"\nparams = { read_len = \"16700\", read_len_sd = \"4700\" }\n",
    )
    .unwrap();
    let a = NativeBasic::from_def(&def).unwrap();
    for len in [15_000u32, 20_000, 34_000] {
        let seq: Vec<u8> = (0..len)
            .map(|i| b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 13) as usize % 4])
            .collect();
        let job = HaploidJob {
            record: "h",
            sequence: &seq,
            quantity: Quantity::Coverage(400.0),
            seed: 21,
            threads: 1,
        };
        let sim = a.simulate(&job).unwrap();
        let mut depth = vec![0u32; seq.len()];
        for o in &sim.origins {
            let (s, e, _) = o.unwrap();
            for p in s..e {
                depth[usize::try_from(p).unwrap()] += 1;
            }
        }
        let (c0, c1) = (
            (len as usize * 2).div_euclid(5),
            (len as usize * 3).div_euclid(5),
        );
        let mid = f64::from(depth[c0..c1].iter().sum::<u32>()) / (c1 - c0) as f64;
        assert!((340.0..460.0).contains(&mid), "L {len}: centre depth {mid}");
    }
}

#[test]
fn gc_run_ins_adds_insertions_only_inside_gc_runs() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    let flank = "AT".repeat(500);
    let seq = format!("{flank}{}{flank}", "GGGGCC".repeat(300)).into_bytes();
    let base = NativeBasic::from_def(&def("")).unwrap();
    let a = NativeBasic::from_def(&def(", gc_run_ins = \"0.1\"")).unwrap();
    let mut rng = Stream::new(9, "ins");
    let out = a.with_errors(&seq, &mut rng);
    let extra = out.len() - seq.len();
    assert!(
        (140..220).contains(&extra),
        "{extra} insertions over 1800 run bases at 0.1"
    );
    assert_eq!(&out[..1000], &seq[..1000], "AT flank untouched");
    assert_eq!(
        base.with_errors(&seq, &mut Stream::new(9, "ins")),
        seq,
        "rate 0: no draws, no change"
    );
    for bad in [", gc_run_ins = \"1\"", ", gc_run_ins = \"-0.1\""] {
        assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
    }
    let paired = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = { read_len = \"150\", fragment_mean = \"400\", gc_run_ins = \"0.1\" }\n",
    )
    .unwrap();
    assert!(NativeBasic::from_def(&paired).is_err(), "single-end only");
    let bp = NativeBasic::from_def(&def(", gc_run_ins = \"0.1\", gc_run_bp = \"20\"")).unwrap();
    assert_eq!(bp.gc_run_bp, 20, "gc_run_bp is valid with gc_run_ins alone");
}

#[test]
fn gc_run_ins_after_spares_short_runs_and_run_starts() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", gc_run_ins = \"0.3\"{extra} }}\n"
        ))
        .unwrap()
    };
    let a = NativeBasic::from_def(&def(", gc_run_ins_after = \"60\"")).unwrap();
    let short = format!("{}{}", "AT".repeat(50), "GGGGCC".repeat(5)).into_bytes();
    assert_eq!(
        a.with_errors(&short, &mut Stream::new(2, "a")),
        short,
        "a 30 bp run stays clean"
    );
    let long = "GGGGCC".repeat(100).into_bytes();
    let out = a.with_errors(&long, &mut Stream::new(2, "a"));
    assert_eq!(
        &out[..60],
        &long[..60],
        "the first 60 bp of a long run stay clean"
    );
    assert!(out.len() > long.len() + 100, "degraded past the onset");
    let paired = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"500\", read_len_sd = \"1\", gc_run_ins_after = \"60\" }\n",
    )
    .unwrap();
    assert!(NativeBasic::from_def(&paired).is_err(), "needs gc_run_ins");
}

#[test]
fn gc_run_derail_turns_the_rest_of_the_read_into_junk() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    let flank = "AT".repeat(500);
    let seq = format!("{flank}{}{flank}", "GGGGCC".repeat(300)).into_bytes();
    let a = NativeBasic::from_def(&def(
        ", gc_run_derail = \"0.01\", gc_run_ins_after = \"150\"",
    ))
    .unwrap();
    let mut derailed = 0;
    for s in 0..200 {
        let out = a.with_errors(&seq, &mut Stream::new(s, "derail"));
        assert_eq!(out.len(), seq.len(), "a derail keeps the read length");
        assert_eq!(
            &out[..1150],
            &seq[..1150],
            "flank and the run's first 150 bp stay template"
        );
        if out[seq.len() - 1000..] != seq[seq.len() - 1000..] {
            derailed += 1;
            let tail = &out[seq.len() - 1000..];
            let gc = tail.iter().filter(|b| matches!(b, b'G' | b'C')).count();
            assert!(
                (350..650).contains(&gc),
                "junk is uniform, not AT flank: {gc}/1000 G/C"
            );
        }
    }
    // P(no derail over 1650 run bases at 0.01) = 0.99^1650 ~ 6e-8
    assert_eq!(
        derailed, 200,
        "every read derails inside a 1800 bp run at 0.01"
    );
    let base = NativeBasic::from_def(&def("")).unwrap();
    assert_eq!(
        base.with_errors(&seq, &mut Stream::new(1, "d")),
        seq,
        "off: no draws"
    );
    let short = NativeBasic::from_def(&def(", gc_run_derail = \"0.5\"")).unwrap();
    let at = "AT".repeat(500).into_bytes();
    assert_eq!(
        short.with_errors(&at, &mut Stream::new(1, "d")),
        at,
        "no G/C run, no derail"
    );
    assert!(
        NativeBasic::from_def(&def(", gc_run_derail = \"1\"")).is_err(),
        "in [0, 1)"
    );
    let paired = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = { read_len = \"150\", fragment_mean = \"400\", gc_run_derail = \"0.1\" }\n",
    )
    .unwrap();
    assert!(NativeBasic::from_def(&paired).is_err(), "single-end only");
}

#[test]
fn template_reads_with_gc_run_stall_keep_the_read_len_cap() {
    use crate::adapter::{ReadSimulator, TemplateJob};
    let def = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"1000\", read_len_sd = \"1\", gc_run_stall = \"0.0001\" }\n",
    )
    .unwrap();
    let nb = NativeBasic::from_def(&def).unwrap();
    // 8 kb templates, no G/C run: nothing stalls, so every read is exactly read_len
    let t = b"ACGT".repeat(2000);
    let seqs: Vec<&[u8]> = vec![&t; 20];
    let out = nb
        .simulate_templates(&TemplateJob {
            record: "h",
            templates: &seqs,
            seed: 3,
            threads: 1,
        })
        .unwrap();
    assert!(
        out.reads.r1.iter().all(|r| r.seq.len() == 1000),
        "read_len caps a read that does not stall"
    );
}

#[test]
fn gc_run_read_frac_degrades_a_share_of_reads_and_leaves_the_rest_clean() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", gc_run_ins = \"0.2\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = format!("{}{}", "AT".repeat(100), "GGGGCC".repeat(100)).into_bytes();
    let a = NativeBasic::from_def(&def(", gc_run_read_frac = \"0.3\"")).unwrap();
    let mut degraded = 0;
    for s in 0..400 {
        let out = a.with_errors(&seq, &mut Stream::new(s, "frac"));
        if out == seq {
            continue;
        }
        assert!(
            out.len() > seq.len() + 40,
            "a degraded read is degraded in full"
        );
        degraded += 1;
    }
    assert!(
        (90..150).contains(&degraded),
        "about 30 % of 400 reads degrade: {degraded}"
    );
    let all = NativeBasic::from_def(&def(", gc_run_read_frac = \"1\"")).unwrap();
    let plain = NativeBasic::from_def(&def("")).unwrap();
    assert_eq!(
        all.with_errors(&seq, &mut Stream::new(3, "f")),
        plain.with_errors(&seq, &mut Stream::new(3, "f")),
        "1 is the default and draws nothing extra"
    );
    for bad in [", gc_run_read_frac = \"0\"", ", gc_run_read_frac = \"1.5\""] {
        assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
    }
    let no_runs = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"500\", read_len_sd = \"1\", gc_run_read_frac = \"0.5\" }\n",
    )
    .unwrap();
    assert!(
        NativeBasic::from_def(&no_runs).is_err(),
        "needs gc_run_ins or gc_run_derail"
    );
}

#[test]
fn read_only_params_leave_every_molecule_in_place() {
    // per-molecule (and per-template) read streams: error or G/C-run rates change read bases, never placements
    let seq: Vec<u8> = (0..20_000u32)
        .map(|i| b"ACGT"[(i * 7 % 13 % 4) as usize])
        .collect();
    let job = HaploidJob {
        record: "h",
        sequence: &seq,
        quantity: Quantity::Coverage(5.0),
        seed: 9,
        threads: 1,
    };
    let mut a = nb("normal");
    let low = a.simulate(&job).unwrap();
    a.error_rate = 0.05;
    a.ins_rate = 0.01;
    let high = a.simulate(&job).unwrap();
    assert_eq!(
        low.origins, high.origins,
        "same molecules, strands and spans"
    );
    assert_ne!(low.r1, high.r1, "different read bases");
    let tpl: Vec<&[u8]> = vec![&seq[..3000], &seq[5000..9000], &seq[10_000..12_000]];
    let tjob = |nb: &NativeBasic| {
        nb.simulate_templates(&TemplateJob {
            record: "h",
            templates: &tpl,
            seed: 9,
            threads: 1,
        })
        .unwrap()
        .reads
        .origins
    };
    let mut b = nb("normal");
    let before = tjob(&b);
    b.error_rate = 0.05;
    assert_eq!(
        before,
        tjob(&b),
        "template strands do not move with read-only params"
    );
}

#[test]
fn repeat_del_rate_spares_tandem_repeats_and_keeps_the_stream() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", del_rate = \"0.05\"{extra} }}\n"
        ))
        .unwrap()
    };
    // flank, then a (CAG)100 repeat: with repeat_del_rate 0 every deletion falls outside the repeat
    let flank = b"ACGTTGCAAGTCCGATTACG".repeat(10);
    let seq = [flank.clone(), b"CAG".repeat(100)].concat();
    let spare = NativeBasic::from_def(&def(", repeat_del_rate = \"0\"")).unwrap();
    let plain = NativeBasic::from_def(&def("")).unwrap();
    let (mut lost_flank, mut lost_rep_plain) = (0, 0);
    for s in 0..50 {
        let out = spare.with_errors(&seq, &mut Stream::new(s, "rep"));
        assert!(out.ends_with(&b"CAG".repeat(100)), "repeat intact");
        lost_flank += seq.len() - out.len();
        let p = plain.with_errors(&seq, &mut Stream::new(s, "rep"));
        lost_rep_plain += usize::from(!p.ends_with(&b"CAG".repeat(100)));
    }
    assert!(lost_flank > 0, "flank deletions still happen");
    assert!(
        lost_rep_plain > 40,
        "without the param the repeat loses bases"
    );
    let off = NativeBasic::from_def(&def("")).unwrap();
    let same = NativeBasic::from_def(&def(", repeat_del_rate = \"0.05\"")).unwrap();
    assert_eq!(
        off.with_errors(&seq, &mut Stream::new(9, "r")),
        same.with_errors(&seq, &mut Stream::new(9, "r")),
        "a repeat rate equal to del_rate changes nothing (same draws)"
    );
    assert!(
        NativeBasic::from_def(&def(", repeat_del_rate = \"1.5\"")).is_err(),
        "in [0, 1]"
    );
    let no_del = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"500\", repeat_del_rate = \"0.01\" }\n",
    )
    .unwrap();
    assert!(NativeBasic::from_def(&no_del).is_err(), "needs del_rate");
}

#[test]
fn repeat_ins_rate_spares_tandem_repeats() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", ins_rate = \"0.05\"{extra} }}\n"
        ))
        .unwrap()
    };
    let flank = b"ACGTTGCAAGTCCGATTACG".repeat(10);
    let seq = [flank.clone(), b"CAG".repeat(100)].concat();
    let spare = NativeBasic::from_def(&def(", repeat_ins_rate = \"0\"")).unwrap();
    let mut grew = 0;
    for s in 0..30 {
        let out = spare.with_errors(&seq, &mut Stream::new(s, "ri"));
        assert!(
            out.ends_with(&b"CAG".repeat(100)),
            "no insertion inside the repeat"
        );
        grew += out.len() - seq.len();
    }
    assert!(grew > 0, "flank insertions still happen");
    let no_ins = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"500\", repeat_ins_rate = \"0.01\" }\n",
    )
    .unwrap();
    assert!(NativeBasic::from_def(&no_ins).is_err(), "needs ins_rate");
}

#[test]
fn homopolymer_del_rate_hits_long_runs_only() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", del_rate = \"0.0001\"{extra} }}\n"
        ))
        .unwrap()
    };
    // a C8 run between non-repetitive flanks: with rate 0.5 per base it loses bases in most reads
    let seq = [b"ACGTTGCAAGT".as_slice(), b"CCCCCCCC", b"TGACGATTAG"].concat();
    let hp = NativeBasic::from_def(&def(", homopolymer_del_rate = \"0.5\"")).unwrap();
    let short = (0..40)
        .filter(|&s| hp.with_errors(&seq, &mut Stream::new(s, "hp")).len() < seq.len())
        .count();
    assert!(short > 30, "the C8 run loses bases: {short}/40");
    let short_runs = b"ACGTACGTAC".repeat(5);
    assert_eq!(
        hp.with_errors(&short_runs, &mut Stream::new(1, "hp")).len(),
        short_runs.len(),
        "no run of 5+: nothing changes at this del_rate"
    );
    let off = NativeBasic::from_def(&def("")).unwrap();
    let same = NativeBasic::from_def(&def(", homopolymer_del_rate = \"0.0001\"")).unwrap();
    assert_eq!(
        off.with_errors(&seq, &mut Stream::new(4, "h")),
        same.with_errors(&seq, &mut Stream::new(4, "h")),
        "a rate equal to del_rate changes nothing (same draws)"
    );
    assert!(
        NativeBasic::from_def(&def(", homopolymer_min = \"6\"")).is_err(),
        "min needs the rate"
    );
    assert!(
        NativeBasic::from_def(&def(
            ", homopolymer_del_rate = \"0.1\", homopolymer_min = \"1\""
        ))
        .is_err()
    );
}

#[test]
fn homopolymer_del_rate_by_run_length() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", del_rate = \"0.0001\"{extra} }}\n"
        ))
        .unwrap()
    };
    // runs of 2 (GG) and 6 (AAAAAA): rate 0 for length 2, the last entry (1) for 4 and longer
    let seq = [b"CTGGCT".as_slice(), b"AAAAAA", b"CTGACT"].concat();
    let m = NativeBasic::from_def(&def(
        ", homopolymer_del_rate = \"0,0.5,1\", homopolymer_min = \"2\"",
    ))
    .unwrap();
    let out = m.with_errors(&seq, &mut Stream::new(3, "t"));
    assert_eq!(
        out,
        [b"CTGGCT".as_slice(), b"CTGACT"].concat(),
        "the 6-run is gone, the 2-run stays"
    );
    // one value is the old single rate: same output, same draws
    let one = NativeBasic::from_def(&def(", homopolymer_del_rate = \"0.3\"")).unwrap();
    let list = NativeBasic::from_def(&def(", homopolymer_del_rate = \"0.3,0.3\"")).unwrap();
    for s in 0..20 {
        assert_eq!(
            one.with_errors(&seq, &mut Stream::new(s, "h")),
            list.with_errors(&seq, &mut Stream::new(s, "h"))
        );
    }
    for bad in ["1.5", "0.1,x", ""] {
        assert!(
            NativeBasic::from_def(&def(&format!(", homopolymer_del_rate = \"{bad}\""))).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn homopolymer_ins_rate_extends_runs() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    // rate 0 for runs of 1-3, 1 for 4+: every base of the 4-run is copied once, nothing else changes
    let seq = [b"CTGACT".as_slice(), b"AAAA", b"CTGACT"].concat();
    let m = NativeBasic::from_def(&def(", homopolymer_ins_rate = \"0,0,0,1\"")).unwrap();
    assert_eq!(
        m.with_errors(&seq, &mut Stream::new(1, "t")),
        [b"CTGACT".as_slice(), b"AAAAAAAA", b"CTGACT"].concat()
    );
    // unset: no draws, the old output
    let plain = NativeBasic::from_def(&def(", error_rate = \"0.01\"")).unwrap();
    let zero = NativeBasic::from_def(&def(
        ", error_rate = \"0.01\", homopolymer_ins_rate = \"0\"",
    ))
    .unwrap();
    assert_ne!(plain.repeat_rates.2, zero.repeat_rates.2);
    assert!(NativeBasic::from_def(&def(", homopolymer_ins_rate = \"2\"")).is_err());
}
