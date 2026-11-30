//! Native adapter unit tests: whole-unit repeat slips (loss and gain) and strand-specific context substitutions.
use super::*;

#[test]
fn repeat_slip_drops_one_unit_per_run() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = [
        b"ACGTTGCAAGT".as_slice(),
        &b"CA".repeat(20),
        b"TGACGATTAG",
        &b"CAG".repeat(15),
        b"TTGACA",
        &b"AAGT".repeat(5),
        b"CC",
    ]
    .concat();
    let always = NativeBasic::from_def(&def(
        ", repeat_slip_2 = \"1\", repeat_slip_3 = \"1\", repeat_slip_4plus = \"1\"",
    ))
    .unwrap();
    let out = always.with_errors(&seq, &mut Stream::new(1, "slip"));
    assert_eq!(
        out.len(),
        seq.len() - 2 - 3 - 4,
        "one CA, one CAG and one AAGT unit lost"
    );
    let only4 = NativeBasic::from_def(&def(", repeat_slip_4plus = \"1\"")).unwrap();
    assert_eq!(
        only4.with_errors(&seq, &mut Stream::new(1, "slip")).len(),
        seq.len() - 4
    );
    let only2 = NativeBasic::from_def(&def(", repeat_slip_2 = \"1\"")).unwrap();
    assert_eq!(
        only2.with_errors(&seq, &mut Stream::new(1, "slip")).len(),
        seq.len() - 2
    );
    let off = NativeBasic::from_def(&def("")).unwrap();
    assert_eq!(
        off.with_errors(&seq, &mut Stream::new(1, "slip")),
        seq,
        "off by default"
    );
    assert!(NativeBasic::from_def(&def(", repeat_slip_2 = \"1.5\"")).is_err());
}

#[test]
fn repeat_gain_adds_one_unit_per_run_and_shares_the_slip_draw() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = [
        b"ACGTTGCAAGT".as_slice(),
        &b"CA".repeat(20),
        b"TGACGATTAG",
        &b"CAG".repeat(15),
        b"TTGACA",
        &b"AAGT".repeat(5),
        b"CC",
    ]
    .concat();
    let gain = NativeBasic::from_def(&def(
        ", repeat_gain_2 = \"1\", repeat_gain_3 = \"1\", repeat_gain_4plus = \"1\"",
    ))
    .unwrap();
    let out = gain.with_errors(&seq, &mut Stream::new(1, "slip"));
    let want = [
        &seq[..51],
        b"CA",
        &seq[51..106],
        b"CAG",
        &seq[106..132],
        b"AAGT",
        &seq[132..],
    ]
    .concat();
    assert_eq!(
        out, want,
        "one CA, one CAG and one AAGT unit repeated at each run's end"
    );
    // a gain of 0 keeps the loss-only draws: same output as the slip-only adapter for any seed
    let slip = NativeBasic::from_def(&def(", repeat_slip_2 = \"0.5\"")).unwrap();
    let both =
        NativeBasic::from_def(&def(", repeat_slip_2 = \"0.5\", repeat_gain_3 = \"0\"")).unwrap();
    for s in 0..20 {
        assert_eq!(
            slip.with_errors(&seq, &mut Stream::new(s, "slip")),
            both.with_errors(&seq, &mut Stream::new(s, "slip"))
        );
    }
    // loss and gain split one draw: with 0.5 / 0.5 every CA run changes by exactly one unit
    let half =
        NativeBasic::from_def(&def(", repeat_slip_2 = \"0.5\", repeat_gain_2 = \"0.5\"")).unwrap();
    let mut seen = [false; 2];
    for s in 0..40 {
        let n = half.with_errors(&seq, &mut Stream::new(s, "slip")).len();
        assert!(n + 2 == seq.len() || n == seq.len() + 2, "seed {s}: {n}");
        seen[usize::from(n > seq.len())] = true;
    }
    assert!(seen[0] && seen[1]);
    assert!(
        NativeBasic::from_def(&def(", repeat_slip_2 = \"0.6\", repeat_gain_2 = \"0.5\"")).is_err()
    );
    assert!(NativeBasic::from_def(&def(", repeat_gain_4plus = \"-0.1\"")).is_err());
}

#[test]
fn repeat_slip_scale_unit_grows_with_run_length() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    let run = |n: usize| [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(n), b"TGACGATTAG"].concat();
    let unit = NativeBasic::from_def(&def(
        ", repeat_slip_2 = \"0.03\", repeat_slip_scale = \"unit\"",
    ))
    .unwrap();
    let changed = |a: &NativeBasic, n: usize| {
        let seq = run(n);
        (0..400)
            .filter(|&s| a.with_errors(&seq, &mut Stream::new(s, "slip")).len() != seq.len())
            .count()
    };
    // per unit: 1 - 0.97^8 = 0.22 at (CA)8, 1 - 0.97^40 = 0.70 at (CA)40
    let (short, long) = (changed(&unit, 8), changed(&unit, 40));
    assert!(
        (60..120).contains(&short) && (250..310).contains(&long),
        "{short} {long}"
    );
    // per run (the default) is flat in length
    let flat = NativeBasic::from_def(&def(", repeat_slip_2 = \"0.3\"")).unwrap();
    let (fs, fl) = (changed(&flat, 8), changed(&flat, 40));
    assert!(fs.abs_diff(fl) < 40, "{fs} {fl}");
    assert!(
        NativeBasic::from_def(&def(
            ", repeat_slip_2 = \"0.03\", repeat_slip_scale = \"bp\""
        ))
        .is_err()
    );
    assert!(NativeBasic::from_def(&def(", repeat_slip_scale = \"unit\"")).is_err());
}

#[test]
fn repeat_slip_multi_and_locus_sd() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(20), b"TGACGATTAG"].concat();
    let two =
        NativeBasic::from_def(&def(", repeat_slip_2 = \"1\", repeat_slip_multi = \"1\"")).unwrap();
    assert_eq!(
        two.with_errors(&seq, &mut Stream::new(1, "slip")).len(),
        seq.len() - 4,
        "two units lost"
    );
    // the per-locus multiplier depends on the run's context only: two contexts, many seeds, different change rates
    let loc = NativeBasic::from_def(&def(
        ", repeat_slip_2 = \"0.3\", repeat_slip_locus_sd = \"1.5\"",
    ))
    .unwrap();
    let other = [b"TTGGCCAAGTC".as_slice(), &b"CA".repeat(20), b"GGATCCTTAA"].concat();
    let rate = |s: &[u8]| {
        (0..400)
            .filter(|&k| loc.with_errors(s, &mut Stream::new(k, "slip")).len() != s.len())
            .count()
    };
    let (a, b) = (rate(&seq), rate(&other));
    assert!(
        a.max(b) > 2 * a.min(b),
        "per-locus rates should differ: {a} {b}"
    );
    assert_eq!(rate(&seq), a, "deterministic per locus");
    for bad in [
        ", repeat_slip_2 = \"0.1\", repeat_slip_multi = \"2\"",
        ", repeat_slip_2 = \"0.1\", repeat_slip_locus_sd = \"-1\"",
        ", repeat_slip_multi = \"0.2\"",
    ] {
        assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
    }
}

#[test]
fn repeat_slip_units_max_caps_the_per_unit_length() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", repeat_slip_2 = \"0.03\"{extra} }}\n"
        ))
        .unwrap()
    };
    let run = |n: usize| [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(n), b"TGACGATTAG"].concat();
    let changed = |a: &NativeBasic, n: usize| {
        let seq = run(n);
        (0..400)
            .filter(|&s| a.with_errors(&seq, &mut Stream::new(s, "slip")).len() != seq.len())
            .count()
    };
    let cap = NativeBasic::from_def(&def(
        ", repeat_slip_scale = \"unit\", repeat_slip_units_max = \"8\"",
    ))
    .unwrap();
    let free = NativeBasic::from_def(&def(", repeat_slip_scale = \"unit\"")).unwrap();
    // (CA)40 under a cap of 8 changes like (CA)8 (1 - 0.97^8 = 0.22), not like the uncapped 0.70; below the cap equal
    let (c8, c40, f40) = (changed(&cap, 8), changed(&cap, 40), changed(&free, 40));
    assert!(c8.abs_diff(c40) < 40 && f40 > c40 + 100, "{c8} {c40} {f40}");
    assert_eq!(
        changed(&cap, 6),
        changed(&free, 6),
        "no effect below the cap"
    );
    for bad in [
        ", repeat_slip_scale = \"unit\", repeat_slip_units_max = \"0\"",
        ", repeat_slip_units_max = \"8\"",
        ", repeat_slip_scale = \"unit\", repeat_slip_units_max = \"2.5\"",
    ] {
        assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
    }
}

#[test]
fn repeat_slip_locus_sd_is_shared_by_both_alleles_of_a_locus() {
    // per run, so length itself does not change the rate: (CA)20 and (CA)21 at the same flanks share one multiplier,
    // while the same lengths at other flanks draw another (locus_sd 1.5: multipliers differ by far more than noise)
    let def = AdapterDef::from_toml(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = { read_len = \"5000\", read_len_sd = \"1\", repeat_slip_2 = \"0.2\", repeat_slip_locus_sd = \"1.5\" }\n",
    )
    .unwrap();
    let a = NativeBasic::from_def(&def).unwrap();
    let at = |l: &[u8], n: usize, r: &[u8]| [l, &b"CA".repeat(n), r].concat();
    let rate = |s: &[u8]| {
        (0..800)
            .filter(|&k| a.with_errors(s, &mut Stream::new(k, "slip")).len() != s.len())
            .count()
    };
    let (l1, r1, l2, r2) = (
        b"ACGTTGCAAGT".as_slice(),
        b"TGACGATTAG".as_slice(),
        b"TTGGCCAAGTC".as_slice(),
        b"GGATCCTTAA".as_slice(),
    );
    let (x20, x21) = (rate(&at(l1, 20, r1)), rate(&at(l1, 21, r1)));
    assert!(
        x20.abs_diff(x21) < 60,
        "same locus, both lengths: {x20} {x21}"
    );
    let (y20, y21) = (rate(&at(l2, 20, r2)), rate(&at(l2, 21, r2)));
    assert!(y20.abs_diff(y21) < 60, "{y20} {y21}");
    assert!(x20.max(y20) > 2 * x20.min(y20), "loci differ: {x20} {y20}");
}

#[test]
fn repeat_slip_units_free_skips_the_first_units() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", repeat_slip_2 = \"0.03\"{extra} }}\n"
        ))
        .unwrap()
    };
    let run = |n: usize| [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(n), b"TGACGATTAG"].concat();
    let changed = |a: &NativeBasic, n: usize| {
        let seq = run(n);
        (0..400)
            .filter(|&s| a.with_errors(&seq, &mut Stream::new(s, "slip")).len() != seq.len())
            .count()
    };
    let free = NativeBasic::from_def(&def(
        ", repeat_slip_scale = \"unit\", repeat_slip_units_free = \"8\"",
    ))
    .unwrap();
    let plain = NativeBasic::from_def(&def(", repeat_slip_scale = \"unit\"")).unwrap();
    // (CA)8 never slips; (CA)16 counts 8 units, like an uncapped (CA)8 (1 - 0.97^8 = 0.22)
    assert_eq!(changed(&free, 8), 0);
    let (f16, p8) = (changed(&free, 16), changed(&plain, 8));
    assert!(f16.abs_diff(p8) < 40, "{f16} {p8}");
    for bad in [
        ", repeat_slip_scale = \"unit\", repeat_slip_units_free = \"0\"",
        ", repeat_slip_units_free = \"8\"",
    ] {
        assert!(NativeBasic::from_def(&def(bad)).is_err(), "{bad}");
    }
}

#[test]
fn slip_read_edits_bases_and_qualities_together() {
    use std::collections::BTreeMap;
    let params = |kv: &[(&str, &str)]| -> BTreeMap<String, String> {
        kv.iter()
            .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
            .collect()
    };
    let seq = [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(10), b"TGACGATTAG"].concat();
    let qual: Vec<u8> = (0..seq.len())
        .map(|i| b'!' + u8::try_from(i).unwrap())
        .collect();
    let loss = slip_model(&params(&[("repeat_slip_2", "1")])).unwrap();
    let (s, q) = slip_read(&seq, &qual, &loss, &mut Stream::new(1, "s"));
    // the run's last unit goes from both: bases and their own qualities
    assert_eq!(
        s,
        [b"ACGTTGCAAGT".as_slice(), &b"CA".repeat(9), b"TGACGATTAG"].concat()
    );
    assert_eq!(q, [&qual[..29], &qual[31..]].concat());
    let gain = slip_model(&params(&[("repeat_gain_2", "1")])).unwrap();
    let (s, q) = slip_read(&seq, &qual, &gain, &mut Stream::new(1, "s"));
    assert_eq!(s.len(), seq.len() + 2);
    assert_eq!(
        q,
        [&qual[..31], &qual[29..31], &qual[31..]].concat(),
        "an added unit repeats its qualities"
    );
    for bad in [
        params(&[("foo", "1")]),
        params(&[("repeat_slip_2", "2")]),
        params(&[("repeat_slip_scale", "unit")]),
        params(&[]),
    ] {
        assert!(slip_model(&bad).is_err(), "{bad:?}");
    }
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "small counts")]
fn read_rate_sd_overdisperses_per_read_errors() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"pacbio\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\", error_rate = \"0.002\", ins_rate = \"0.002\", del_rate = \"0.002\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = b"ACGTTGCAAGTCCATG".repeat(25);
    // per read: number of changed positions (length change + substitutions at aligned positions, a cheap proxy)
    let errs = |m: &NativeBasic, s: u64| {
        let r = m.record(1, &seq, true, &mut Stream::new(s, "r"));
        r.seq.len().abs_diff(seq.len())
            + r.seq
                .iter()
                .zip(&seq)
                .filter(|(a, b)| a != b)
                .count()
                .min(1)
    };
    let (plain, wide) = (
        NativeBasic::from_def(&def("")).unwrap(),
        NativeBasic::from_def(&def(", read_rate_sd = \"1.2\"")).unwrap(),
    );
    let stats = |m: &NativeBasic| {
        let v: Vec<f64> = (0..3000).map(|s| errs(m, s) as f64).collect();
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        (
            mean,
            v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / v.len() as f64 / mean,
        )
    };
    let ((m0, d0), (m1, d1)) = (stats(&plain), stats(&wide));
    assert!(d1 > 1.5 * d0, "dispersion {d0:.2} -> {d1:.2}");
    assert!((m1 / m0 - 1.0).abs() < 0.25, "mean kept {m0:.3} -> {m1:.3}");
    // unset or 0: no draw, identical output
    let zero = NativeBasic::from_def(&def(", read_rate_sd = \"0\"")).unwrap();
    assert_eq!(
        plain.record(1, &seq, true, &mut Stream::new(9, "r")),
        zero.record(1, &seq, true, &mut Stream::new(9, "r"))
    );
    assert!(NativeBasic::from_def(&def(", read_rate_sd = \"4\"")).is_err());
}

fn indel_def(extra: &str) -> crate::Result<NativeBasic> {
    NativeBasic::from_def(
        &AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
        ))
        .unwrap(),
    )
}

#[test]
fn indel_len_unset_keeps_the_single_base_output() {
    let seq = [
        b"ACGTTGCAAGTCCCCCCGATAAAAAGT".as_slice(),
        &b"CA".repeat(10),
        b"TGACGATTAGGGGGGGTTACG",
    ]
    .concat();
    let n = indel_def(
        ", error_rate = \"0.02\", del_rate = \"0.05\", ins_rate = \"0.05\", repeat_del_rate = \"0.1\", \
         homopolymer_min = \"3\", homopolymer_del_rate = \"0.2\", homopolymer_ins_rate = \"0.01,0.1\"",
    )
    .unwrap();
    let out = n.with_errors(&seq, &mut Stream::new(7, "indel"));
    // the output of main before del_len / ins_len existed, same seed
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "ACGTTGCAAGTCCCCCGATAAAAGTCACACACACAACACTACAGCACATGACGATTAGGGGGGGGTTACG"
    );
}

#[test]
fn indel_len_sets_every_event_length() {
    // the last base is the only T: when it survives, no deletion was clipped at the read end
    let seq = b"ACGGCAGCCAGACGCAGGACCAGCAGACGACCGAGCAGCACGAGGCAGCAGCCAGT";
    let del = indel_def(", del_rate = \"0.2\", del_len = \"0,1\"").unwrap();
    let mut removed = 0;
    for s in 0..50 {
        let out = del.with_errors(seq, &mut Stream::new(s, "del"));
        if out.last() == Some(&b'T') {
            assert_eq!((seq.len() - out.len()) % 2, 0, "seed {s}: 2-bp deletions");
            removed += seq.len() - out.len();
        }
    }
    assert!(removed > 100, "deletions happened: {removed}");
    let ins = indel_def(", ins_rate = \"0.2\", ins_len = \"0,0,1\"").unwrap();
    let hp = indel_def(", homopolymer_ins_rate = \"0.2\", ins_len = \"0,0,1\"").unwrap();
    for s in 0..20 {
        let out = ins.with_errors(seq, &mut Stream::new(s, "ins"));
        assert!(out.len() > seq.len(), "seed {s}: insertions happened");
        assert_eq!((out.len() - seq.len()) % 3, 0, "seed {s}: 3-bp insertions");
        let out = hp.with_errors(seq, &mut Stream::new(s, "ins"));
        assert_eq!((out.len() - seq.len()) % 3, 0, "seed {s}: 3 copies");
    }
}

#[test]
fn indel_len_rejects_invalid_lists() {
    for bad in [
        ", del_rate = \"0.1\", del_len = \"0.5,0.4\"",
        ", del_rate = \"0.1\", del_len = \"1.5,-0.5\"",
        ", del_rate = \"0.1\", del_len = \"0.9,x\"",
        ", del_rate = \"0.1\", del_len = \"\"",
        ", ins_rate = \"0.1\", ins_len = \"0.5,0.6\"",
        ", del_len = \"1\"",
        ", ins_len = \"1\"",
    ] {
        assert!(indel_def(bad).is_err(), "{bad}");
    }
    assert!(indel_def(", del_rate = \"0.1\", del_len = \"0.9,0.0999999999\"").is_ok());
}

fn ctx_def(extra: &str) -> crate::Result<NativeBasic> {
    NativeBasic::from_def(
        &AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = {{ read_len = \"60\", fragment_mean = \"150\", fragment_sd = \"20\"{extra} }}\n"
        ))
        .unwrap(),
    )
}

/// Read positions `i` whose preceding bases are `motif`.
fn after(seq: &[u8], motif: &[u8]) -> Vec<usize> {
    (motif.len()..seq.len())
        .filter(|&i| &seq[i - motif.len()..i] == motif)
        .collect()
}

#[test]
fn context_sub_unset_or_zero_draws_nothing() {
    let seq = b"ACGGCTAGGCCATGGCAGCCTTAGGCGCCAT".repeat(40);
    let job = HaploidJob {
        record: "h",
        sequence: &seq,
        quantity: Quantity::Reads(200),
        seed: 9,
        threads: 1,
    };
    let unset = ctx_def(", error_rate = \"0.01\"").unwrap();
    assert_eq!(unset.context_sub, None);
    let zero =
        ctx_def(", error_rate = \"0.01\", context_sub_motif = \"GGC\", context_sub_rate = \"0\"");
    let (a, b) = (
        unset.simulate(&job).unwrap(),
        zero.unwrap().simulate(&job).unwrap(),
    );
    assert_eq!(a.r1, b.r1);
    assert_eq!(a.r2, b.r2);
    assert!(
        a.r1.iter()
            .chain(a.r2.iter().flatten())
            .all(|r| r.qual.iter().all(|&q| q == 30 + 33))
    );
    let on =
        ctx_def(", error_rate = \"0.01\", context_sub_motif = \"GGC\", context_sub_rate = \"1\"");
    assert_ne!(on.unwrap().simulate(&job).unwrap().r1, a.r1);
}

#[test]
fn context_sub_hits_every_base_after_the_motif() {
    let nb = ctx_def(
        ", context_sub_motif = \"GGC\", context_sub_rate = \"1\", context_sub_qual = \"12\"",
    )
    .unwrap();
    let seq = b"ACGGCTAGGCCATGGCAGCCTTAGGCGCCATGGC".to_vec();
    let hits = after(&seq, b"GGC");
    assert_eq!(
        hits,
        [5, 10, 16, 26],
        "a motif at the read end has no next base"
    );
    let r = nb.record(0, &seq, true, &mut Stream::new(3, "ctx"));
    assert_eq!((r.seq.len(), r.qual.len()), (seq.len(), seq.len()));
    for (i, &b) in seq.iter().enumerate() {
        if hits.contains(&i) {
            assert_ne!(r.seq[i], b, "base {i} after GGC substituted");
            assert_eq!(r.qual[i], 12 + 33);
        } else {
            assert_eq!((r.seq[i], r.qual[i]), (b, 30 + 33), "base {i} untouched");
        }
    }
}

#[test]
fn context_sub_is_strand_specific() {
    let nb = ctx_def(", context_sub_motif = \"GGC\", context_sub_rate = \"1\"").unwrap();
    let fwd = b"ACGGCTAGGCCATGGCAAGCCTTAGGCTTGCCATTA".to_vec();
    let rev = revcomp(&fwd);
    let changed = |read: &[u8], seed: &str| -> Vec<usize> {
        let out = nb.record(0, read, true, &mut Stream::new(1, seed)).seq;
        (0..read.len()).filter(|&i| read[i] != out[i]).collect()
    };
    let f = changed(&fwd, "f");
    // reverse-read position i is genomic position len - 1 - i
    let r: Vec<usize> = changed(&rev, "r")
        .iter()
        .map(|i| fwd.len() - 1 - i)
        .collect();
    assert_eq!(f, after(&fwd, b"GGC"));
    assert!(!f.is_empty() && !r.is_empty());
    assert!(
        f.iter().all(|i| !r.contains(i)),
        "forward {f:?} vs reverse {r:?}"
    );
}

#[test]
fn context_sub_invalid_combinations_are_config_errors() {
    for bad in [
        ", context_sub_motif = \"GGC\"",
        ", context_sub_rate = \"0.5\"",
        ", context_sub_qual = \"11\"",
        ", context_sub_motif = \"GGC\", context_sub_qual = \"11\"",
        ", context_sub_motif = \"GGN\", context_sub_rate = \"0.5\"",
        ", context_sub_motif = \"\", context_sub_rate = \"0.5\"",
        ", context_sub_motif = \"GGCGGCA\", context_sub_rate = \"0.5\"",
        ", context_sub_motif = \"GGC\", context_sub_rate = \"1.5\"",
        ", context_sub_motif = \"GGC\", context_sub_rate = \"0.5\", context_sub_qual = \"1\"",
        ", context_sub_motif = \"GGC\", context_sub_rate = \"0.5\", context_sub_qual = \"61\"",
    ] {
        assert!(
            matches!(ctx_def(bad), Err(crate::Error::InvalidAdapter { .. })),
            "{bad} must be rejected"
        );
    }
    let ok = ctx_def(", context_sub_motif = \"GGC\", context_sub_rate = \"0.5\"").unwrap();
    assert_eq!(ok.context_sub, Some((b"GGC".to_vec(), 0.5, 11)));
}

#[test]
fn read_rate_mix_makes_a_noisy_read_fraction() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"2000\", read_len_sd = \"1\", ins_rate = \"0.000001\", del_rate = \"0.002\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = b"ACGTTGCAAGTCCATG".repeat(25);
    let m = NativeBasic::from_def(&def(", read_rate_mix = \"0.1:20\"")).unwrap();
    // 10 % of reads at 20x the deletion rate (insertions ~0, so length change = deletions): ~16 vs ~0.8 per read
    let d: Vec<usize> = (0..2000)
        .map(|s| {
            m.record(1, &seq, true, &mut Stream::new(s, "r"))
                .seq
                .len()
                .abs_diff(seq.len())
        })
        .collect();
    let noisy = d.iter().filter(|&&x| x >= 6).count();
    assert!((100..=320).contains(&noisy), "{noisy} noisy reads of 2000");
    for bad in ["0.1", "1.5:3", "0.1:0.5", "x:2"] {
        assert!(
            NativeBasic::from_def(&def(&format!(", read_rate_mix = \"{bad}\""))).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn read_rate_weights_move_the_noise_between_error_types() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"2000\", read_len_sd = \"1\", ins_rate = \"0.000001\", del_rate = \"0.002\", read_rate_mix = \"0.1:20\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = b"ACGTTGCAAGTCCATG".repeat(25);
    let dels = |m: &NativeBasic| -> Vec<usize> {
        (0..2000)
            .map(|s| {
                m.record(1, &seq, true, &mut Stream::new(s, "r"))
                    .seq
                    .len()
                    .abs_diff(seq.len())
            })
            .collect()
    };
    // indel weight 0: every read at the mean multiplier (0.9 + 0.1 x 20 = 2.9), so ~2.3 deletions, Poisson, few >= 6;
    // weight 2: the 10 % noisy reads carry it all (mean unchanged)
    for (w, noisy_max, noisy_min) in [("1,0,1", 120, 0), ("1,2,1", 400, 150)] {
        let d =
            dels(&NativeBasic::from_def(&def(&format!(", read_rate_weights = \"{w}\""))).unwrap());
        let mean = f64::from(u32::try_from(d.iter().sum::<usize>()).unwrap()) / 2000.0;
        let noisy = d.iter().filter(|&&x| x >= 6).count();
        assert!((2.0..2.7).contains(&mean), "{w}: mean {mean}");
        assert!(
            (noisy_min..=noisy_max).contains(&noisy),
            "{w}: {noisy} noisy"
        );
    }
    let plain = NativeBasic::from_def(&def("")).unwrap();
    assert_eq!(
        dels(&plain),
        dels(&NativeBasic::from_def(&def(", read_rate_weights = \"1,1,1\"")).unwrap())
    );
    for bad in ["1,1", "1,4,1", "a,1,1"] {
        assert!(
            NativeBasic::from_def(&def(&format!(", read_rate_weights = \"{bad}\""))).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn read_rate_max_clips_the_noisy_reads() {
    let def = |extra: &str| {
        AdapterDef::from_toml(&format!(
            "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"2000\", read_len_sd = \"1\", ins_rate = \"0.000001\", del_rate = \"0.002\", read_rate_mix = \"0.1:20\"{extra} }}\n"
        ))
        .unwrap()
    };
    let seq = b"ACGTTGCAAGTCCATG".repeat(25);
    let noisy = |m: &NativeBasic| {
        (0..2000)
            .filter(|&s| {
                m.record(1, &seq, true, &mut Stream::new(s, "r"))
                    .seq
                    .len()
                    .abs_diff(seq.len())
                    >= 6
            })
            .count()
    };
    // uncapped: the 10 % at 20x (~16 deletions) are noisy; capped at 2x every read has ~1.6, so few reach 6
    assert!(noisy(&NativeBasic::from_def(&def("")).unwrap()) > 100);
    assert!(noisy(&NativeBasic::from_def(&def(", read_rate_max = \"2\"")).unwrap()) < 20);
    // unset = no clip: byte-identical to a cap no read reaches (mix 0.1:20, no sd, so m <= 20)
    let reads = |m: &NativeBasic| -> Vec<Vec<u8>> {
        (0..300)
            .map(|s| m.record(1, &seq, true, &mut Stream::new(s, "r")).seq)
            .collect()
    };
    assert_eq!(
        reads(&NativeBasic::from_def(&def("")).unwrap()),
        reads(&NativeBasic::from_def(&def(", read_rate_max = \"1000\"")).unwrap())
    );
    for bad in ["0", "-1", "inf", "NaN", "x"] {
        assert!(
            NativeBasic::from_def(&def(&format!(", read_rate_max = \"{bad}\""))).is_err(),
            "{bad}"
        );
    }
}
