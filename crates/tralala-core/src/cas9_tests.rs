use super::*;

// 25 bp left part: guide G1 (20) + PAM AGG; then the target; then CCT + revcomp(G2).
const G1: &str = "GATTACAGATTACAGATTAC";
const G2: &str = "TTTTCCCCGGGGAAAATTCC"; // revcomp: GGAATTTTCCCCGGGGAAAA

const fn d(
    mode: Cas9Mode,
    length: Option<MoleculeLength>,
    f: f64,
    off_len: Option<MoleculeLength>,
) -> Design {
    Design {
        mode,
        length,
        off_target_fraction: f,
        off_target_length: off_len,
    }
}

fn hap() -> Vec<u8> {
    [
        b"aa".as_slice(),
        G1.as_bytes(),
        b"AGG",
        b"TATATATATATATATATATA",
        b"CCT",
        b"GGAATTTTCCCCGGGGAAAA",
        b"tt",
    ]
    .concat()
}

#[test]
fn guides_are_located_once_with_pam() {
    let h = hap();
    let l = find_cut(&h, G1, "h").expect("left");
    assert_eq!(
        l,
        Cut {
            pos: 2 + 17,
            forward: true
        }
    );
    let r = find_cut(&h, G2, "h").expect("right");
    // CCT at 45, protospacer (minus) at [48, 68); cut 3 bp from the PAM: 48 + 3.
    assert_eq!(
        r,
        Cut {
            pos: 51,
            forward: false
        }
    );
    // No PAM after the match: zero hits.
    let no_pam = [G1.as_bytes(), b"ATT"].concat();
    let e = find_cut(&no_pam, G1, "h1").unwrap_err().to_string();
    assert!(
        e.contains(G1) && e.contains("matches 0 times") && e.contains("h1"),
        "{e}"
    );
    // Twice: error.
    let twice = [h.as_slice(), &h].concat();
    let e = find_cut(&twice, G1, "h").unwrap_err().to_string();
    assert!(e.contains("matches 2 times"), "{e}");
}

#[test]
fn both_ends_and_off_target_draws() {
    let h = hap();
    let cuts = [
        find_cut(&h, G2, "h").expect("r"),
        find_cut(&h, G1, "h").expect("l"),
    ];
    let mut rng = Stream::new(1, "x");
    let m = molecules(
        h.len(),
        cuts,
        &d(Cas9Mode::BothEnds, None, 0.0, None),
        10,
        &mut rng,
    )
    .expect("m");
    assert_eq!(
        m,
        vec![Piece {
            start: 19,
            end: 51,
            reads: 10
        }]
    );
    assert_eq!(
        h[19..51],
        *format!("TACAGG{}CCTGGA", "TA".repeat(10)).as_bytes()
    );
    assert_eq!(split_reads(10, 0.3), (7, 3));
    assert!(has_acgt(b"nnnAn"));
    assert!(!has_acgt(b"NNNnn"));
    let model = MoleculeLength {
        mean: 120.0,
        sd: 20.0,
    };
    let lens = [100_u64, 900];
    let weights = [100.0, 900.0];
    let mut long_hits = 0;
    for _ in 0..200 {
        let (ci, s, e) = draw_off_target(&lens, &weights, model, &mut rng).expect("win");
        assert!(s < e && e <= lens[ci]);
        long_hits += usize::from(ci == 1);
    }
    assert!(long_hits > 150, "{long_hits}");
}

const fn ml(mean: f64, sd: f64) -> MoleculeLength {
    MoleculeLength { mean, sd }
}

#[test]
fn one_end_starts_at_the_cut_and_clips() {
    let len = 1000;
    let cut = |pos, forward| Cut { pos, forward };
    let cuts = [cut(100, true), cut(900, false)];
    let l = Some(ml(300.0, 0.0));
    let mut rng = Stream::new(3, "cas9");
    let m = molecules(len, cuts, &d(Cas9Mode::OneEnd, l, 0.0, None), 50, &mut rng).expect("m");
    assert_eq!(m.len(), 2, "{m:?}");
    assert_eq!((m[0].start, m[0].end), (100, 400));
    assert_eq!((m[1].start, m[1].end), (600, 900));
    assert_eq!(m.iter().map(|p| p.reads).sum::<u64>(), 50);
    // Longer than the haplotype: clipped at its ends.
    let m = molecules(
        len,
        cuts,
        &d(Cas9Mode::OneEnd, Some(ml(5000.0, 0.0)), 0.0, None),
        20,
        &mut rng,
    )
    .expect("m");
    assert_eq!(
        m.iter().map(|p| (p.start, p.end)).collect::<Vec<_>>(),
        vec![(0, 900), (100, 1000)]
    );
    // Same seed, same molecules.
    let run = || {
        let mut r = Stream::new(9, "d");
        molecules(
            len,
            cuts,
            &d(Cas9Mode::OneEnd, Some(ml(300.0, 80.0)), 0.0, None),
            200,
            &mut r,
        )
        .expect("m")
    };
    assert_eq!(run(), run());
    assert!(run().iter().any(|p| (p.end - p.start) % 100 != 0));
    // PAM facing outward: error.
    let out = [cut(100, false), cut(900, false)];
    assert!(molecules(len, out, &d(Cas9Mode::OneEnd, l, 0.0, None), 5, &mut rng).is_err());
}

#[test]
fn config_checks() {
    let ok = [G1.to_string(), G2.to_string()];
    let ol = Some(MoleculeLength {
        mean: 400.0,
        sd: 50.0,
    });
    assert_eq!(
        check(Some(&ok), None, &d(Cas9Mode::BothEnds, None, 0.1, ol)),
        Vec::<String>::new()
    );
    assert_eq!(
        check(
            None,
            Some("cuts.bed"),
            &d(Cas9Mode::BothEnds, None, 0.1, ol)
        ),
        Vec::<String>::new()
    );
    assert_eq!(
        check(Some(&ok), None, &d(Cas9Mode::BothEnds, None, 0.1, None)).len(),
        1
    );
    assert_eq!(
        check(None, None, &d(Cas9Mode::BothEnds, None, 0.0, None)).len(),
        1
    );
    assert_eq!(
        check(
            Some(&ok),
            Some("cuts.bed"),
            &d(Cas9Mode::BothEnds, None, 0.0, None)
        )
        .len(),
        1
    );
    assert_eq!(
        check(None, Some(" "), &d(Cas9Mode::BothEnds, None, 0.0, None)).len(),
        1
    );
    let bad = ["ACGT".to_string(), "NNNNNNNNNNNNNNNNNNNN".to_string()];
    let l = Some(MoleculeLength {
        mean: 0.0,
        sd: -1.0,
    });
    assert_eq!(
        check(Some(&bad), None, &d(Cas9Mode::OneEnd, l, 2.0, l)).len(),
        5
    );
    assert_eq!(
        check(Some(&ok), None, &d(Cas9Mode::OneEnd, None, 0.0, None)).len(),
        1
    );
    assert_eq!(
        check(Some(&ok), None, &d(Cas9Mode::BothEnds, l, 0.0, None)).len(),
        1
    );
}

#[test]
fn cuts_bed_and_coordinate_map() {
    let bed = parse_cuts("c1\t1020\t1220\ttarget1\nc1\t5000\t5200\n").expect("bed");
    assert_eq!(
        locus_cuts(&bed, "c1", (1100, 1150), "P").expect("hit"),
        (1020, 1220)
    );
    assert!(locus_cuts(&bed, "c1", (3000, 3050), "P").is_err());
    let dup = parse_cuts("c1\t1020\t1220\nc1\t1050\t1200\n").expect("dup");
    assert!(locus_cuts(&dup, "c1", (1100, 1150), "P").is_err());

    // Flank5 ref [1000, 1100) -> hap [0, 100); 300 bp repeat -> hap [100, 400);
    // flank3 ref [1150, 1250) -> hap [400, 500).
    let map = vec![
        MapRecord {
            hap_start: 0,
            hap_end: 100,
            kind: MapKind::Flank { ref_start0: 1000 },
        },
        MapRecord {
            hap_start: 100,
            hap_end: 400,
            kind: MapKind::Unit {
                segment: "r".into(),
                index: 1,
                symbol: "A".into(),
                variant: None,
            },
        },
        MapRecord {
            hap_start: 400,
            hap_end: 500,
            kind: MapKind::Flank { ref_start0: 1150 },
        },
    ];
    let mapped = map_cuts(&map, (1020, 1220), (1100, 1150), "h1").expect("map");
    assert_eq!(
        mapped,
        [
            Cut {
                pos: 20,
                forward: true
            },
            Cut {
                pos: 470,
                forward: false
            }
        ]
    );
    // Boundary edges of the flanks work; 1 bp inside repeat or past flank fails.
    assert!(map_cuts(&map, (1000, 1250), (1100, 1150), "h1").is_ok());
    for bad in [
        (1100, 1220),
        (1110, 1220),
        (1020, 1150),
        (1020, 1140),
        (999, 1220),
        (1020, 1251),
    ] {
        assert!(map_cuts(&map, bad, (1100, 1150), "h1").is_err(), "{bad:?}");
    }
}

#[test]
fn wide_sd_resamples_above_the_short_template_floor() {
    let mut rng = Stream::new(7, "wide");
    let m = MoleculeLength {
        mean: 7208.0,
        sd: 5569.0,
    };
    for _ in 0..500 {
        let (_, s, e) = draw_off_target(&[100_000], &[1.0], m, &mut rng).expect("draw");
        assert!(e - s >= 100, "got {} bp", e - s);
    }
}
