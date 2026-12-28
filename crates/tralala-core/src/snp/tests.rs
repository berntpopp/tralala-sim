use super::*;

/// flank [0,10) at ref 100 (lower case), units rep:1..3 of 3 bp at [10,19) (unit 2 edited),
/// flank [19,30) at ref 110.
fn hap() -> Assembled {
    let unit = |i: u32, s: u64, variant: Option<&str>| MapRecord {
        hap_start: s,
        hap_end: s + 3,
        kind: MapKind::Unit {
            segment: "rep".into(),
            index: i,
            symbol: "CAG".into(),
            variant: variant.map(String::from),
        },
    };
    Assembled {
        name: "T.c1.1".into(),
        sequence: b"acgtacgtacCAGCTGCAGTTGCATGCATG".to_vec(),
        map: vec![
            MapRecord {
                hap_start: 0,
                hap_end: 10,
                kind: MapKind::Flank { ref_start0: 100 },
            },
            unit(1, 10, None),
            unit(2, 13, Some("v")),
            unit(3, 16, None),
            MapRecord {
                hap_start: 19,
                hap_end: 30,
                kind: MapKind::Flank { ref_start0: 110 },
            },
        ],
    }
}

fn spec(pos: u64, r: u8, a: u8) -> SnpSpec {
    SnpSpec {
        haplotype: "T.c1.1".into(),
        pos,
        ref_base: r,
        alt: a,
    }
}

#[test]
fn parse_tsv_rows_and_errors() {
    let text = "haplotype\tpos\tref\talt\n# note\n\nT.c1.1\t5\ta\tG\n";
    assert_eq!(parse_tsv(text).expect("ok"), [spec(5, b'A', b'G')]);
    for bad in [
        "x\t0\tA\tG",
        "x\t1\tA\tA",
        "x\t1\tN\tG",
        "x\t1\tA",
        "x\tone\tA\tG",
    ] {
        assert!(parse_tsv(bad).is_err(), "{bad}");
    }
}

#[test]
fn parse_tsv_keeps_haplotype_prefixed_id_and_comment_then_header() {
    let rows = parse_tsv("haplotype1.c1.1\t10\tA\tG\n").expect("headerless");
    assert_eq!(
        rows,
        [SnpSpec {
            haplotype: "haplotype1.c1.1".into(),
            pos: 10,
            ref_base: b'A',
            alt: b'G',
        }]
    );
    let commented = "# file header\nhaplotype\tpos\tref\talt\nT.c1.1\t5\tA\tG\n";
    assert_eq!(
        parse_tsv(commented).expect("commented"),
        [spec(5, b'A', b'G')]
    );
}

#[test]
fn file_snps_map_to_targets() {
    let h = hap();
    let s = from_specs(&h, &[&spec(5, b'A', b'G'), &spec(12, b'A', b'T')]).expect("ok");
    assert_eq!(s[0].target, Target::Flank { ref_pos: 105 });
    assert_eq!(
        s[1].target,
        Target::Unit {
            segment: "rep".into(),
            unit: 1,
            offset: 1
        }
    );
    assert_eq!(position(&h, &s[0].target), Some(4));
    assert_eq!(position(&h, &s[1].target), Some(11));
    assert_eq!(position(&h, &Target::Flank { ref_pos: 121 }), Some(29));
    assert_eq!(position(&h, &Target::Flank { ref_pos: 122 }), None);
    assert!(
        from_specs(&h, &[&spec(5, b'C', b'G')]).is_err(),
        "ref mismatch"
    );
    assert!(
        from_specs(&h, &[&spec(15, b'T', b'G')]).is_err(),
        "edited unit"
    );
    assert!(
        from_specs(&h, &[&spec(31, b'A', b'G')]).is_err(),
        "past the end"
    );
}

#[test]
fn apply_keeps_case_and_rejects_conflicts() {
    let mut h = hap();
    let s = from_specs(&h, &[&spec(5, b'A', b'G'), &spec(12, b'A', b'T')]).expect("ok");
    assert_eq!(apply(&mut h, &s).expect("apply"), [4, 11]);
    assert_eq!(&h.sequence[..13], b"acgtgcgtacCTG");
    assert!(apply(&mut h, &s[..1]).is_err(), "ref no longer matches");
    let mut h = hap();
    assert!(
        apply(&mut h, &[s[0].clone(), s[0].clone()]).is_err(),
        "duplicate"
    );
    let missing = Snp {
        target: Target::Unit {
            segment: "rep".into(),
            unit: 9,
            offset: 0,
        },
        ..s[0].clone()
    };
    assert!(apply(&mut hap(), &[missing]).is_err());
}

#[test]
fn random_respects_region_edits_and_seed() {
    let h = hap();
    let draw = |region, per_kb, taken: &[Snp]| {
        random(&h, region, per_kb, taken, &mut Stream::new(1, "snp"))
    };
    // A density of 1 per base takes every eligible position.
    let all = draw(SnpRegion::All, 1000.0, &[]);
    assert_eq!(all.len(), 27, "30 bases minus the edited unit");
    assert!(all.iter().all(|s| s.ref_base != s.alt));
    let flanks = draw(SnpRegion::Flanks, 1000.0, &[]);
    assert_eq!(flanks.len(), 21);
    assert!(
        flanks
            .iter()
            .all(|s| matches!(s.target, Target::Flank { .. }))
    );
    let repeat = draw(SnpRegion::Repeat, 1000.0, &[]);
    assert_eq!(repeat.len(), 6);
    let taken = from_specs(&h, &[&spec(5, b'A', b'G')]).expect("ok");
    assert_eq!(draw(SnpRegion::Flanks, 1000.0, &taken).len(), 20);
    assert_eq!(draw(SnpRegion::All, 0.0, &[]), Vec::new());
    assert_eq!(
        draw(SnpRegion::All, 100.0, &[]),
        draw(SnpRegion::All, 100.0, &[]),
        "same stream, same SNPs"
    );
    let mut applied = hap();
    apply(&mut applied, &all).expect("random SNPs apply");
}
