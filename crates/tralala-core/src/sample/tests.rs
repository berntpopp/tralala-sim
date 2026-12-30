use super::*;
use crate::config::VariantPlacement;

fn load(text: &str) -> Pack {
    serde_json::from_str(text).expect("pack parses")
}
fn muc1() -> Pack {
    load(include_str!("../../../../packs/ADTKD_MUC1/pack.json"))
}
fn htt() -> Pack {
    load(include_str!("../../../../packs/HD_HTT/pack.json"))
}
fn xx() -> Sample {
    Sample {
        build: "hg38".into(),
        sex: "XX".into(),
        name: None,
    }
}
fn spec(copy: u32) -> HaplotypeSpec {
    HaplotypeSpec {
        copy,
        class: None,
        lengths: BTreeMap::new(),
        chain: BTreeMap::new(),
        variants: Vec::new(),
        fraction: 1.0,
        methylation: None,
        somatic: None,
        flank_deletion: None,
    }
}
fn place(name: &str, unit: Option<u32>) -> VariantPlacement {
    VariantPlacement {
        name: name.into(),
        unit,
    }
}

#[test]
fn copies_by_chrom_class() {
    let mut p = htt();
    let sex = |s: &str| Sample {
        build: "hg38".into(),
        sex: s.into(),
        name: None,
    };
    assert_eq!(copy_number(&p, &sex("XY")).ok(), Some(2));
    p.chrom_class = ChromClass::X;
    assert_eq!(copy_number(&p, &sex("XY")).ok(), Some(1));
    assert_eq!(copy_number(&p, &sex("XXY")).ok(), Some(2));
    p.chrom_class = ChromClass::Y;
    assert_eq!(copy_number(&p, &sex("XX")).ok(), Some(0));
    p.chrom_class = ChromClass::Mt;
    assert_eq!(copy_number(&p, &sex("XY")).ok(), Some(1));
    assert!(copy_number(&p, &sex("male")).is_err());
}

#[test]
fn locus_copies_override() {
    let p = htt();
    let locus = |copies: Option<u32>, haps: Vec<HaplotypeSpec>| LocusSpec {
        pack: "p".into(),
        flank_bp: None,
        copies,
        paralog_copies: None,
        haplotype: haps,
    };
    assert_eq!(locus_copies(&p, 2, &locus(None, vec![])).ok(), Some(2));
    let para = |n: Option<u32>| LocusSpec {
        paralog_copies: n,
        ..locus(None, vec![])
    };
    assert_eq!(paralog_scale(&p, 2, &para(None)).ok(), Some(1.0));
    assert_eq!(paralog_scale(&p, 2, &para(Some(1))).ok(), Some(0.5)); // deletion spans the paralog
    assert_eq!(paralog_scale(&p, 2, &para(Some(0))).ok(), Some(0.0));
    assert!(paralog_scale(&p, 2, &para(Some(3))).is_err());
    // unset copies stays out of the serialised config: the run fingerprint (read names) is unchanged
    let json = serde_json::to_string(&locus(None, vec![])).expect("serialises");
    assert!(!json.contains("copies"), "{json}");
    assert_eq!(
        locus_copies(&p, 2, &locus(Some(1), vec![spec(1)])).ok(),
        Some(1)
    ); // deletion carrier
    for bad in [
        locus(Some(0), vec![]),
        locus(Some(3), vec![]),
        locus(Some(1), vec![spec(2)]),
    ] {
        assert!(locus_copies(&p, 2, &bad).is_err());
    }
}

#[test]
fn muc1_explicit_and_sampled() {
    let pack = muc1();
    let mut s = spec(1);
    s.lengths.insert("vntr".into(), 60);
    s.variants = vec![place("dupC", None)];
    let haps = resolve(&pack, &xx(), std::slice::from_ref(&s), 42).expect("resolve");
    assert_eq!(haps.len(), 2, "copy 2 is sampled");
    assert_eq!(haps[0].name, "ADTKD_MUC1.c1.1");
    assert_eq!(haps[1].name, "ADTKD_MUC1.c2.1");
    let units = &haps[0].segments[0].units;
    assert_eq!(units.len(), 60);
    let hit: Vec<_> = units.iter().filter(|u| u.variant.is_some()).collect();
    assert_eq!(hit.len(), 1);
    assert_eq!(hit[0].symbol, "X");
    let x = &pack.units["X"];
    assert_eq!(hit[0].sequence, format!("{}C{}", &x[..59], &x[59..])); // insert before base 60
    let l2 = haps[1].segments[0].units.len();
    assert!((20..=130).contains(&l2));
    // Deterministic for a seed.
    assert_eq!(resolve(&pack, &xx(), &[s], 42).expect("again"), haps);

    let twins = wildtype_twin(&pack, &haps);
    let wt = &twins[0].segments[0].units;
    assert!(
        wt.iter()
            .all(|u| u.variant.is_none() && u.sequence == pack.units[&u.symbol])
    );
    assert_eq!(wt.len(), 60);
    assert_eq!(twins[1], haps[1]);
}

#[test]
fn variant_strictness() {
    let pack = muc1();
    let chain: Vec<String> = [
        "1", "2", "3", "4", "5", "C", "X", "X", "V", "6", "7", "8", "9",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let with = |vars: Vec<VariantPlacement>| {
        let mut s = spec(1);
        s.chain.insert("vntr".into(), chain.clone());
        s.variants = vars;
        resolve(&pack, &xx(), &[s, spec(2)], 1)
    };
    let ok = with(vec![place("dupC", Some(7)), place("dupC", None)]).expect("two X units");
    let marked: Vec<usize> = ok[0].segments[0]
        .units
        .iter()
        .enumerate()
        .filter(|(_, u)| u.variant.is_some())
        .map(|(i, _)| i + 1)
        .collect();
    assert_eq!(marked, vec![7, 8]);
    assert!(
        matches!(
            with(vec![place("dupC", Some(1))]),
            Err(Error::Variant { .. })
        ),
        "not X"
    );
    assert!(
        matches!(
            with(vec![place("dupC", Some(14))]),
            Err(Error::Variant { .. })
        ),
        "range"
    );
    let dup = with(vec![place("dupC", Some(7)), place("dupA", Some(7))]);
    assert!(
        matches!(dup, Err(Error::Variant { .. })),
        "duplicate target"
    );
    // Units 5, X and X carry the 7-C tract that dupC needs.
    let four = with(vec![
        place("dupC", None),
        place("dupC", None),
        place("dupC", None),
        place("dupC", None),
    ]);
    assert!(four.is_err(), "only three 7-C units");
    assert!(with(vec![place("nope", None)]).is_err());
    assert!(with(vec![place("ins16bp", None)]).is_ok(), "C at unit 6");
}

#[test]
fn config_errors() {
    let pack = muc1();
    let mut half = spec(1);
    half.fraction = 0.5;
    assert!(
        resolve(&pack, &xx(), std::slice::from_ref(&half), 1).is_err(),
        "sum 0.5"
    );
    let mut other = spec(1);
    other.fraction = 0.5;
    assert_eq!(
        resolve(&pack, &xx(), &[half, other], 1)
            .expect("mosaic")
            .len(),
        3
    );
    assert!(
        resolve(&pack, &xx(), &[spec(3)], 1).is_err(),
        "copy 3 on an autosome"
    );
    let mut bad_chain = spec(1);
    bad_chain
        .chain
        .insert("vntr".into(), vec!["1".into(), "9".into()]);
    assert!(
        resolve(&pack, &xx(), &[bad_chain], 1).is_err(),
        "1 -> 9 not allowed"
    );
    let mut short = spec(1);
    short.lengths.insert("vntr".into(), 5);
    assert!(matches!(
        resolve(&pack, &xx(), &[short], 1),
        Err(Error::NoChainOfLength { .. })
    ));
    let mut unknown = spec(1);
    unknown.lengths.insert("nope".into(), 5);
    assert!(resolve(&pack, &xx(), &[unknown], 1).is_err());
}

/// The muc1 pack's default length is the Wenzel mixture pmf (31..=99); the weight-0 class `muconeup_parity`
/// restores MucOneUp's truncated normal on [20, 130] and is drawn only on request.
#[test]
fn muc1_length_models() {
    let pack = muc1();
    let (mut parity, mut outside) = (spec(1), 0);
    parity.class = Some("muconeup_parity".into());
    for seed in 0..300 {
        let haps = resolve(&pack, &xx(), std::slice::from_ref(&parity), seed).expect("resolve");
        assert_eq!(haps[0].class, "muconeup_parity");
        assert_eq!(haps[1].class, "default");
        assert!((31..=99).contains(&haps[1].segments[0].units.len()));
        let n = haps[0].segments[0].units.len();
        assert!((20..=130).contains(&n));
        outside += usize::from(!(31..=99).contains(&n));
    }
    assert!(
        outside > 0,
        "parity class draws outside the mixture support"
    );
}

#[test]
fn htt_classes_and_fixed() {
    let pack = htt();
    let mut s = spec(1);
    s.lengths.insert("cag".into(), 45); // expansion beyond the normal-band length model
    s.class = Some("loss_of_interruption".into());
    let haps = resolve(&pack, &xx(), &[s], 9).expect("resolve");
    let h = &haps[0];
    assert_eq!(h.class, "loss_of_interruption");
    assert_eq!(h.segments[0].units.len(), 45);
    assert!(h.segments[0].units.iter().all(|u| u.sequence == "CAG"));
    assert_eq!(h.segments[1].units[0].sequence, "CAGCAGCCGCCA");
    assert!(!h.segments[1].repeat);
    assert_eq!(h.segments[2].units.len(), 7);
    // A weight-0 class is never sampled.
    assert_eq!(haps[1].class, "default");
    assert_eq!(haps[1].segments[1].units[0].sequence, "CAACAGCCGCCA");
    let mut bad = spec(1);
    bad.class = Some("nope".into());
    assert!(resolve(&pack, &xx(), &[bad], 9).is_err());
}

#[test]
fn fixed_unit_bp_splits_into_counted_units() {
    let mut pack = htt();
    if let Segment::Fixed { unit_bp, .. } = &mut pack.segments[1] {
        *unit_bp = Some(3);
    }
    let haps = resolve(&pack, &xx(), &[spec(1)], 9).expect("resolve");
    let syms: Vec<&str> = haps[0].segments[1]
        .units
        .iter()
        .map(|u| u.symbol.as_str())
        .collect();
    assert_eq!(
        syms,
        ["CAA", "CAG", "CCG", "CCA"],
        "one unit per 3 bp, symbol = sequence"
    );
    assert!(!haps[0].segments[1].repeat);
    let mut whole = htt();
    if let Segment::Fixed { unit_bp, .. } = &mut whole.segments[1] {
        *unit_bp = None;
    }
    let one = resolve(&whole, &xx(), &[spec(1)], 9).expect("resolve");
    assert_eq!(one[0].segments[1].units.len(), 1, "default: one unit");
    assert_eq!(one[0].segments[1].units[0].symbol, "interruption");
}

#[test]
fn empty_fixed_placeholder_is_no_unit() {
    let mut pack = htt();
    if let Segment::Fixed { sequence, .. } = &mut pack.segments[1] {
        sequence.clear();
    }
    let haps = resolve(&pack, &xx(), &[spec(1)], 9).expect("resolve");
    assert!(
        haps[0].segments[1].units.is_empty(),
        "no copy, no map record"
    );
    assert_eq!(
        haps[0].segments.len(),
        3,
        "the segment itself stays, in order"
    );
}

#[test]
fn methylation_class_default_config_override_and_range() {
    let mut pack = htt();
    pack.allele_classes[0].methylation = Some(0.7);
    let mut lost = spec(1);
    lost.class = Some("loss_of_interruption".into());
    let haps = resolve(&pack, &xx(), &[lost.clone(), spec(2)], 9).expect("resolve");
    assert_eq!(haps[0].methylation, Some(0.7), "class default");
    assert_eq!(haps[1].methylation, None, "default class has none");
    lost.methylation = Some(0.2);
    let haps = resolve(&pack, &xx(), std::slice::from_ref(&lost), 9).expect("resolve");
    assert_eq!(haps[0].methylation, Some(0.2), "config overrides the class");
    for bad in [1.5, -0.1, f64::NAN] {
        lost.methylation = Some(bad);
        assert!(resolve(&pack, &xx(), std::slice::from_ref(&lost), 9).is_err());
        pack.allele_classes[0].methylation = Some(bad);
        assert!(!pack.validate().errors.is_empty(), "pack methylation {bad}");
    }
}

fn somatic(sd: f64, components: u32, shift: f64) -> HaplotypeSpec {
    let mut s = spec(1);
    s.lengths.insert("cag".into(), 40);
    s.somatic = Some(Somatic {
        segment: "cag".into(),
        sd,
        components,
        shift,
        skew: 0.0,
        interruption_attenuation: 0.0,
    });
    s
}

#[test]
fn somatic_expands_into_mosaic_components() {
    let pack = htt();
    let s = somatic(3.0, 20, 2.0);
    let haps = resolve(&pack, &xx(), &[s.clone(), spec(2)], 5).expect("resolve");
    let c1: Vec<&Haplotype> = haps.iter().filter(|h| h.copy == 1).collect();
    assert_eq!(c1.len(), 20);
    assert_eq!(c1[19].name, "HD_HTT.c1.20");
    assert!((c1.iter().map(|h| h.fraction).sum::<f64>() - 1.0).abs() < 1e-9);
    assert!(c1.iter().all(|h| h.somatic == s.somatic));
    let lens: Vec<usize> = c1.iter().map(|h| h.segments[0].units.len()).collect();
    assert!(lens.iter().any(|&l| l != lens[0]), "a spread: {lens:?}");
    assert!(lens.iter().all(|&l| (25..=57).contains(&l)), "{lens:?}");
    assert_eq!(
        resolve(&pack, &xx(), &[s, spec(2)], 5).expect("again"),
        haps
    );
    // The somatic stream is its own: copy 2 does not shift.
    let plain = resolve(&pack, &xx(), &[spec(1), spec(2)], 5).expect("plain");
    assert_eq!(haps[20], plain[1]);
}

#[test]
fn somatic_clamps_and_validates() {
    let pack = htt();
    let haps = resolve(&pack, &xx(), &[somatic(1.0, 5, -100.0)], 5).expect("clamp");
    assert!(haps[..5].iter().all(|h| h.segments[0].units.len() == 1));
    let mut no_base = somatic(1.0, 5, 0.0);
    no_base.lengths.clear();
    let mut chain = somatic(1.0, 5, 0.0);
    chain.chain.insert("cag".into(), vec!["CAG".into(); 40]);
    let mut not_repeat = somatic(1.0, 5, 0.0);
    not_repeat.lengths.insert("interruption".into(), 1);
    if let Some(so) = &mut not_repeat.somatic {
        so.segment = "interruption".into();
    }
    for bad in [
        no_base,
        chain,
        not_repeat,
        somatic(1.0, 0, 0.0),
        somatic(1.0, 1001, 0.0),
        somatic(-1.0, 5, 0.0),
        somatic(f64::NAN, 5, 0.0),
        somatic(1.0, 5, f64::INFINITY),
    ] {
        assert!(resolve(&pack, &xx(), &[bad], 5).is_err());
    }
}

#[test]
fn explicit_lengths_skip_classes_that_fix_the_segment() {
    // The CGG pack's hprc_* classes fix every block length: drawn freely, never under an explicit length.
    let pack = load(include_str!("../../../../packs/FXS_FMR1/pack.json"));
    let classes = |s: HaplotypeSpec| -> BTreeSet<String> {
        (0..40)
            .map(|seed| {
                resolve(&pack, &xx(), std::slice::from_ref(&s), seed).expect("resolve")[0]
                    .class
                    .clone()
            })
            .collect()
    };
    assert!(classes(spec(1)).iter().any(|c| c.starts_with("hprc_")));
    let mut s = spec(1);
    s.lengths.insert("body".into(), 200);
    assert_eq!(classes(s).into_iter().collect::<Vec<_>>(), ["default"]);
}
