//! Structural alleles (issues #15, #16) on the synthetic `fixtures/toy/toy_struct.pack.json`:
//! `array` segments, class block duplication, and class `reference` segments (hybrid alleles).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    reason = "integration test: a failed unwrap is the assertion"
)]

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use tralala_core::Error;
use tralala_core::allele::{MapKind, RefSlices, assemble};
use tralala_core::config::{HaplotypeSpec, Sample, VariantPlacement};
use tralala_core::pack::Pack;
use tralala_core::sample::{resolve, wildtype_twin};

fn fixture() -> Value {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/toy/toy_struct.pack.json");
    serde_json::from_str(&fs::read_to_string(p).unwrap()).unwrap()
}

fn rejects(edit: impl FnOnce(&mut Value), needle: &str) {
    let mut v = fixture();
    edit(&mut v);
    match Pack::from_json(&v.to_string()) {
        Err(Error::InvalidPack { problems, .. }) => assert!(
            problems.iter().any(|p| p.contains(needle)),
            "{needle:?} not in {problems:?}"
        ),
        other => panic!("expected InvalidPack containing {needle:?}, got {other:?}"),
    }
}

#[test]
fn fixture_is_clean() {
    let (_, report) = Pack::from_json(&fixture().to_string()).unwrap();
    assert_eq!(report.errors, Vec::<String>::new());
    assert_eq!(report.warnings, Vec::<String>::new());
}

#[test]
fn array_units_must_exist() {
    rejects(
        |v| v["segments"][1]["units"] = json!([]),
        "segment arr: empty unit array",
    );
    rejects(
        |v| v["segments"][1]["units"][0] = json!("U9"),
        "segment arr: unit 'U9' has no unit sequence",
    );
}

#[test]
fn duplicate_needs_an_array_block_and_a_copy() {
    let dup = "allele_classes/0 (dup): duplicate";
    rejects(
        |v| v["allele_classes"][0]["duplicate"]["segment"] = json!("gap"),
        &format!("{dup}: segment gap is not an array segment"),
    );
    rejects(
        |v| v["allele_classes"][0]["duplicate"]["end"] = json!(6),
        &format!("{dup}: units 2..=6 outside 1..=5 of arr"),
    );
    rejects(
        |v| v["allele_classes"][0]["duplicate"]["start"] = json!(4),
        &format!("{dup}: units 4..=3 outside 1..=5 of arr"),
    );
    rejects(
        |v| v["allele_classes"][0]["duplicate"]["copies"] = json!(0),
        &format!("{dup}: copies must be in 1..=1000"),
    );
    rejects(
        |v| v["allele_classes"][0]["duplicate"]["copies"] = json!(1001),
        &format!("{dup}: copies must be in 1..=1000"),
    );
    // The hybrid class replaces arr with a reference interval, so it has no array to duplicate.
    rejects(
        |v| v["allele_classes"][1]["duplicate"] = v["allele_classes"][0]["duplicate"].clone(),
        "allele_classes/1 (hyb): duplicate: segment arr is not an array segment",
    );
}

#[test]
fn class_reference_segments_are_checked_like_base_ones() {
    fn at(v: &mut Value) -> &mut Value {
        &mut v["allele_classes"][1]["segments"][0]["builds"]["toy"]
    }
    rejects(
        |v| at(v)["end"] = json!(2061),
        "segment arr: builds.toy [2036, 2061) is empty or outside",
    );
    rejects(
        |v| v["allele_classes"][1]["segments"][0]["builds"] = json!({}),
        "segment arr: no interval for build toy",
    );
    rejects(
        |v| {
            v["builds"]["toy"]["patches"] =
                json!([{"start0": 2040, "end": 2041, "sequence": "A", "reason": "test"}]);
        },
        "builds.toy: patch [2040, 2041) overlaps a reference segment",
    );
    // Copying the base `gap` bases a second time would make a reference SNP target ambiguous.
    rejects(
        |v| at(v)["start0"] = json!(2030),
        "allele_classes/1 (hyb): builds.toy: reference segments overlap",
    );
    // Out of order is fine for a class (a paralog may lie downstream), and so is replacing a
    // base reference segment.
    let mut v = fixture();
    v["allele_classes"][1]["segments"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id": "gap", "kind": "fixed", "sequence": ""}));
    Pack::from_json(&v.to_string()).unwrap();
}

#[test]
fn class_ids_segment_ids_and_weights_are_checked() {
    let reserved = "allele_classes/1: id \"default\" is reserved or repeated";
    rejects(
        |v| v["allele_classes"][1]["id"] = json!("default"),
        reserved,
    );
    rejects(
        |v| v["allele_classes"][1]["id"] = json!("dup"),
        "allele_classes/1: id \"dup\" is reserved or repeated",
    );
    rejects(
        |v| {
            let s = v["allele_classes"][1]["segments"][0].clone();
            v["allele_classes"][1]["segments"]
                .as_array_mut()
                .unwrap()
                .push(s);
        },
        "allele_classes/1 (hyb): duplicate segment ids",
    );
    rejects(
        |v| {
            v["allele_classes"][0]["weight"] = json!(0.6);
            v["allele_classes"][1]["weight"] = json!(0.6);
        },
        "allele_classes: weights sum to",
    );
}

fn spec(class: &str, variants: Vec<VariantPlacement>) -> HaplotypeSpec {
    HaplotypeSpec {
        copy: 1,
        class: Some(class.into()),
        lengths: BTreeMap::new(),
        chain: BTreeMap::new(),
        variants,
        fraction: 1.0,
        methylation: None,
        somatic: None,
        flank_deletion: None,
    }
}

#[test]
fn duplication_is_structure_so_variants_and_the_twin_see_it() {
    let (pack, _) = Pack::from_json(&fixture().to_string()).unwrap();
    let sample = Sample {
        build: "toy".into(),
        sex: "XX".into(),
        name: None,
    };
    let v1 = |unit| VariantPlacement {
        name: "v1".into(),
        unit: Some(unit),
    };
    let haps = resolve(&pack, &sample, &[spec("dup", vec![v1(8)])], 1).unwrap();
    let arr = &haps[0].segments[1];
    let chain: Vec<&str> = arr.units.iter().map(|u| u.symbol.as_str()).collect();
    assert_eq!(
        chain,
        ["U1", "U2", "U3", "U2", "U3", "U2", "U3", "U4", "U5"]
    );
    // Index 8 is U4 after the duplication (it was 4 before).
    assert_eq!(arr.units[7].variant.as_deref(), Some("v1"));
    assert_eq!(arr.units[7].sequence, "TTTACCGGA");
    assert!(resolve(&pack, &sample, &[spec("dup", vec![v1(4)])], 1).is_err());
    let twin = wildtype_twin(&pack, &haps);
    let tchain: Vec<&str> = twin[0].segments[1]
        .units
        .iter()
        .map(|u| u.symbol.as_str())
        .collect();
    assert_eq!(tchain, chain);
    assert_eq!(twin[0].segments[1].units[7].sequence, "CTTACCGGA");
    // The map numbers units after the duplication, identically on the twin.
    let refs = RefSlices {
        flank5: b"",
        body: &[b'A'; 260],
        flank3: b"",
    };
    let a = assemble(&pack, &haps[0], "toy", &refs).unwrap();
    let t = assemble(&pack, &twin[0], "toy", &refs).unwrap();
    let units = |m: &[tralala_core::allele::MapRecord]| -> Vec<(u64, u32, String)> {
        m.iter()
            .filter_map(|r| match &r.kind {
                MapKind::Unit { index, symbol, .. } => Some((r.hap_start, *index, symbol.clone())),
                MapKind::Flank { .. } => None,
            })
            .collect()
    };
    assert_eq!(units(&a.map), units(&t.map));
    assert_eq!(units(&a.map).len(), 9);
}

#[test]
fn hybrid_class_copies_its_reference_interval() {
    let (pack, _) = Pack::from_json(&fixture().to_string()).unwrap();
    let sample = Sample {
        build: "toy".into(),
        sex: "XX".into(),
        name: None,
    };
    let haps = resolve(&pack, &sample, &[spec("hyb", Vec::new())], 1).unwrap();
    assert_eq!(haps[0].segments[1].units.len(), 0);
    let body: Vec<u8> = (0..260_u32).map(|i| b"ACGT"[(i % 4) as usize]).collect();
    let refs = RefSlices {
        flank5: b"",
        body: &body,
        flank3: b"",
    };
    let a = assemble(&pack, &haps[0], "toy", &refs).unwrap();
    // lead [1800, 2000), then arr copied from [2036, 2060), then gap [2030, 2036).
    let flanks: Vec<_> = a.map.iter().map(|r| r.kind.clone()).collect();
    assert_eq!(
        flanks,
        [1800, 2036, 2030].map(|ref_start0| MapKind::Flank { ref_start0 })
    );
    assert_eq!(&a.sequence[200..224], &body[236..260]);
    assert_eq!(&a.sequence[224..], &body[230..236]);
}
