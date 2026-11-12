//! Region packs: `reference` segment validation, on the synthetic `fixtures/toy/toy_region.pack.json`.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    reason = "integration test: a failed unwrap is the assertion"
)]

use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use tralala_core::Error;
use tralala_core::pack::Pack;

fn region() -> Value {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/toy/toy_region.pack.json");
    serde_json::from_str(&fs::read_to_string(p).unwrap()).unwrap()
}

/// Break the region pack with `edit`, then expect an `InvalidPack` error containing `needle`.
fn rejects(edit: impl FnOnce(&mut Value), needle: &str) {
    let mut v = region();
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
fn region_fixture_is_clean() {
    let (_, report) = Pack::from_json(&region().to_string()).unwrap();
    assert_eq!(report.errors, Vec::<String>::new());
}

#[test]
fn every_build_needs_an_interval() {
    rejects(
        |v| v["segments"][2]["builds"] = json!({}),
        "segment gap: no interval for build toy",
    );
    rejects(
        |v| v["segments"][2]["builds"]["hg38"] = json!({"start0": 1, "end": 2}),
        "segment gap: interval for unknown build hg38",
    );
}

#[test]
fn interval_is_non_empty_and_inside_the_locus() {
    let outside = "segment gap: builds.toy [2030, 2061) is empty or outside";
    rejects(
        |v| v["segments"][2]["builds"]["toy"]["end"] = json!(2061),
        outside,
    );
    let empty = "segment gap: builds.toy [2030, 2030) is empty or outside";
    rejects(
        |v| v["segments"][2]["builds"]["toy"]["end"] = json!(2030),
        empty,
    );
    let before = "segment lead: builds.toy [1799, 2000) is empty or outside";
    rejects(
        |v| v["segments"][0]["builds"]["toy"]["start0"] = json!(1799),
        before,
    );
}

#[test]
fn patches_stay_out_of_reference_segments() {
    rejects(
        |v| {
            v["builds"]["toy"]["patches"] =
                json!([{"start0": 2032, "end": 2033, "sequence": "A", "reason": "test"}]);
        },
        "builds.toy: patch [2032, 2033) overlaps a reference segment",
    );
}

#[test]
fn intervals_follow_reference_order_without_overlap() {
    let msg = "builds.toy: reference segments overlap or are not in reference order";
    rejects(
        |v| v["segments"][0]["builds"]["toy"]["end"] = json!(2031),
        msg,
    );
    // A gene-minus pack lists segments in gene order, so the plus-ordered spans are backwards.
    rejects(
        |v| {
            v["unit_orientation"] = json!("gene");
            v["identity"]["strand"] = json!("-");
        },
        msg,
    );
    // ... and listed in gene order they are fine.
    let mut v = region();
    v["unit_orientation"] = json!("gene");
    v["identity"]["strand"] = json!("-");
    v["segments"].as_array_mut().unwrap().reverse();
    Pack::from_json(&v.to_string()).unwrap();
}

#[test]
fn reference_segments_have_no_units() {
    rejects(
        |v| v["ranges"]["counted_segments"] = json!(["aag", "gap"]),
        "ranges.counted_segments: gap is a reference segment",
    );
    // An allele class may replace a reference segment (fixtures/toy/toy_struct.pack.json covers
    // class reference segments).
    let mut v = region();
    v["allele_classes"] = json!([{"id": "x", "weight": 1.0,
        "segments": [{"id": "gap", "kind": "fixed", "sequence": "GTACGT"}]}]);
    v["provenance"]["/allele_classes"] = json!([{"source": "test"}]);
    Pack::from_json(&v.to_string()).unwrap();
}

#[test]
fn reference_segment_needs_builds_and_no_extra_keys() {
    let mut v = region();
    v["segments"][2]["sequence"] = json!("GTACGT");
    assert!(matches!(
        Pack::from_json(&v.to_string()),
        Err(Error::Json(_))
    ));
}
