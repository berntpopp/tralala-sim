//! Shipped packs validate exactly as the Python spec says; broken packs are rejected by name.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    reason = "test helpers; a failure should panic"
)]

use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use tralala_core::Error;
use tralala_core::pack::Pack;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn pack_text(id: &str) -> String {
    fs::read_to_string(root().join("packs").join(id).join("pack.json")).unwrap()
}

#[test]
fn muc1_pack_matches_python_validator() {
    let (pack, report) = Pack::from_json(&pack_text("ADTKD_MUC1")).unwrap();
    assert_eq!(pack.id, "ADTKD_MUC1");
    assert_eq!(report.errors, Vec::<String>::new());
    let mut expected: Vec<String> = ["5C", "K", "M", "O", "S", "W", "aH", "bJ"]
        .iter()
        .map(|u| {
            format!(
                "unit '{u}' is unreachable by any chain (only placeable via explicit structure)"
            )
        })
        .collect();
    for v in ["insA_pos54", "insG_pos54"] {
        expected.push(format!(
            "variant {v}: no allowed unit is reachable; random placement impossible"
        ));
    }
    assert_eq!(report.warnings, expected);
}

#[test]
fn htt_pack_is_clean() {
    let (_, report) = Pack::from_json(&pack_text("HD_HTT")).unwrap();
    assert_eq!(report, tralala_core::pack::Report::default());
}

/// Break the HTT pack with `edit`, then expect an `InvalidPack` error containing `needle`.
fn rejects(edit: impl FnOnce(&mut Value), needle: &str) {
    let mut v: Value = serde_json::from_str(&pack_text("HD_HTT")).unwrap();
    edit(&mut v);
    match Pack::from_json(&v.to_string()) {
        Err(Error::InvalidPack { id, problems }) => {
            assert_eq!(id, v["id"].as_str().unwrap());
            assert!(
                problems.iter().any(|p| p.contains(needle)),
                "{needle:?} not in {problems:?}"
            );
        }
        other => panic!("expected InvalidPack containing {needle:?}, got {other:?}"),
    }
}

#[test]
fn unknown_chain_state() {
    rejects(
        |v| v["segments"][0]["chain"]["transitions"]["CAG"]["XYZ"] = json!(1.0),
        "segment cag: state 'XYZ' has no unit sequence",
    );
}

#[test]
fn zero_unit_length() {
    rejects(
        |v| v["segments"][0]["length"] = json!({"kind": "uniform", "min": 0, "max": 26}),
        "segment cag: length model allows 0 units",
    );
}

#[test]
fn dead_end_end_states() {
    rejects(
        |v| v["segments"][0]["chain"]["end_states"] = json!(["CCG"]),
        "segment cag: no chain of length",
    );
}

#[test]
fn class_bands_parse_and_are_checked() {
    let (pack, _) = Pack::from_json(&pack_text("SCA1_ATXN1")).unwrap();
    let pure = pack.allele_classes.iter().find(|c| c.id == "pure").unwrap();
    let bands: Vec<_> = pure
        .bands
        .iter()
        .map(|b| (b.label.as_str(), b.min, b.max))
        .collect();
    assert_eq!(
        bands,
        [
            ("normal", 1, Some(35)), // floored at the fewest countable units (2026-11-15)
            ("intermediate", 36, Some(38)),
            ("pathogenic", 39, None)
        ]
    );
    rejects(
        |v| {
            v["allele_classes"][0]["bands"] = json!([
                {"label": "normal", "min": 6, "max": 30},
                {"label": "pathogenic", "min": 30, "max": null}
            ]);
        },
        "allele_classes/0/bands/1: min 30 not above the previous band's max 30",
    );
    rejects(
        |v| v["decoy_sequences"] = json!(["ACGN"]),
        "decoy_sequences/0: non-ACGT",
    );
}

#[test]
fn missing_ranges_provenance() {
    rejects(
        |v| {
            v["provenance"].as_object_mut().unwrap().remove("/ranges");
        },
        "provenance: section /ranges has no provenance entry",
    );
}

#[test]
fn risk_zygosity_rule_parses_and_rejects_unknown() {
    let mut v: Value = serde_json::from_str(&pack_text("GDPAG_GLS")).unwrap();
    v["ranges"]["risk_zygosity_rule"] = json!("monoallelic");
    assert!(Pack::from_json(&v.to_string()).is_ok());
    v["ranges"]["risk_zygosity_rule"] = json!("dominant");
    match Pack::from_json(&v.to_string()) {
        Err(Error::Json(e)) => assert!(e.to_string().contains("unknown variant `dominant`"), "{e}"),
        other => panic!("expected a JSON error, got {other:?}"),
    }
}

#[test]
fn bad_build_interval() {
    rejects(
        |v| v["builds"]["hg38"]["start0"] = v["builds"]["hg38"]["end"].clone(),
        "builds.hg38: start0 >= end",
    );
}

#[test]
fn clinvar_records_are_pathogenic_unique_and_sourced() {
    rejects(
        |v| v["clinvar"][0]["classification"] = json!("Benign"),
        "clinvar/0: classification \"Benign\" is not pathogenic / likely pathogenic",
    );
    rejects(
        |v| v["clinvar"][1]["variation_id"] = v["clinvar"][0]["variation_id"].clone(),
        "clinvar/1: variation_id",
    );
    rejects(
        |v| {
            v["provenance"].as_object_mut().unwrap().remove("/clinvar");
        },
        "provenance: section /clinvar has no provenance entry",
    );
}

#[test]
fn bad_paralog_interval() {
    rejects(
        |v| {
            v["paralogs"] = json!([{"build": "hg38", "chrom": "chr4", "start0": 5, "end": 5}]);
            v["provenance"]["/paralogs"] = json!([{"source": "test"}]);
        },
        "paralogs/0: start0 >= end",
    );
}

#[test]
fn every_build_reverse() {
    rejects(
        |v| {
            for b in v["builds"].as_object_mut().unwrap().values_mut() {
                b["reverse"] = json!(true);
            }
        },
        "builds: every build is reverse",
    );
}

#[test]
fn non_acgt_unit() {
    rejects(
        |v| v["units"]["CAG"] = json!("CAX"),
        "units/CAG: non-ACGT character 'X'",
    );
}

#[test]
fn dangling_provenance_pointer() {
    rejects(
        |v| v["provenance"]["/segments/9"] = json!([{"source": "test"}]),
        "provenance key /segments/9 points at nothing",
    );
}

/// One negative case per schema string `pattern` ported to `Pack::validate`.
#[test]
fn schema_patterns() {
    type Breaker = fn(&mut Value);
    let cases: [(Breaker, &str); 13] = [
        (|v| v["id"] = json!("_HTT"), "id: \"_HTT\" does not match"),
        (
            |v| v["version"] = json!("0.1"),
            "version: \"0.1\" does not match",
        ),
        // ECMA `$` is strict; Python's `re` `$` would accept a trailing newline here.
        (|v| v["version"] = json!("0.1.0\n"), "version: \"0.1.0\\n\""),
        // The schema says `[0-9]`, so Python rejects these Arabic-Indic digits too.
        (|v| v["version"] = json!("٠.١.٠"), "version: \"٠.١.٠\""),
        (
            |v| v["identity"]["hgnc_id"] = json!("4851"),
            "identity/hgnc_id: \"4851\"",
        ),
        (
            |v| v["diseases"][0]["mondo"] = json!("MONDO:773"),
            "diseases/0/mondo",
        ),
        (
            |v| v["diseases"][0]["omim"] = json!("14310"),
            "diseases/0/omim",
        ),
        (
            |v| v["builds"]["hg 38"] = v["builds"]["hg38"].clone(),
            "builds (key): \"hg 38\"",
        ),
        (
            |v| v["modules"] = json!({"m": {"module": "Assay/1", "params": {}}}),
            "modules/m/module: \"Assay/1\"",
        ),
        (
            |v| v["modules"] = json!({"m": {"module": "assay/v1", "params": {}}}),
            "modules/m/module: \"assay/v1\"",
        ),
        (
            |v| v["provenance"]["units"] = json!([{"source": "test"}]),
            "provenance (key): \"units\"",
        ),
        (
            |v| {
                v["segments"][0]["length"] =
                    json!({"kind": "empirical", "pmf": {"+5": 1, "10": 1}});
            },
            "segments/0/length/pmf (key): \"+5\"",
        ),
        (
            |v| v["segments"][0]["length"] = json!({"kind": "empirical", "pmf": {"": 1}}),
            "segments/0/length/pmf (key): \"\"",
        ),
    ];
    for (edit, needle) in cases {
        rejects(edit, needle);
    }
}

/// An empirical length may carry the source mass its pmf cut away; all three fractions lie in [0, 1].
#[test]
fn empirical_cut_mass() {
    use tralala_core::pack::{LengthModel, Segment};
    let mut v: Value = serde_json::from_str(&pack_text("HD_HTT")).unwrap();
    let len = json!({"kind": "empirical", "pmf": {"17": 0.5, "19": 0.5}, "below_band_mass": 0.3,
                     "above_band_mass": 0.001_623, "dropped_mass": 0.0});
    v["segments"][0]["length"] = len.clone();
    let (pack, report) = Pack::from_json(&v.to_string()).unwrap();
    assert_eq!(report.errors, Vec::<String>::new());
    let Segment::Repeat { length, .. } = &pack.segments[0] else {
        panic!("segment 0 is a repeat")
    };
    let LengthModel::Empirical {
        below_band_mass,
        above_band_mass,
        dropped_mass,
        ..
    } = length
    else {
        panic!("empirical length")
    };
    assert_eq!(
        (*below_band_mass, *above_band_mass, *dropped_mass),
        (Some(0.3), Some(0.001_623), Some(0.0))
    );
    assert_eq!(serde_json::to_value(length).unwrap(), len);
    for (field, bad) in [
        ("below_band_mass", -0.2),
        ("above_band_mass", 1.5),
        ("dropped_mass", -0.1),
    ] {
        let mut l = len.clone();
        l[field] = json!(bad);
        rejects(
            move |v| v["segments"][0]["length"] = l,
            &format!("segments/0/length/{field}: {bad} not in [0, 1]"),
        );
    }
    // The artefact flag rides on above_band_mass and round-trips.
    let mut l = len.clone();
    l["above_band_artefact"] = json!(true);
    v["segments"][0]["length"] = l;
    let (pack, report) = Pack::from_json(&v.to_string()).unwrap();
    assert_eq!(report.errors, Vec::<String>::new());
    let Segment::Repeat { length, .. } = &pack.segments[0] else {
        panic!("segment 0 is a repeat")
    };
    assert!(matches!(
        length,
        LengthModel::Empirical {
            above_band_artefact: Some(true),
            ..
        }
    ));
    let mut l = json!({"kind": "empirical", "pmf": {"17": 1.0}, "above_band_artefact": true});
    l["pmf"] = json!({"17": 1.0});
    rejects(
        move |v| v["segments"][0]["length"] = l,
        "segments/0/length: above_band_artefact needs above_band_mass",
    );
}

/// Module ids and params are checked at load.
#[test]
fn module_params() {
    let muc1: Value = serde_json::from_str(&pack_text("ADTKD_MUC1")).unwrap();
    let mut v: Value = serde_json::from_str(&pack_text("HD_HTT")).unwrap();
    v["modules"] = muc1["modules"].clone();
    v["provenance"]["/modules"] = json!([{"source": "test"}]);
    Pack::from_json(&v.to_string()).unwrap();
    let with = |m: Value| {
        move |v: &mut Value| {
            v["modules"] = json!({"m": m});
            v["provenance"]["/modules"] = json!([{"source": "test"}]);
        }
    };
    rejects(
        with(json!({"module": "assay-x/12", "params": {}})),
        "modules/m: unknown module \"assay-x/12\"",
    );
    let mut orf = muc1["modules"]["protein"].clone();
    orf["params"]["identity_threshold"] = json!(1.5);
    rejects(with(orf.clone()), "modules/m: identity_threshold");
    orf["params"]["extra"] = json!(1);
    rejects(with(orf), "unknown field `extra`");
    let mut snap = muc1["modules"]["snapshot"].clone();
    snap["params"]["dupC"]["snapshot"]["primary_primer"] = json!("nope");
    rejects(
        with(snap.clone()),
        "modules/m: dupC: snapshot/primary_primer",
    );
    snap["params"]["dupC"]["pcr"]["forward_primer"] = json!("ACGX");
    rejects(with(snap), "pcr/forward_primer");
    rejects(
        with(json!({"module": "pcr-digest-snapshot/0", "params": {}})),
        "no assays",
    );
}

/// No locus names in core code; tests (after the first `#[cfg(test)]`) may use them.
#[test]
fn no_locus_names_in_core_src() {
    const GENES: [&str; 6] = ["MUC1", "HTT", "FMR1", "RFC1", "CEL", "PLIN4"];
    let mut todo = vec![Path::new(env!("CARGO_MANIFEST_DIR")).join("src")];
    let mut files = Vec::new();
    while let Some(dir) = todo.pop() {
        for entry in fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                todo.push(path);
            } else if path.extension().is_some_and(|e| e == "rs") {
                files.push(path);
            }
        }
    }
    assert!(files.len() > 10, "walked too few files: {files:?}");
    let mut hits = Vec::new();
    for path in files {
        let text = fs::read_to_string(&path).unwrap();
        let code = text.split("#[cfg(test)]").next().unwrap_or_default();
        let words = code.split(|c: char| !(c.is_ascii_alphanumeric() || c == '_'));
        hits.extend(
            words
                .filter(|w| GENES.contains(w))
                .map(|w| format!("{}: {w}", path.display())),
        );
    }
    assert!(hits.is_empty(), "locus names in core code: {hits:?}");
}

#[test]
fn amplicon_pcr_bias_is_checked() {
    let amp = |pcr: Value| {
        move |v: &mut Value| {
            v["assays"] = json!({"amplicon": [{"name": "a", "forward_primer": "ACGT", "reverse_primer": "ACGT",
                                                "pcr_bias": pcr}]});
        }
    };
    rejects(
        amp(json!({"e_max": 1.5, "alpha": 0.001, "cycles": 25})),
        "assays/amplicon/0/pcr_bias: pcr: need e_max in [0, 1]",
    );
    rejects(
        amp(json!({"e_max": 0.9, "alpha": -1.0, "cycles": 25})),
        "assays/amplicon/0/pcr_bias",
    );
}
