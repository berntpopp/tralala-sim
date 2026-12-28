use super::*;
use crate::pack::Weights;

fn chain(end: &[&str]) -> Chain {
    // A -> A | B, B -> B; ends as given.
    let w = |ks: &[&str]| {
        ks.iter()
            .map(|k| ((*k).to_string(), 1.0))
            .collect::<Weights>()
    };
    Chain {
        start: w(&["A"]),
        transitions: [
            ("A".to_string(), w(&["A", "B"])),
            ("B".to_string(), w(&["B"])),
        ]
        .into(),
        end_states: end.iter().map(|s| (*s).to_string()).collect(),
    }
}

#[test]
fn every_allowed_length_must_end() {
    assert_eq!(unendable(&chain(&[]), &[(1, 1)]), None);
    assert_eq!(unendable(&chain(&["B"]), &[(2, 2)]), None);
    assert_eq!(unendable(&chain(&["B"]), &[(1, 1)]), Some(1));
    assert_eq!(unendable(&chain(&["B"]), &[(2, u32::MAX)]), None);
    // C is never reachable; the cycle check must stop long before u32::MAX.
    assert_eq!(unendable(&chain(&["C"]), &[(1, u32::MAX)]), Some(1));
    // A <-> B from A ends in B only at even lengths.
    let mut alt = chain(&["B"]);
    alt.transitions = [("A", "B"), ("B", "A")]
        .map(|(f, t)| (f.to_string(), [(t.to_string(), 1.0)].into()))
        .into();
    assert_eq!(unendable(&alt, &[(2, 10)]), Some(3));
    assert_eq!(unendable(&alt, &[(2, 2), (8, 8), (1000, 1000)]), None);
    assert_eq!(unendable(&alt, &[(2, 2), (1001, 1001)]), Some(1001));
    assert_eq!(unendable(&alt, &[(1000, u32::MAX)]), Some(1001));
}

#[test]
fn reachable_follows_transitions() {
    let r = reachable(&chain(&[]));
    assert_eq!(r.into_iter().collect::<Vec<_>>(), ["A", "B"]);
}

#[test]
fn dna_weight_and_edit_checks() {
    let mut r = Report::default();
    dna("p", "ACGT", false, &mut r);
    dna("p", "", true, &mut r);
    weight("w", 0.0, true, &mut r);
    check_edit_bounds(
        "v",
        "u",
        3,
        &[Edit {
            start: 4,
            del_len: 0,
            ins: "A".into(),
        }],
        &mut r,
    );
    assert!(r.errors.is_empty(), "{:?}", r.errors);
    dna("p", "", false, &mut r);
    dna("p", "ACGN", false, &mut r);
    weight("w", 0.0, false, &mut r);
    weight("w", f64::NAN, true, &mut r);
    check_edit_bounds(
        "v",
        "u",
        3,
        &[Edit {
            start: 3,
            del_len: 2,
            ins: String::new(),
        }],
        &mut r,
    );
    assert_eq!(r.errors.len(), 5, "{:?}", r.errors);
}

#[test]
fn fixed_unit_bp_must_divide_the_sequence() {
    let fixed = |unit_bp| Segment::Fixed {
        id: "f".into(),
        sequence: "CAGCAA".into(),
        unit_bp,
    };
    let mut r = Report::default();
    check_segment("s", &fixed(None), &mut r);
    check_segment("s", &fixed(Some(3)), &mut r);
    assert!(r.errors.is_empty(), "{:?}", r.errors);
    check_segment("s", &fixed(Some(4)), &mut r);
    check_segment("s", &fixed(Some(0)), &mut r);
    assert_eq!(r.errors.len(), 2, "{:?}", r.errors);
}

#[test]
fn resolve_walks_arrays_and_objects() {
    let t = serde_json::json!({"a": [{"b": 1}], "n": null});
    assert!(resolve(&t, "/a/0/b").is_some());
    assert!(resolve(&t, "/a/1").is_none());
    assert!(resolve(&t, "/n").is_none());
    assert!(resolve(&t, "/x").is_none());
}

fn minimal_pack(seg_json: &str, modules_json: &str) -> Pack {
    let json = format!(
        r#"{{"schema":"tralala-locus-pack/1","id":"T_VAL","version":"1.0.0","licence":"MIT",
        "attribution":["a"],"identity":{{"gene":"G","strand":"+"}},
        "chrom_class":"autosome","count_convention":"x","unit_orientation":"reference",
        "builds":{{"b":{{"chrom":"c","start0":10,"end":20,"reference_allele":{{}}}}}},
        "units":{{"A":"CAG"}},"segments":[{seg_json}],"modules":{modules_json},
        "provenance":{{"/identity":[{{"source":"s"}}],"/builds":[{{"source":"s"}}],
        "/units":[{{"source":"s"}}],"/segments":[{{"source":"s"}}]}}}}"#
    );
    serde_json::from_str(&json).expect("pack json")
}

#[test]
fn modules_keys_reject_traversal_and_empty() {
    let seg = r#"{"id":"r","kind":"fixed","sequence":"CAG"}"#;
    let mod_val = r#"{"module":"orf-motif-score/0","params":{"consensus_motif":"AAA","identity_threshold":0.5,"expected_repeat_count":1,"key_residues":["A"],"weights":{"repeat":0.5,"composition":0.5},"toxic_cutoff":0.5,"min_orf_aa":1}}"#;
    for bad in ["../../pwned", "/tmp/x", ""] {
        let p = minimal_pack(seg, &format!(r#"{{"{bad}":{mod_val}}}"#));
        let errs = p.validate().errors;
        assert!(
            errs.iter().any(|e| e.contains("modules (key)")),
            "{bad:?}: {errs:?}"
        );
    }
    let ok = minimal_pack(seg, &format!(r#"{{"orf_score-1.0":{mod_val}}}"#));
    assert!(
        !ok.validate()
            .errors
            .iter()
            .any(|e| e.contains("modules (key)"))
    );
}

#[test]
fn empty_chain_start_transition_row_and_choice_rejected() {
    let empty_start = r#"{"id":"r","kind":"repeat","length":{"kind":"uniform","min":2,"max":5},"chain":{"start":{},"transitions":{},"end_states":[]}}"#;
    assert!(
        !minimal_pack(empty_start, "{}").validate().errors.is_empty(),
        "empty chain.start"
    );
    let empty_row = r#"{"id":"r","kind":"repeat","length":{"kind":"uniform","min":2,"max":5},"chain":{"start":{"A":1.0},"transitions":{"A":{}},"end_states":[]}}"#;
    let errs = minimal_pack(empty_row, "{}").validate().errors;
    assert!(!errs.is_empty(), "empty transition row");
    assert_eq!(
        unendable(
            &Chain {
                start: [("A".to_string(), 1.0)].into(),
                transitions: [("A".to_string(), Weights::new())].into(),
                end_states: vec![],
            },
            &[(2, 5)]
        ),
        Some(2)
    );
    let empty_choice = r#"{"id":"c","kind":"choice","options":[]}"#;
    assert!(
        !minimal_pack(empty_choice, "{}")
            .validate()
            .errors
            .is_empty(),
        "empty choice options"
    );
}
