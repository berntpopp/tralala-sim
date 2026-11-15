//! G15/G16: assay modules against MucOneUp (commit e85ccdf), via `fixtures/parity/g15_orf.json`
//! and `g16_snapshot.json` written by `fixtures/parity/generate.py`.

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::BTreeMap;

use serde_json::{Value, json};
use tralala_core::allele::{MapKind, RefSlices, assemble};
use tralala_core::assay::{Assay, Output, Target, orf, snapshot};
use tralala_core::config::{HaplotypeSpec, Sample, VariantPlacement};
use tralala_core::pack::Pack;
use tralala_core::sample::resolve;

fn muc1() -> Pack {
    Pack::from_json(include_str!("../../../packs/ADTKD_MUC1/pack.json"))
        .expect("pack")
        .0
}

fn json(text: &str) -> Value {
    serde_json::from_str(text).expect("json")
}

fn revcomp(s: &str) -> Vec<u8> {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn close(a: f64, b: &Value) -> bool {
    (a - b.as_f64().expect("number")).abs() <= 1e-12
}

/// The fixture haplotypes, assembled by tralala (reference orientation, MucOneUp's flanks).
fn targets(pack: &Pack, g15: &Value) -> Vec<(String, Target)> {
    let (left, right) = (
        g15["left"].as_str().unwrap(),
        g15["right"].as_str().unwrap(),
    );
    let (flank5, flank3) = (revcomp(right), revcomp(left));
    let sample = Sample {
        build: "hg38".into(),
        sex: "XX".into(),
        name: None,
    };
    let mut out = Vec::new();
    for h in g15["haplotypes"].as_array().unwrap() {
        let chain: Vec<String> = serde_json::from_value(h["chain"].clone()).unwrap();
        let variants = h["dupC"]
            .as_u64()
            .map(|u| VariantPlacement {
                name: "dupC".into(),
                unit: Some(u32::try_from(u).unwrap()),
            })
            .into_iter()
            .collect();
        let spec = HaplotypeSpec {
            copy: 1,
            class: None,
            lengths: BTreeMap::new(),
            chain: BTreeMap::from([("vntr".to_owned(), chain)]),
            variants,
            fraction: 1.0,
            methylation: None,
            somatic: None,
            flank_deletion: None,
        };
        let haps = resolve(pack, &sample, &[spec], 7).expect("resolve");
        let refs = RefSlices {
            flank5: &flank5,
            body: &[],
            flank3: &flank3,
        };
        let asm = assemble(pack, &haps[0], "hg38", &refs).expect("assemble");
        let units = asm
            .map
            .iter()
            .filter(|r| matches!(r.kind, MapKind::Unit { .. }));
        let span = (
            units.clone().map(|r| r.hap_start).min().unwrap(),
            units.map(|r| r.hap_end).max().unwrap(),
        );
        let span = (
            usize::try_from(span.0).unwrap(),
            usize::try_from(span.1).unwrap(),
        );
        let t = Target::new(pack, "hg38", &asm.sequence, span).expect("target");
        assert!(t.flipped, "minus-strand gene on hg38");
        assert!(t.seq.starts_with(left.as_bytes()) && t.seq.ends_with(right.as_bytes()));
        assert_eq!(t.repeat.0, left.len());
        out.push((h["name"].as_str().unwrap().to_owned(), t));
    }
    out
}

fn module(pack: &Pack, key: &str) -> Assay {
    Assay::parse(&pack.modules[key]).expect("module")
}

fn uint(v: &Value) -> usize {
    usize::try_from(v.as_u64().expect("integer")).expect("usize")
}

fn check(m: &orf::Metrics, want: &Value) {
    assert_eq!(m.repeat_count, uint(&want["repeat_count"]), "{want}");
    assert!(
        close(m.avg_repeat_identity, &want["avg_repeat_identity"]),
        "{m:?} {want}"
    );
    assert!(close(m.repeat_score, &want["repeat_score"]), "{m:?} {want}");
    assert!(
        close(m.composition_similarity, &want["composition_similarity"]),
        "{m:?} {want}"
    );
    assert!(
        close(m.overall_score, &want["overall_score"]),
        "{m:?} {want}"
    );
    assert_eq!(m.toxic, close(1.0, &want["toxic_flag"]), "{m:?} {want}");
}

/// G15: variable-region scores (`detect_toxic_protein_in_sequence`) and ORF calls (orfipy via
/// `find_orfs_in_memory`) equal MucOneUp's.
#[test]
fn g15_scores_and_orf_calls() {
    let Assay::OrfMotifScore(p) = module(&muc1(), "protein") else {
        panic!("protein is orf-motif-score")
    };
    let g15 = json(include_str!("../../../fixtures/parity/g15_orf.json"));
    for s in g15["scores"].as_array().unwrap() {
        check(&orf::score(s["region"].as_str().unwrap().as_bytes(), &p), s);
    }
    for r in g15["random"].as_array().unwrap() {
        let got = orf::orfs(r["seq"].as_str().unwrap().as_bytes(), uint(&r["min_aa"]));
        let mut want: Vec<(usize, usize)> = serde_json::from_value(r["orfs"].clone()).unwrap();
        want.sort_unstable();
        assert_eq!(got, want);
    }
}

/// G15: the ORF pipeline on tralala-assembled haplotypes equals `muconeup analyze orfs` for
/// every forward ORF overlapping the repeat.
#[test]
fn g15_orf_pipeline() {
    let pack = muc1();
    let g15 = json(include_str!("../../../fixtures/parity/g15_orf.json"));
    let mut toxic = BTreeMap::new();
    for (name, t) in targets(&pack, &g15) {
        let Output::Orf(res) = module(&pack, "protein").run(&t) else {
            panic!("orf output")
        };
        let overlaps = |o: &&Value| uint(&o["start"]) < t.repeat.1 && uint(&o["stop"]) > t.repeat.0;
        let mut want: Vec<&Value> = g15["orfs"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|o| o["haplotype"] == name.as_str() && o["strand"] == "+")
            .filter(overlaps)
            .collect();
        want.sort_by_key(|w| uint(&w["start"]));
        assert!(!want.is_empty(), "{name}");
        assert_eq!(res.orfs.len(), want.len(), "{name}");
        // Back to gene coordinates (hap_span is an involution).
        let mut got: Vec<_> = res
            .orfs
            .iter()
            .map(|o| (t.hap_span(o.hap_start, o.hap_end), o))
            .collect();
        got.sort_by_key(|g| g.0);
        for ((span, o), w) in got.into_iter().zip(&want) {
            assert_eq!(span, (uint(&w["start"]), uint(&w["stop"])), "{name}");
            check(&o.metrics, w);
        }
        toxic.insert(name, res.toxic);
    }
    let want = [
        ("a_dupC20", false),
        ("a_normal", false),
        ("b_dupC7", true),
        ("b_normal", false),
    ];
    assert_eq!(toxic, want.map(|(k, v)| (k.to_owned(), v)).into());
}

/// G16: recognition-site counts equal Biopython's `Restriction.MwoI.search`.
#[test]
fn g16_digest_sites() {
    let g16 = json(include_str!("../../../fixtures/parity/g16_snapshot.json"));
    for d in g16["digest"].as_array().unwrap() {
        let n = snapshot::site_count(d["seq"].as_str().unwrap().as_bytes(), b"GCNNNNNNNGC");
        assert_eq!(n, uint(&d["sites"]), "{d}");
    }
}

fn check_product(got: &snapshot::Product, want: &Value, t: &Target, rev_len: usize) {
    let (f, end) = t.hap_span(got.hap_start, got.hap_end);
    assert_eq!(
        (f, end - rev_len),
        (uint(&want["forward_pos"]), uint(&want["reverse_pos"]))
    );
    assert_eq!(got.length, uint(&want["length"]));
    assert_eq!(json!(got.kind), want["mutation_type"]);
    assert_eq!(got.sites, uint(&want["site_count"]));
    let ext = got.extension.as_ref();
    let next = ext.and_then(|e| e.next_base).map(String::from);
    assert_eq!(next.as_deref(), want["next_base"].as_str());
    let color = ext
        .and_then(|e| e.fluorophore.as_ref())
        .map(|f| f.color.as_str());
    assert_eq!(color, want["fluorophore"].as_str());
}

/// G16: PCR products, digest and extension equal MucOneUp's `SnapshotValidator`; dupC is
/// detected, normal is not.
#[test]
fn g16_pcr_digest_snapshot() {
    let pack = muc1();
    let g15 = json(include_str!("../../../fixtures/parity/g15_orf.json"));
    let g16 = json(include_str!("../../../fixtures/parity/g16_snapshot.json"));
    let Assay::PcrDigestSnapshot(p) = module(&pack, "snapshot") else {
        panic!("snapshot is pcr-digest-snapshot")
    };
    let rev_len = p["dupC"].pcr.reverse_primer.len();
    let haps = targets(&pack, &g15);
    for (want, (name, t)) in g16["haplotypes"].as_array().unwrap().iter().zip(&haps) {
        assert_eq!(want["haplotype"], name.as_str());
        let Output::Snapshot(res) = module(&pack, "snapshot").run(t) else {
            panic!("snapshot output")
        };
        let r = &res["dupC"];
        assert_eq!(
            r.detected,
            want["mutation_detected"].as_bool().unwrap(),
            "{name}"
        );
        assert_eq!(r.detected, name.contains("dupC"), "{name}");
        assert_eq!(r.survivors, uint(&want["survivors"]), "{name}");
        assert!(!r.truncated);
        let wp = want["products"].as_array().unwrap();
        assert_eq!(r.products.len(), wp.len(), "{name}");
        for (x, w) in r.products.iter().zip(wp) {
            check_product(x, w, t, rev_len);
        }
    }
}
