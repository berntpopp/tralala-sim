//! Parity against MucOneUp (commit e85ccdf), via fixtures written by
//! `fixtures/parity/generate.py` (see `fixtures/parity/README.md`).

#![allow(
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "integration test: a failed expect is the assertion"
)]

use std::collections::BTreeMap;

use tralala_core::allele::{RefSlices, apply_edits, assemble};
use tralala_core::config::{HaplotypeSpec, Sample};
use tralala_core::library::pcr_counts;
use tralala_core::pack::{Pack, PcrParams};
use tralala_core::sample::resolve;

fn muc1() -> Pack {
    serde_json::from_str(include_str!("../../../packs/ADTKD_MUC1/pack.json")).expect("pack")
}

fn tsv(text: &str) -> Vec<Vec<&str>> {
    text.lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Intentional divergence from MucOneUp: the pack's unit L follows Wenzel 2018 Fig. 5 (A at 1-based
/// position 49); MucOneUp has G there. Returns MucOneUp's L, rebuilt from the pack's.
fn muconeup_unit(pack: &Pack, unit: &str) -> String {
    let mut seq = pack.units[unit].clone();
    if unit == "L" {
        assert_eq!(
            &seq[48..49],
            "A",
            "pack L follows Wenzel 2018 at position 49"
        );
        seq.replace_range(48..49, "G");
    }
    seq
}

#[test]
fn unit_l_diverges_from_muconeup_only_at_position_49() {
    let pack = muc1();
    let (ours, theirs) = (&pack.units["L"], muconeup_unit(&pack, "L"));
    let diff: Vec<usize> = (0..60)
        .filter(|&i| ours.as_bytes()[i] != theirs.as_bytes()[i])
        .collect();
    assert_eq!(diff, vec![48]);
    assert_eq!(
        ours,
        "GCCCACGGTGTCACCTCAGCCCCGGACACCAGGCCGGCCCCGGGCTCCACCGCCGCCCCA"
    );
}

/// G1: every catalogued variant on every allowed unit matches MucOneUp's mutated unit, applied to
/// MucOneUp's unit sequence (`muconeup_unit`), so the edit semantics are checked for L too.
#[test]
fn g1_variant_edits() {
    let pack = muc1();
    let rows = tsv(include_str!("../../../fixtures/parity/g1_variants.tsv"));
    let pairs: usize = pack.variants.values().map(|v| v.allowed_units.len()).sum();
    assert_eq!(
        rows.len(),
        pairs,
        "fixture covers every (variant, allowed unit) pair"
    );
    for r in rows {
        let (name, unit, expected) = (r[0], r[1], r[2]);
        let v = &pack.variants[name];
        assert!(
            v.allowed_units.iter().any(|u| u == unit),
            "{name} on {unit} not allowed in pack"
        );
        let got = apply_edits(&muconeup_unit(&pack, unit), &v.edits).expect("edit applies");
        assert_eq!(got, expected, "{name} on {unit}");
    }
}

/// G8: fixed chains assemble to MucOneUp's `simulate_from_chains` sequence. Only the units are
/// compared: MucOneUp's 10 kb flanks are stripped by the generator, and tralala assembles with
/// empty flanks, so the test needs no reference FASTA.
#[test]
fn g8_fixed_chains() {
    let pack = muc1();
    let fixtures: serde_json::Value =
        serde_json::from_str(include_str!("../../../fixtures/parity/g8_chains.json"))
            .expect("json");
    let sample = Sample {
        build: "hg38".into(),
        sex: "XX".into(),
        name: None,
    };
    for f in fixtures.as_array().expect("array") {
        let chain: Vec<String> = f["chain"]
            .as_array()
            .expect("chain")
            .iter()
            .map(|s| s.as_str().expect("str").to_owned())
            .collect();
        let spec = HaplotypeSpec {
            copy: 1,
            class: None,
            lengths: BTreeMap::new(),
            chain: BTreeMap::from([("vntr".to_owned(), chain)]),
            variants: Vec::new(),
            fraction: 1.0,
            methylation: None,
            somatic: None,
        };
        let haps = resolve(&pack, &sample, &[spec], 7).expect("resolve");
        let asm = assemble(&pack, &haps[0], "hg38", &RefSlices::default()).expect("assemble");
        // tralala assembles minus-strand MUC1 in reference orientation; MucOneUp in gene orientation.
        let gene = revcomp(&asm.sequence);
        assert_eq!(
            String::from_utf8(gene).expect("ascii"),
            f["core"].as_str().expect("core")
        );
    }
}

/// G9: the deterministic PCR split equals MucOneUp's for two alleles (largest remainder and
/// Python `round` agree except on exact .5 ties, which are checked separately).
#[test]
fn g9_pcr_split() {
    let rows = tsv(include_str!("../../../fixtures/parity/g9_pcr.tsv"));
    assert_ne!(rows.len(), 0, "no fixture rows");
    for r in rows {
        let num = |i: usize| r[i].parse::<f64>().expect("number");
        let int = |i: usize| r[i].parse::<u64>().expect("integer");
        let params = PcrParams {
            e_max: num(1),
            alpha: num(2),
            cycles: u32::try_from(int(3)).expect("cycles"),
        };
        let (total, l1, l2) = (int(4), int(5), int(6));
        let lens = [
            usize::try_from(l1).expect("len"),
            usize::try_from(l2).expect("len"),
        ];
        let got = pcr_counts(&lens, &[0.5, 0.5], total, &params);
        assert_eq!(got.iter().sum::<u64>(), total, "total preserved");
        let mirror = pcr_counts(&[lens[1], lens[0]], &[0.5, 0.5], total, &params);
        let equal_weights = l1 == l2 || params.alpha == 0.0;
        if equal_weights && total % 2 == 1 {
            // Exact .5 tie: Python rounds half to even (n1 = 50 of 101), tralala gives the
            // extra read to the lower index. Both are valid; only the split shape is checked.
            assert_eq!(got[0].abs_diff(got[1]), 1, "{r:?}");
            continue;
        }
        assert_eq!(got, vec![int(7), int(8)], "{r:?}");
        assert_eq!(mirror, vec![got[1], got[0]], "mirror symmetry");
    }
}

/// MucOneUp's slope definition (`test_pcr_bias.py::_slope_per_unit`):
/// `ln(n_long / n_short) / ((long_bp − short_bp) / 60)` at a total of 10⁶ reads.
#[test]
fn g9_madritsch_slope() {
    let p = PcrParams {
        e_max: 0.95,
        alpha: 9.27e-5,
        cycles: 25,
    };
    for (short, long) in [(2000usize, 3000usize), (2700, 4700), (4000, 6000)] {
        let c = pcr_counts(&[short, long], &[0.5, 0.5], 1_000_000, &p);
        let units = f64::from(u32::try_from(long - short).expect("bp")) / 60.0;
        #[expect(clippy::cast_precision_loss, reason = "read counts below 2^53")]
        let slope = (c[1] as f64 / c[0] as f64).ln() / units;
        assert!(
            (slope + 0.056).abs() <= 0.006,
            "{short}-{long}: slope {slope}"
        );
    }
    assert_eq!(
        pcr_counts(&[3000, 3000], &[0.5, 0.5], 1000, &p),
        vec![500, 500]
    );
}
