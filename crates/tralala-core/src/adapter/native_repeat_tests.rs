//! Native adapter unit tests: `repeat_hp_min` and `repeat_indel_scale` (opt-in in-repeat indel rates).
use super::*;
use sha2::{Digest, Sha256};

fn def(extra: &str) -> AdapterDef {
    AdapterDef::from_toml(&format!(
        "id = \"n\"\nplatform = \"ont\"\nkind = \"native\"\nparams = {{ read_len = \"5000\", read_len_sd = \"1\"{extra} }}\n"
    ))
    .unwrap()
}

fn mk(extra: &str) -> NativeBasic {
    NativeBasic::from_def(&def(extra)).unwrap()
}

/// Deletions summed over `n` seeds.
fn dels(a: &NativeBasic, seq: &[u8], n: u64) -> usize {
    (0..n)
        .map(|s| seq.len() - a.with_errors(seq, &mut Stream::new(s, "rep")).len())
        .sum()
}

const COMMON: &str = ", error_rate = \"0.01\", ins_rate = \"0.005\", del_rate = \"0.01\", homopolymer_del_rate = \"0.02,0.05\", homopolymer_min = \"2\", homopolymer_ins_rate = \"0.001,0.002\", repeat_del_rate = \"0.003\", repeat_ins_rate = \"0.002\", repeat_slip_2 = \"0.1\", repeat_gain_2 = \"0.1\"";

fn seq() -> Vec<u8> {
    [
        b"ACGTTGCAAGT".as_slice(),
        &b"CA".repeat(14),
        b"TGACGATTAG",
        &b"AAAT".repeat(10),
        b"CCGGTTAA",
        &b"CAG".repeat(12),
        b"GATC",
    ]
    .concat()
}

#[test]
fn unset_params_keep_the_main_output() {
    // digest of 200 reads from the code before these params existed (bcea452); blessed by hand, not by TRALALA_BLESS
    let (a, s) = (mk(COMMON), seq());
    let mut h = Sha256::new();
    for k in 0..200 {
        h.update(a.with_errors(&s, &mut Stream::new(k, "id")));
        h.update(b"\n");
    }
    let got = h
        .finalize()
        .iter()
        .fold(String::new(), |s, b| s + &format!("{b:02x}"));
    assert_eq!(
        got,
        "b08f67d85f63f6c835fb1cfa68c70642a47873d83999b116386eebf335f6cb28"
    );
}

#[test]
fn neutral_values_are_byte_identical_to_unset() {
    // with homopolymer_min 3 a repeat_hp_min of 3 masks the same bases; base is the default scale
    let c = COMMON.replace("homopolymer_min = \"2\"", "homopolymer_min = \"3\"");
    let (base, s) = (mk(&c), seq());
    for extra in [
        ", repeat_hp_min = \"3\"",
        ", repeat_indel_scale = \"base\"",
        ", repeat_hp_min = \"3\", repeat_indel_scale = \"base\"",
    ] {
        let alt = mk(&format!("{c}{extra}"));
        for k in 0..50 {
            assert_eq!(
                base.with_errors(&s, &mut Stream::new(k, "id")),
                alt.with_errors(&s, &mut Stream::new(k, "id")),
                "{extra} seed {k}"
            );
        }
    }
}

#[test]
fn bad_values_and_missing_prerequisites_are_errors() {
    let hp = ", del_rate = \"0.01\", homopolymer_del_rate = \"0.05\"";
    let rep = ", repeat_del_rate = \"0.01\"";
    for (extra, msg) in [
        (
            format!("{hp}{rep}, repeat_hp_min = \"1\""),
            "repeat_hp_min must be >= 2",
        ),
        (
            format!("{hp}, repeat_hp_min = \"5\""),
            "repeat_hp_min needs",
        ),
        (
            format!(", del_rate = \"0.01\"{rep}, repeat_hp_min = \"5\""),
            "repeat_hp_min needs",
        ),
        (
            ", del_rate = \"0.01\", repeat_indel_scale = \"run\"".into(),
            "repeat_indel_scale needs",
        ),
        (
            format!(", del_rate = \"0.01\"{rep}, repeat_indel_scale = \"unit\""),
            "must be base or run",
        ),
    ] {
        let err = NativeBasic::from_def(&def(&extra)).unwrap_err().to_string();
        assert!(err.contains(msg), "{extra}: {err}");
    }
}

#[test]
fn repeat_hp_min_keeps_the_repeat_rate_on_short_runs_inside_repeats() {
    // (AAAT)12 holds 3-bp AAA runs; the GACG flanks hold no homopolymer
    let s = [b"GACG".as_slice(), &b"AAAT".repeat(12), b"GACG"].concat();
    let c = ", del_rate = \"0.001\", homopolymer_del_rate = \"0.5\", homopolymer_min = \"2\", repeat_del_rate = \"0\"";
    let (old, new) = (mk(c), mk(&format!("{c}, repeat_hp_min = \"5\"")));
    let (od, nd) = (dels(&old, &s, 50), dels(&new, &s, 50));
    assert!(
        od > 700 && nd < 5,
        "AAA inside the repeat: {od} without, {nd} with"
    );
    // a flank AAA and a 5-bp run inside a repeat keep the homopolymer rate
    assert!(dels(&new, b"ACGTAAACGT", 50) > 40);
    let long = [b"ACGT".as_slice(), &b"AAAAAC".repeat(4), b"TGCA"].concat();
    assert!(dels(&new, &long, 50) > 300);
}

#[test]
#[expect(clippy::cast_precision_loss, reason = "deletion counts << 2^52")]
fn repeat_indel_scale_run_divides_the_rate_by_the_run_length() {
    let short = [b"GACG".as_slice(), &b"CAG".repeat(6), b"TGAC"].concat(); // 18 bp repeat
    let long = [b"GACG".as_slice(), &b"CAG".repeat(30), b"TGAC"].concat(); // 90 bp repeat
    let c = ", del_rate = \"0.0001\", repeat_del_rate = \"0.2\"";
    let (base, run) = (mk(c), mk(&format!("{c}, repeat_indel_scale = \"run\"")));
    let (ds, dl) = (dels(&run, &short, 800), dels(&run, &long, 800));
    assert!(
        (110..=230).contains(&ds) && (110..=230).contains(&dl),
        "about 0.2 per run at 18 bp ({ds}) and 90 bp ({dl}) over 800 reads"
    );
    let ratio = dels(&base, &long, 800) as f64 / dl as f64;
    assert!(
        (50.0..=130.0).contains(&ratio),
        "per base / per run {ratio}, about 90"
    );
}
