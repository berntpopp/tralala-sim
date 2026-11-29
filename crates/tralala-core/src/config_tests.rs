//! Config unit tests.
use super::*;

#[test]
fn bad_values_are_config_errors() {
    let base = "[run]\nseed = 1\nout_dir = \"o\"\nTHREADS\n[reference.b]\nfasta = \"f\"\n\
        [sample]\nbuild = \"b\"\nsex = \"SEX\"\n[[locus]]\npack = \"p\"\n";
    let wgs = "[[library]]\nkind = \"wgs\"\nadapters = [\"a\"]\ncoverage = ";
    let amp = "[[library]]\nkind = \"amplicon\"\nassay = \"x\"\nreads = 9\n\
        adapters = [\"a\"]\npcr = { cycles = 30, alpha = 0.001, e_max = ";
    let cfg = |threads: &str, sex: &str, extra: &str| {
        RunConfig::from_toml(&format!(
            "{}{extra}",
            base.replace("THREADS", threads).replace("SEX", sex)
        ))
    };
    cfg("", "X0", &format!("{wgs}30.0\n{amp}0.9 }}\n")).expect("valid");
    for (threads, sex, extra, needle) in [
        ("threads = 0", "XY", String::new(), "run.threads"),
        ("", "male", String::new(), "sample.sex"),
        ("", "XX", format!("{wgs}-1.0\n"), "coverage -1"),
        ("", "XX", format!("{wgs}nan\n"), "coverage NaN"),
        ("", "XX", format!("{amp}1.5 }}\n"), "pcr: need e_max"),
        (
            "",
            "XX",
            format!("{amp}0.9 }}\nsize_select = {{ min_bp = 0, below = 0.1 }}\n"),
            "size_select: min_bp must be > 0",
        ),
        (
            "",
            "XX",
            format!("{amp}0.9 }}\nsize_select = {{ min_bp = 9, below = 1.5 }}\n"),
            "size_select: below 1.5 must be in (0, 1]",
        ),
        (
            "",
            "XX",
            format!("{amp}0.9 }}\nsize_select = {{ min_bp = 9, below = 0.0 }}\n"),
            "size_select: below 0 must be in (0, 1]",
        ),
        (
            "",
            "XX",
            format!("{amp}0.9 }}\nsize_select = {{ min_bp = 9, below = nan }}\n"),
            "size_select: below NaN",
        ),
        (
            "",
            "XX",
            "[emit.snps]\nrandom_per_kb = -0.5\n".into(),
            "random_per_kb",
        ),
    ] {
        let e = cfg(threads, sex, &extra).expect_err(needle).to_string();
        assert!(e.contains(needle), "{needle:?} not in {e}");
    }
}

#[test]
fn wgs_background_parses_and_round_trips() {
    let base = "[run]\nseed = 1\nout_dir = \"o\"\n[reference.b]\nfasta = \"f\"\n\
        [sample]\nbuild = \"b\"\nsex = \"XX\"\n[[locus]]\npack = \"p\"\n\
        [[library]]\nkind = \"wgs\"\nadapters = [\"a\"]\ncoverage = 30.0\n";
    let plain = RunConfig::from_toml(base).expect("valid");
    assert_eq!(plain.library[0].background(), None);
    let text = toml::to_string(&plain).expect("serialise");
    assert!(!text.contains("background"), "{text}");
    let cfg = RunConfig::from_toml(&format!("{base}background = \"sinks.bed\"\n")).expect("valid");
    assert_eq!(cfg.library[0].background(), Some("sinks.bed"));
    let again = RunConfig::from_toml(&toml::to_string(&cfg).expect("serialise"));
    assert_eq!(again.expect("round trip"), cfg);
}
