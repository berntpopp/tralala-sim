//! Tests for aligner definitions.

use super::*;

const SHIPPED: [(&str, &str); 7] = [
    (
        "bwa_mem",
        include_str!("../../../../adapters/aligners/bwa_mem.toml"),
    ),
    (
        "minimap2_sr",
        include_str!("../../../../adapters/aligners/minimap2_sr.toml"),
    ),
    (
        "minimap2_hifi",
        include_str!("../../../../adapters/aligners/minimap2_hifi.toml"),
    ),
    (
        "minimap2_ont",
        include_str!("../../../../adapters/aligners/minimap2_ont.toml"),
    ),
    (
        "fake_align",
        include_str!("../../../../adapters/aligners/fake_align.toml"),
    ),
    (
        "minimap2_amplicon",
        include_str!("../../../../adapters/aligners/minimap2_amplicon.toml"),
    ),
    (
        "bwa_mem_markdup",
        include_str!("../../../../adapters/aligners/bwa_mem_markdup.toml"),
    ),
];

#[test]
fn shipped_aligners_parse() {
    for (id, text) in SHIPPED {
        let def = AlignerDef::from_toml(text).unwrap();
        assert_eq!(def.id, id);
        assert_eq!(def.determinism, Determinism::Exact);
    }
    let mm = AlignerDef::from_toml(SHIPPED[2].1).unwrap();
    assert_eq!(mm.preset.as_deref(), Some("map-hifi"));
    assert_eq!(minimap2_preset("map-hifi"), Some((19, 19, false)));
}

/// The bwa TOML with one edit applied to its text; returns the validation problems.
fn problems(edit: impl Fn(&mut AlignerDef)) -> String {
    let mut def = AlignerDef::from_toml(SHIPPED[0].1).unwrap();
    edit(&mut def);
    let text = toml::to_string(&def).unwrap();
    AlignerDef::from_toml(&text).unwrap_err().to_string()
}

#[test]
fn invalid_aligners_are_rejected() {
    let e = problems(|d| d.args.push("{bogus}".into()));
    assert!(e.contains("unknown placeholder {bogus}"), "{e}");
    let e = problems(|d| d.index[0].push("{r1}".into()));
    assert!(e.contains("unknown placeholder {r1}"), "{e}");
    let e = problems(|d| d.args.retain(|a| a != "{sam}"));
    assert!(e.contains("args must use {sam}"), "{e}");
    let e = problems(|d| d.args.retain(|a| a != "{r1}"));
    assert!(e.contains("args must use {r1}"), "{e}");
    let e = problems(|d| d.post.clear());
    assert!(e.contains("no post command writes {output}"), "{e}");
    let e = problems(|d| d.args.push("--mate={r2}".into()));
    assert!(e.contains("whole token"), "{e}");
    let e = problems(|d| d.preset = Some("sr".into()));
    assert!(e.contains("bwa aligner must not set preset"), "{e}");
    let e = problems(|d| d.args.push("{preset}".into()));
    assert!(e.contains("no preset set"), "{e}");
    let e = problems(|d| d.post.push(Vec::new()));
    assert!(e.contains("must not be empty"), "{e}");
    let e = problems(|d| {
        d.index_format = IndexFormat::Minimap2;
        d.preset = Some("map-banana".into());
    });
    assert!(e.contains("unknown minimap2 preset \"map-banana\""), "{e}");
    let e = problems(|d| d.index_format = IndexFormat::Minimap2);
    assert!(e.contains("minimap2 aligner needs preset"), "{e}");
    let unknown_key = format!("{}\nbogus = 1\n", SHIPPED[0].1);
    assert!(AlignerDef::from_toml(&unknown_key).is_err());
}
