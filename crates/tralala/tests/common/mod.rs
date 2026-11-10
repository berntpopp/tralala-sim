//! Truth checks shared by the alignment tests: where a read must land on the reference, from
//! the manifest (haplotype coordinates) and `truth.json` (flank → reference map).

#![allow(
    dead_code,
    clippy::expect_used,
    clippy::unwrap_used,
    reason = "test helpers; not every test file uses every helper"
)]

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

/// One manifest row: read id, haplotype, template span on it, strand.
#[derive(Debug, Clone)]
pub(crate) struct Row {
    pub(crate) read: String,
    pub(crate) hap: String,
    pub(crate) span: Option<(u64, u64)>,
}

pub(crate) fn manifest(out: &Path, base: &str) -> Vec<Row> {
    let tsv = fs::read_to_string(out.join(format!("reads/{base}.manifest.tsv"))).unwrap();
    tsv.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Row {
                read: f[0].into(),
                hap: f[1].into(),
                span: f[3].parse().ok().zip(f[4].parse().ok()),
            }
        })
        .collect()
}

/// Per haplotype: flank blocks `(hap_start, hap_end, ref_start0)` from `truth.json`.
pub(crate) fn flanks(out: &Path) -> BTreeMap<String, Vec<(u64, u64, u64)>> {
    let truth: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("truth.json")).unwrap()).unwrap();
    let mut m = BTreeMap::new();
    for h in truth.as_array().unwrap() {
        let blocks = h["map"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|b| {
                let r = b["flank_ref_start0"].as_u64()?;
                Some((b["hap"][0].as_u64()?, b["hap"][1].as_u64()?, r))
            })
            .collect();
        m.insert(h["haplotype"].as_str().unwrap().to_string(), blocks);
    }
    m
}

/// Reference start (0-based) of a template lying wholly inside one flank, else `None`.
pub(crate) fn flank_ref_start(flanks: &[(u64, u64, u64)], span: (u64, u64)) -> Option<u64> {
    flanks
        .iter()
        .find(|(s, e, _)| *s <= span.0 && span.1 <= *e)
        .map(|(s, _, r)| r + (span.0 - s))
}

/// Haplotype length minus reference length between the two flanks (the expected net indel).
pub(crate) fn expected_indel(flanks: &[(u64, u64, u64)]) -> i64 {
    let (f5, f3) = (flanks[0], flanks[flanks.len() - 1]);
    let hap = i64::try_from(f3.0 - f5.1).unwrap();
    let reference = i64::try_from(f3.2 - (f5.2 + (f5.1 - f5.0))).unwrap();
    hap - reference
}

/// One SAM record: the fields the checks need.
#[derive(Debug, Clone)]
pub(crate) struct Rec {
    pub(crate) qname: String,
    pub(crate) flag: u16,
    pub(crate) rname: String,
    /// 1-based leftmost position, 0 = unmapped.
    pub(crate) pos: u64,
    pub(crate) mapq: u8,
    pub(crate) cigar: String,
    pub(crate) tags: Vec<String>,
}

pub(crate) fn records(sam: &str) -> Vec<Rec> {
    sam.lines()
        .filter(|l| !l.starts_with('@') && !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Rec {
                qname: f[0].into(),
                flag: f[1].parse().unwrap(),
                rname: f[2].into(),
                pos: f[3].parse().unwrap(),
                mapq: f[4].parse().unwrap(),
                cigar: f[5].into(),
                tags: f[11..].iter().map(|t| (*t).to_string()).collect(),
            }
        })
        .collect()
}

/// `(op, len)` pairs of a CIGAR string.
pub(crate) fn cigar(c: &str) -> Vec<(char, u64)> {
    let mut out = Vec::new();
    let mut n = 0;
    for ch in c.chars() {
        if let Some(d) = ch.to_digit(10) {
            n = n * 10 + u64::from(d);
        } else {
            out.push((ch, n));
            n = 0;
        }
    }
    out
}

/// Leading soft clip, used to tolerate clipped read starts.
pub(crate) fn lead_clip(c: &str) -> u64 {
    cigar(c)
        .first()
        .filter(|(op, _)| *op == 'S')
        .map_or(0, |(_, n)| *n)
}

/// Inserted minus deleted bases of a CIGAR.
pub(crate) fn net_indel(c: &str) -> i64 {
    cigar(c)
        .iter()
        .map(|(op, n)| match op {
            'I' => i64::try_from(*n).unwrap(),
            'D' => -i64::try_from(*n).unwrap(),
            _ => 0,
        })
        .sum()
}
