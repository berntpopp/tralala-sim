//! Probe-based hybrid capture (exome/panel libraries): which templates a bait set pulls down.
//!
//! Probe (or target) intervals come from a BED in reference coordinates and are mapped onto each
//! haplotype through its coordinate map: flank and `reference` records 1:1; a probe overlapping
//! the locus repeat interval on the reference covers every unit of the haplotype (a bait in the
//! repeat binds each copy, as Wessim2's probe-to-haplotype alignment would).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::allele::{MapKind, MapRecord};

/// `probes = { bed, overlap, off_target }` on a `wgs` library.
///
/// ponytail: every bait captures alike (no affinity, GC-dependent hybridisation or probe
/// density) and off-target reads come only from the simulated windows; upgrade: per-probe
/// efficiency fitted on twins, and a genome background via spike-in.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Probes {
    /// BED of probe or target intervals (0-based, half-open) in the sample build's contig names.
    pub bed: String,
    /// A template is on target when it overlaps one probe span by at least this fraction of the
    /// shorter of the two (Wessim2/MucOneUp `binding_min`: of the probe; of the template for
    /// targets longer than it).
    #[serde(default = "half")]
    pub overlap: f64,
    /// Keep probability of off-target templates, relative to on-target ones.
    pub off_target: f64,
}

const fn half() -> f64 {
    0.5
}

impl Probes {
    /// Config problems: `overlap` in (0, 1], `off_target` in [0, 1].
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let mut p = Vec::new();
        if !(self.overlap > 0.0 && self.overlap <= 1.0) {
            p.push("probes.overlap: must be in (0, 1]".into());
        }
        if !(0.0..=1.0).contains(&self.off_target) {
            p.push("probes.off_target: must be in [0, 1]".into());
        }
        p
    }

    /// Capture weight of a template on `[start, end)` given its haplotype's probe `spans`
    /// ([`hap_spans`]): 1 on target, `off_target` otherwise.
    #[must_use]
    #[expect(
        clippy::cast_precision_loss,
        reason = "haplotype lengths are far below 2^53"
    )]
    pub fn weight(&self, spans: &[(u64, u64)], start: u64, end: u64) -> f64 {
        let len = end.saturating_sub(start);
        let first = spans.partition_point(|s| s.1 <= start);
        let hit = spans[first..]
            .iter()
            .take_while(|s| s.0 < end)
            .any(|&(s, e)| {
                (e.min(end) - s.max(start)) as f64 >= self.overlap * len.min(e - s) as f64
            });
        if hit { 1.0 } else { self.off_target }
    }
}

/// Probe intervals per contig, sorted and merged (touching intervals join).
pub type Bed = BTreeMap<String, Vec<(u64, u64)>>;

/// Parse a BED into sorted, unmerged intervals per contig; errors start with `{what}: line {n}:`.
pub(crate) fn parse_bed_raw(text: &str, what: &str) -> crate::Result<Bed> {
    let err =
        |n: usize, m: String| crate::Error::InvalidConfig(vec![format!("{what}: line {n}: {m}")]);
    let mut bed = Bed::new();
    for (i, line) in text.lines().enumerate() {
        let n = i + 1;
        let skip = ["#", "track", "browser"]
            .iter()
            .any(|p| line.starts_with(p));
        if skip || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').map(str::trim).collect();
        let [chrom, s, e, ..] = f[..] else {
            return Err(err(
                n,
                format!("expected >= 3 tab-separated fields, got {}", f.len()),
            ));
        };
        let num = |v: &str| {
            v.parse::<u64>()
                .map_err(|_| err(n, format!("{v:?} is not a non-negative integer")))
        };
        let (s, e) = (num(s)?, num(e)?);
        if chrom.is_empty() || s >= e {
            return Err(err(
                n,
                format!("need a contig and start < end, got {chrom:?} {s} {e}"),
            ));
        }
        bed.entry(chrom.to_owned()).or_default().push((s, e));
    }
    for v in bed.values_mut() {
        v.sort_unstable();
    }
    Ok(bed)
}

/// Parse a BED: `chrom start end [...]`, tab-separated; blank, `#`, `track` and `browser` lines
/// are skipped. Malformed lines and `start >= end` are errors naming the line.
pub fn parse_bed(text: &str) -> crate::Result<Bed> {
    parse_bed_merged(text, "probes")
}

/// [`parse_bed`] for a `wgs` library's genome `background` BED (errors name `background`).
pub fn parse_background(text: &str) -> crate::Result<Bed> {
    parse_bed_merged(text, "background")
}

fn parse_bed_merged(text: &str, what: &str) -> crate::Result<Bed> {
    let mut bed = parse_bed_raw(text, what)?;
    for v in bed.values_mut() {
        let mut merged: Vec<(u64, u64)> = Vec::with_capacity(v.len());
        for &(s, e) in v.iter() {
            match merged.last_mut() {
                Some(last) if last.1 >= s => last.1 = last.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        *v = merged;
    }
    Ok(bed)
}

/// Probe spans on a haplotype, sorted and merged: `probes` (sorted, merged, on the haplotype's
/// contig) through each flank record 1:1, and every unit record when a probe overlaps `repeat`,
/// the locus interval on the reference (`None` for haplotypes without units). An empty repeat
/// interval counts as hit when a probe spans its position.
#[must_use]
pub fn hap_spans(
    map: &[MapRecord],
    probes: &[(u64, u64)],
    repeat: Option<(u64, u64)>,
) -> Vec<(u64, u64)> {
    let repeat_hit = repeat.is_some_and(|(a, b)| probes.iter().any(|&(s, e)| s < b && e > a));
    let mut out: Vec<(u64, u64)> = Vec::new();
    let mut push = |s: u64, e: u64| match out.last_mut() {
        Some(last) if last.1 >= s => last.1 = last.1.max(e),
        _ => out.push((s, e)),
    };
    for r in map {
        match &r.kind {
            MapKind::Flank { ref_start0: rs } => {
                let re = rs + (r.hap_end - r.hap_start);
                let first = probes.partition_point(|p| p.1 <= *rs);
                for &(s, e) in probes[first..].iter().take_while(|p| p.0 < re) {
                    push(r.hap_start + s.max(*rs) - rs, r.hap_start + e.min(re) - rs);
                }
            }
            MapKind::Unit { .. } if repeat_hit => push(r.hap_start, r.hap_end),
            MapKind::Unit { .. } => {}
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(a: u64, b: u64, kind: MapKind) -> MapRecord {
        MapRecord {
            hap_start: a,
            hap_end: b,
            kind,
        }
    }

    /// flank ref [1000,1100) at hap [0,100), 30 units at [100,400) (ref repeat [1100,1150)),
    /// flank ref [1150,1250) at hap [400,500).
    fn map() -> Vec<MapRecord> {
        let mut m = vec![rec(0, 100, MapKind::Flank { ref_start0: 1000 })];
        m.extend((0..30).map(|i| {
            rec(
                100 + 10 * i,
                110 + 10 * i,
                MapKind::Unit {
                    segment: "rep".into(),
                    index: u32::try_from(i + 1).unwrap_or(0),
                    symbol: "A".into(),
                    variant: None,
                },
            )
        }));
        m.push(rec(400, 500, MapKind::Flank { ref_start0: 1150 }));
        m
    }

    #[test]
    fn bed_parses_merges_and_rejects() {
        let bed =
            parse_bed("track name=x\n# c\n\nc1\t50\t60\tp1\nc1\t10\t20\nc1\t20\t30\nc2\t5\t6\n")
                .expect("bed");
        assert_eq!(bed["c1"], vec![(10, 30), (50, 60)]);
        assert_eq!(bed["c2"], vec![(5, 6)]);
        for bad in [
            "c1\t5\n",
            "c1\t5\t5\n",
            "c1\t-1\t5\n",
            "c1\tx\t5\n",
            "\t1\t5\n",
        ] {
            let e = parse_bed(&format!("c1\t1\t2\n{bad}"))
                .expect_err(bad)
                .to_string();
            assert!(e.contains("line 2"), "{e}");
        }
    }

    #[test]
    fn spans_map_flanks_and_cover_the_repeat() {
        let m = map();
        // A probe across the 5' flank/repeat border covers its flank part and every unit.
        assert_eq!(
            hap_spans(&m, &[(1080, 1120)], Some((1100, 1150))),
            vec![(80, 400)]
        );
        // Flank-only probes map 1:1; units stay uncovered.
        assert_eq!(
            hap_spans(&m, &[(990, 1010), (1200, 1300)], Some((1100, 1150))),
            vec![(0, 10), (450, 500)]
        );
        // A probe inside the repeat covers the whole (longer) haplotype repeat.
        assert_eq!(
            hap_spans(&m, &[(1120, 1130)], Some((1100, 1150))),
            vec![(100, 400)]
        );
        assert_eq!(hap_spans(&m, &[(1120, 1130)], None), vec![]);
        // Empty repeat interval: hit only when a probe spans its position.
        assert_eq!(
            hap_spans(&m, &[(1090, 1110)], Some((1100, 1100))),
            vec![(90, 400)]
        );
        assert_eq!(hap_spans(&m, &[(1100, 1110)], Some((1100, 1100))), vec![]);
    }

    #[test]
    fn weight_follows_the_overlap_rule() {
        let p = Probes {
            bed: String::new(),
            overlap: 0.5,
            off_target: 0.2,
        };
        let spans = [(100, 220)]; // a 120 bp probe
        assert!((p.weight(&spans, 0, 300) - 1.0).abs() < 1e-12); // 120 of 120
        assert!((p.weight(&spans, 160, 460) - 1.0).abs() < 1e-12); // 60 >= 0.5 * 120
        assert!((p.weight(&spans, 161, 461) - 0.2).abs() < 1e-12); // 59 < 60
        assert!((p.weight(&spans, 400, 700) - 0.2).abs() < 1e-12);
        // A target longer than the template: half the template must lie inside.
        let long = [(0, 5000)];
        assert!((p.weight(&long, 4850, 5150) - 1.0).abs() < 1e-12);
        assert!((p.weight(&long, 4851, 5151) - 0.2).abs() < 1e-12);
        assert_eq!(p.check(), Vec::<String>::new());
        let bad = Probes {
            bed: String::new(),
            overlap: 0.0,
            off_target: 1.5,
        };
        assert_eq!(bad.check().len(), 2);
    }
}
