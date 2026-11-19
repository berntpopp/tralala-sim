//! Capture + GC + insert-length + span read thinning of a WGS library.

use std::collections::{BTreeMap, BTreeSet};

use crate::allele::{Assembled, MapKind};
use crate::rng::Stream;

/// Capture + GC + insert-length read thinning of a WGS library. Weights are relative to a
/// nominal 1.0: the adapter simulates `coverage × max_weight()` and each template is kept with
/// probability `weight / max_weight()`, so a part of weight 1 keeps the library coverage.
///
/// ponytail: `insert` thins the adapter's own length distribution, so it can only remove length
/// mass the adapter produced; upgrade: adapter-native insert parameters. Origins cut by the native
/// ONT `gc_run_stall` give the stalled read length, not the molecule length, to both the `insert`
/// and `gc` curves, so do not combine `insert` with `gc_run_stall` cells; upgrade: weigh the
/// pre-stall molecule span.
#[derive(Debug, Clone, Copy)]
pub struct Thinning<'a> {
    /// Segment id or `flank` → weight; unlisted parts weigh 1.
    pub capture: &'a BTreeMap<String, f64>,
    /// `[gc_fraction, weight]` points, strictly increasing in GC; empty = no GC effect.
    pub gc: &'a [[f64; 2]],
    /// `[template_length_bp, weight]` points, strictly increasing in length; empty = no effect.
    pub insert: &'a [[f64; 2]],
    /// Segment id, or [`TRACT`], → weight of a template that contains a whole instance of the
    /// segment (or the whole locus interval between the flanks).
    ///
    /// ponytail: one weight per key for every haplotype, independent of the contained tract's
    /// length or GC; upgrade: weight as a function of the contained tract's GC/length.
    pub span_weight: &'a BTreeMap<String, f64>,
    /// Hybrid capture: off-target templates kept at `off_target` (`crate::capture`).
    pub probes: Option<&'a crate::capture::Probes>,
}

/// A haplotype's probe spans (`capture::hap_spans`) and its locus interval between the flanks
/// (`None` for background haplotypes).
pub type HapSpans<'a> = (&'a [(u64, u64)], Option<(u64, u64)>);

/// The reserved `span_weight` key for the whole locus interval between the flanks.
pub const TRACT: &str = "tract";

impl Thinning<'_> {
    /// Config problems: weights finite and >= 0, GC points strictly increasing in [0, 1],
    /// insert points strictly increasing, finite and >= 1 bp with some weight > 0, capture keys
    /// `flank` or a unit-bearing segment id of the run's packs (`segments`), `span_weight` keys
    /// [`TRACT`] or such an id; ids only of `reference` segments (no units) are errors, and so is
    /// a pack segment named `tract` while `span_weight` is set.
    #[must_use]
    pub fn check(&self, segments: &BTreeSet<&str>, reference: &BTreeSet<&str>) -> Vec<String> {
        let bad_w = |w: f64| !(w.is_finite() && w >= 0.0);
        let mut p = Vec::new();
        let why = |k: &str, alt: &str| {
            if reference.contains(k) {
                format!("a `reference` segment has no units, use {alt}")
            } else {
                format!("not {alt} or a segment id of the run's packs")
            }
        };
        Self::check_weights(
            "capture",
            self.capture,
            |k| k == "flank" || segments.contains(k),
            |k| why(k, "`flank`"),
            &mut p,
        );
        Self::check_weights(
            "span_weight",
            self.span_weight,
            |k| k == TRACT || segments.contains(k),
            |k| why(k, "`tract`"),
            &mut p,
        );
        if !self.span_weight.is_empty() && (segments.contains(TRACT) || reference.contains(TRACT)) {
            p.push("span_weight: a pack segment is named `tract`, the reserved key".into());
        }
        for (i, &[x, w]) in self.gc.iter().enumerate() {
            if bad_w(w) {
                p.push(format!("gc[{i}]: weight must be finite and >= 0"));
            }
            if !(0.0..=1.0).contains(&x) {
                p.push(format!("gc[{i}]: GC fraction must be in [0, 1]"));
            } else if i > 0 && self.gc[i - 1][0] >= x {
                p.push(format!("gc[{i}]: GC fractions must be strictly increasing"));
            }
        }
        for (i, &[x, w]) in self.insert.iter().enumerate() {
            if bad_w(w) {
                p.push(format!("insert[{i}]: weight must be finite and >= 0"));
            }
            if !(x.is_finite() && x >= 1.0) {
                p.push(format!("insert[{i}]: length must be finite and >= 1 bp"));
            } else if i > 0 && self.insert[i - 1][0] >= x {
                p.push(format!("insert[{i}]: lengths must be strictly increasing"));
            }
        }
        if !self.insert.is_empty() && !self.insert.iter().any(|q| q[1] > 0.0) {
            p.push("insert: at least one weight must be > 0".into());
        }
        p.extend(
            self.probes
                .map(crate::capture::Probes::check)
                .unwrap_or_default(),
        );
        p
    }

    /// Problems of a `key -> weight` table: weights finite and >= 0, keys accepted by `ok`.
    fn check_weights(
        name: &str,
        table: &BTreeMap<String, f64>,
        ok: impl Fn(&str) -> bool,
        why: impl Fn(&str) -> String,
        p: &mut Vec<String>,
    ) {
        for (k, &w) in table {
            if !(w.is_finite() && w >= 0.0) {
                p.push(format!("{name}.{k}: weight must be finite and >= 0"));
            }
            if !ok(k) {
                p.push(format!("{name}.{k}: {}", why(k)));
            }
        }
    }

    /// The largest weight any template can get: the oversimulation factor. Span weights
    /// multiply when a template contains several segments, so their part is the product of
    /// every weight above 1.
    #[must_use]
    pub fn max_weight(&self) -> f64 {
        let cap = self.capture.values().copied().fold(1.0, f64::max);
        let gc = self.gc.iter().map(|p| p[1]).reduce(f64::max).unwrap_or(1.0);
        let ins = self.insert.iter().map(|p| p[1]).reduce(f64::max);
        let span: f64 = self.span_weight.values().map(|w| w.max(1.0)).product();
        cap * gc * ins.unwrap_or(1.0) * span
    }

    /// Product of the `span_weight`s of the segment instances (maximal runs of map records of
    /// one segment) lying wholly inside `[start, end)`, times the [`TRACT`] weight when `tract`
    /// (the locus interval) is non-empty and inside it. A 0-unit instance has no records, so it
    /// is never contained.
    fn span_factor(
        &self,
        hap: &Assembled,
        tract: Option<(u64, u64)>,
        first: usize,
        (start, end): (u64, u64),
    ) -> f64 {
        let map = &hap.map;
        let whole = |(s, e): (u64, u64)| s < e && start <= s && e <= end;
        let mut factor = match (self.span_weight.get(TRACT), tract) {
            (Some(&w), Some(t)) if whole(t) => w,
            _ => 1.0,
        };
        let seg = |j: usize| match &map[j].kind {
            MapKind::Unit { segment, .. } => Some(segment.as_str()),
            MapKind::Flank { .. } => None,
        };
        let mut j = first;
        while j < map.len() && map[j].hap_start < end {
            let Some((key, &weight)) = seg(j).and_then(|k| self.span_weight.get_key_value(k))
            else {
                j += 1;
                continue;
            };
            let key = Some(key.as_str());
            let opens = j == 0 || seg(j - 1) != key;
            let mut last = j;
            while last + 1 < map.len() && seg(last + 1) == key && map[last + 1].hap_start < end {
                last += 1;
            }
            let closes = last + 1 == map.len() || seg(last + 1) != key;
            if opens && closes && whole((map[j].hap_start, map[last].hap_end)) {
                factor *= weight;
            }
            j = last + 1;
        }
        factor
    }

    /// Curve value at `x`: linear between points, the end values outside them, 1 when empty.
    fn curve(points: &[[f64; 2]], x: f64) -> f64 {
        let (Some(first), Some(last)) = (points.first(), points.last()) else {
            return 1.0;
        };
        if x <= first[0] {
            return first[1];
        }
        points
            .windows(2)
            .find(|w| x <= w[1][0])
            .map_or(last[1], |w| {
                let ([x0, y0], [x1, y1]) = (w[0], w[1]);
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            })
    }

    /// Weight of a template on `[start, end)` of `hap`: the capture weight averaged by bp over
    /// the map records it overlaps, times the `span_weight` of each segment instance it wholly
    /// contains (and of the locus interval `tract`, `None` for background haplotypes), times the
    /// GC weight of its bases, times the insert weight of
    /// its length `end - start`, times the probe weight given the haplotype's probe `spans`
    /// (`capture::hap_spans`; ignored without `probes`).
    #[must_use]
    #[expect(
        clippy::cast_precision_loss,
        reason = "haplotype lengths are far below 2^53"
    )]
    pub fn weight(
        &self,
        hap: &Assembled,
        (spans, tract): HapSpans<'_>,
        start: u64,
        end: u64,
    ) -> f64 {
        let (mut sum, mut bp) = (0.0, 0u64);
        let first = hap.map.partition_point(|r| r.hap_end <= start);
        for r in hap.map[first..].iter().take_while(|r| r.hap_start < end) {
            let key = match &r.kind {
                MapKind::Flank { .. } => "flank",
                MapKind::Unit { segment, .. } => segment.as_str(),
            };
            let o = r.hap_end.min(end) - r.hap_start.max(start);
            sum += o as f64 * self.capture.get(key).copied().unwrap_or(1.0);
            bp += o;
        }
        let mut cap = if bp == 0 { 1.0 } else { sum / bp as f64 };
        if !self.span_weight.is_empty() {
            cap *= self.span_factor(hap, tract, first, (start, end));
        }
        if !self.insert.is_empty() {
            cap *= Self::curve(self.insert, end.saturating_sub(start) as f64);
        }
        if let Some(p) = self.probes {
            cap *= p.weight(spans, start, end);
        }
        let at =
            |v: u64| usize::try_from(v).map_or(hap.sequence.len(), |v| v.min(hap.sequence.len()));
        let seq = &hap.sequence[at(start).min(at(end))..at(end)];
        if self.gc.is_empty() || seq.is_empty() {
            return cap;
        }
        let gc = seq.iter().filter(|b| b"GCgc".contains(b)).count();
        cap * Self::curve(self.gc, gc as f64 / seq.len() as f64)
    }

    /// Keep a template? Without an origin (e.g. an adapter dimer) always, with no draw;
    /// otherwise with probability `weight / max_weight()`, one draw from `rng`.
    pub fn keep(
        &self,
        hap: &Assembled,
        (spans, tract): HapSpans<'_>,
        span: Option<(u64, u64)>,
        rng: &mut Stream,
    ) -> bool {
        let Some((start, end)) = span else {
            return true;
        };
        let m = self.max_weight();
        m > 0.0 && rng.unit_f64() * m < self.weight(hap, (spans, tract), start, end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::allele::MapRecord;

    /// flank [0,100) of C + 50 units of "rep" [100,150) of A + flank [150,250) of C.
    fn hap() -> Assembled {
        let rec = |a, b, kind| MapRecord {
            hap_start: a,
            hap_end: b,
            kind,
        };
        let mut map = vec![rec(0, 100, MapKind::Flank { ref_start0: 0 })];
        for i in 0..50 {
            map.push(rec(
                100 + i,
                101 + i,
                MapKind::Unit {
                    segment: "rep".into(),
                    index: u32::try_from(i + 1).unwrap_or(0),
                    symbol: "A".into(),
                    variant: None,
                },
            ));
        }
        map.push(rec(150, 250, MapKind::Flank { ref_start0: 100 }));
        Assembled {
            name: "h".into(),
            sequence: [vec![b'C'; 100], vec![b'A'; 50], vec![b'c'; 100]].concat(),
            map,
        }
    }

    #[test]
    fn weights_average_capture_and_follow_the_gc_curve() {
        let capture = BTreeMap::from([("rep".to_string(), 0.2), ("flank".to_string(), 1.0)]);
        let t = Thinning {
            capture: &capture,
            gc: &[],
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        };
        let h = hap();
        assert!((t.weight(&h, (&[], None), 0, 100) - 1.0).abs() < 1e-12);
        assert!((t.weight(&h, (&[], None), 100, 150) - 0.2).abs() < 1e-12);
        // 50 bp flank + 50 bp repeat: the bp-weighted mean, not the min or product.
        assert!((t.weight(&h, (&[], None), 50, 150) - 0.6).abs() < 1e-12);
        assert!((t.max_weight() - 1.0).abs() < 1e-12);
        let gc = [[0.0, 0.5], [0.5, 1.0], [1.0, 0.2]];
        let none = BTreeMap::new();
        let g = Thinning {
            capture: &none,
            gc: &gc,
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        };
        assert!((g.weight(&h, (&[], None), 100, 150) - 0.5).abs() < 1e-12); // GC 0
        assert!((g.weight(&h, (&[], None), 0, 100) - 0.2).abs() < 1e-12); // GC 1, soft-masked too
        assert!((g.weight(&h, (&[], None), 75, 125) - 1.0).abs() < 1e-12); // GC 0.5
        assert!((g.weight(&h, (&[], None), 50, 150) - 1.0).abs() < 1e-12);
        assert!((g.weight(&h, (&[], None), 90, 140) - 0.7).abs() < 1e-12); // GC 0.2: 0.5 + 0.5 * 0.2 / 0.5
        let one = [[0.3, 0.7]];
        let flat = Thinning {
            capture: &none,
            gc: &one,
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        };
        assert!((flat.weight(&h, (&[], None), 0, 10) - 0.7).abs() < 1e-12);
        assert!((flat.max_weight() - 0.7).abs() < 1e-12);
    }

    #[test]
    fn keep_is_deterministic_and_matches_the_weight() {
        let capture = BTreeMap::from([("rep".to_string(), 0.25), ("flank".to_string(), 2.0)]);
        let t = Thinning {
            capture: &capture,
            gc: &[],
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        };
        assert!((t.max_weight() - 2.0).abs() < 1e-12);
        let h = hap();
        let draws = |span| {
            let mut rng = Stream::new(7, "thin/0/a/h");
            (0..20_000)
                .map(|_| t.keep(&h, (&[], None), span, &mut rng))
                .collect::<Vec<_>>()
        };
        let rep = draws(Some((100, 150)));
        assert_eq!(rep, draws(Some((100, 150))));
        let frac = |v: &[bool]| {
            #[expect(clippy::cast_precision_loss, reason = "small counts")]
            let f = v.iter().filter(|k| **k).count() as f64 / v.len() as f64;
            f
        };
        assert!((frac(&rep) - 0.125).abs() < 0.01, "{}", frac(&rep));
        assert!(draws(Some((0, 100))).iter().all(|k| *k)); // weight == max
        assert!(draws(None).iter().all(|k| *k));
        let zero = BTreeMap::from([("rep".to_string(), 0.0)]);
        let z = Thinning {
            capture: &zero,
            gc: &[],
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        };
        let mut rng = Stream::new(7, "x");
        assert!(!z.keep(&h, (&[], None), Some((100, 150)), &mut rng));
    }

    #[test]
    fn thinning_config_checks() {
        let segs = BTreeSet::from(["rep"]);
        let capture = BTreeMap::from([
            ("rep".to_string(), -1.0),
            ("flank".to_string(), f64::NAN),
            ("nope".to_string(), 1.0),
        ]);
        let gc = [[0.5, 1.0], [0.5, 1.0], [1.5, 1.0], [0.9, f64::INFINITY]];
        let p = Thinning {
            capture: &capture,
            gc: &gc,
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        }
        .check(&segs, &BTreeSet::new());
        assert_eq!(p.len(), 7, "{p:?}");
        let ok = BTreeMap::from([("rep".to_string(), 0.3), ("flank".to_string(), 1.0)]);
        let good = [[0.0, 0.5], [0.4, 1.0], [0.8, 0.2]];
        let fine = Thinning {
            capture: &ok,
            gc: &good,
            insert: &[],
            span_weight: &BTreeMap::new(),
            probes: None,
        };
        assert_eq!(fine.check(&segs, &BTreeSet::new()), Vec::<String>::new());
    }

    #[test]
    fn insert_curve_weights_and_checks() {
        let none = BTreeMap::new();
        let thin = |insert| Thinning {
            capture: &none,
            gc: &[],
            insert,
            span_weight: &none,
            probes: None,
        };
        let h = hap();
        let t = thin(&[[100.0, 1.0], [200.0, 0.0]]);
        assert!((t.weight(&h, (&[], None), 0, 50) - 1.0).abs() < 1e-12); // clamped below
        assert!((t.weight(&h, (&[], None), 0, 150) - 0.5).abs() < 1e-12); // interpolated
        assert!(t.weight(&h, (&[], None), 0, 250).abs() < 1e-12); // clamped above
        assert!((t.max_weight() - 1.0).abs() < 1e-12);
        assert!((thin(&[[100.0, 2.0], [200.0, 0.5]]).max_weight() - 2.0).abs() < 1e-12);
        let segs = BTreeSet::new();
        assert_eq!(t.check(&segs, &BTreeSet::new()), Vec::<String>::new());
        let bad = [[0.5, 1.0], [0.5, 0.0], [f64::NAN, 1.0], [300.0, -1.0]];
        assert_eq!(
            thin(&bad).check(&segs, &BTreeSet::new()).len(),
            4,
            "{:?}",
            thin(&bad).check(&segs, &BTreeSet::new())
        );
        let zero = thin(&[[100.0, 0.0], [200.0, 0.0]]).check(&segs, &BTreeSet::new());
        assert_eq!(
            zero,
            vec!["insert: at least one weight must be > 0".to_string()]
        );
        let unsorted = thin(&[[200.0, 1.0], [100.0, 1.0]]).check(&segs, &BTreeSet::new());
        assert_eq!(
            unsorted,
            vec!["insert[1]: lengths must be strictly increasing".to_string()]
        );
    }

    #[test]
    fn span_weight_hits_only_templates_containing_the_whole_segment() {
        let none = BTreeMap::new();
        let sw = BTreeMap::from([("rep".to_string(), 0.1), ("gap".to_string(), 0.0)]);
        let t = Thinning {
            capture: &none,
            gc: &[],
            insert: &[],
            span_weight: &sw,
            probes: None,
        };
        let h = hap(); // rep on [100, 150); no `gap` records (a 0-unit instance)
        assert!((t.weight(&h, (&[], None), 100, 150) - 0.1).abs() < 1e-12); // exactly the tract
        assert!((t.weight(&h, (&[], None), 0, 250) - 0.1).abs() < 1e-12); // enclosing
        assert!((t.weight(&h, (&[], None), 101, 250) - 1.0).abs() < 1e-12); // misses the first unit
        assert!((t.weight(&h, (&[], None), 0, 149) - 1.0).abs() < 1e-12); // misses the last unit
        assert!((t.weight(&h, (&[], None), 120, 130) - 1.0).abs() < 1e-12); // inside only
        assert!((t.weight(&h, (&[], None), 0, 100) - 1.0).abs() < 1e-12); // adjacent left
        assert!((t.weight(&h, (&[], None), 150, 250) - 1.0).abs() < 1e-12); // adjacent right
        assert!((t.max_weight() - 1.0).abs() < 1e-12);
        let big = BTreeMap::from([("rep".to_string(), 3.0)]);
        assert!(
            (Thinning {
                span_weight: &big,
                ..t
            }
            .max_weight()
                - 3.0)
                .abs()
                < 1e-12
        );
        let segs = BTreeSet::from(["rep", "gap"]);
        assert_eq!(t.check(&segs, &BTreeSet::new()), Vec::<String>::new());
        let bad = BTreeMap::from([("rep".to_string(), -0.5), ("nope".to_string(), f64::NAN)]);
        let p = Thinning {
            span_weight: &bad,
            ..t
        }
        .check(&segs, &BTreeSet::new());
        assert_eq!(p.len(), 3, "{p:?}");
        assert!(
            p.iter()
                .any(|m| m.contains("span_weight.nope: not `tract` or a segment id"))
        );
    }

    #[test]
    fn span_weights_multiply_and_tract_covers_the_locus_interval() {
        // `hap()` with units [125, 150) relabelled `ccg`: `rep` [100, 125) then `ccg` [125, 150).
        let mut h = hap();
        for r in &mut h.map {
            if let MapKind::Unit { segment, .. } = &mut r.kind
                && r.hap_start >= 125
            {
                *segment = "ccg".into();
            }
        }
        let none = BTreeMap::new();
        let sw = BTreeMap::from([
            ("rep".to_string(), 2.0),
            ("ccg".to_string(), 2.0),
            (TRACT.to_string(), 0.5),
        ]);
        let t = Thinning {
            capture: &none,
            gc: &[],
            insert: &[],
            span_weight: &sw,
            probes: None,
        };
        let w = |s, e| t.weight(&h, (&[], None), s, e);
        assert!((w(100, 150) - 4.0).abs() < 1e-12); // both segments
        assert!((w(100, 149) - 2.0).abs() < 1e-12); // `rep` only
        assert!((w(101, 150) - 2.0).abs() < 1e-12); // `ccg` only
        let only = BTreeMap::from([("rep".to_string(), 2.0), ("ccg".to_string(), 2.0)]);
        let doubled = Thinning {
            span_weight: &only,
            ..t
        };
        assert!((doubled.max_weight() - 4.0).abs() < 1e-12);
        // `tract` = the locus interval [100, 150): the whole interval, not one base short.
        let wt = |s, e| t.weight(&h, (&[], Some((100, 150))), s, e);
        assert!((wt(0, 250) - 4.0 * 0.5).abs() < 1e-12);
        assert!((wt(99, 150) - 4.0 * 0.5).abs() < 1e-12);
        assert!((wt(101, 250) - 2.0).abs() < 1e-12); // misses the first locus base
        assert!((wt(0, 149) - 2.0).abs() < 1e-12); // misses the last locus base
        let segs = BTreeSet::from(["rep", "ccg"]);
        assert_eq!(
            t.check(&segs, &BTreeSet::from(["gap"])),
            Vec::<String>::new()
        );
        // A `reference` segment id is a hard error in both tables; so is a segment named `tract`.
        let gap_keys = BTreeMap::from([("gap".to_string(), 0.5)]);
        let refs = Thinning {
            capture: &gap_keys,
            span_weight: &gap_keys,
            ..t
        }
        .check(&segs, &BTreeSet::from(["gap"]));
        assert_eq!(refs.len(), 2, "{refs:?}");
        assert!(
            refs.iter()
                .all(|m| m.contains("`reference` segment has no units"))
        );
        let clash = t.check(&BTreeSet::from(["rep", "ccg", TRACT]), &BTreeSet::new());
        assert!(
            clash.iter().any(|m| m.contains("named `tract`")),
            "{clash:?}"
        );
    }
}
