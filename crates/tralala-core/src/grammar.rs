//! Structure sampling: lengths, conditioned Markov unit chains, choices and allele classes.
//!
//! The conditioned sampler (architecture.md §3) draws a chain from the Markov distribution
//! conditioned on exactly `L` units and on ending in an end state, via a backward table
//! `B[1][s] = [s ∈ E]`, `B[n][s] = Σ_t T[s][t]·B[n−1][t]`. No forbidden transition can occur.

use std::collections::{BTreeMap, BTreeSet};

use crate::pack::{Chain, LengthModel};
use crate::rng::Stream;

/// Precomputed backward table for one chain up to `max_len` units.
#[derive(Debug, Clone)]
pub struct ChainSampler {
    segment: String,
    states: Vec<String>,
    /// Normalised start weights by state index.
    start: Vec<f64>,
    /// Normalised outgoing transitions `(target, p)` by state index.
    next: Vec<Vec<(usize, f64)>>,
    /// `table[n - 1][s]` ∝ B[n][s]. Each row is rescaled by its max so long chains
    /// (L ≈ 10⁴) do not underflow; sampling only uses ratios within one row.
    table: Vec<Vec<f64>>,
}

/// Normalise positive weights in key order; non-positive entries are dropped.
fn normalised<'a>(w: impl Iterator<Item = (&'a String, &'a f64)>) -> Vec<(&'a String, f64)> {
    let kept: Vec<_> = w.filter(|(_, p)| **p > 0.0).map(|(k, p)| (k, *p)).collect();
    let sum: f64 = kept.iter().map(|(_, p)| p).sum();
    kept.into_iter().map(|(k, p)| (k, p / sum)).collect()
}

impl ChainSampler {
    /// Build the table; `max_len` is the largest length that will be requested.
    #[expect(
        clippy::unnecessary_wraps,
        reason = "contract keeps Result for table checks"
    )]
    pub fn new(segment: &str, chain: &Chain, max_len: u32) -> crate::Result<Self> {
        let mut set: BTreeSet<&String> = chain.start.keys().collect();
        set.extend(chain.end_states.iter());
        for (s, row) in &chain.transitions {
            set.insert(s);
            set.extend(row.keys());
        }
        let states: Vec<String> = set.into_iter().cloned().collect();
        let idx: BTreeMap<&str, usize> = states
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();

        let mut start = vec![0.0; states.len()];
        for (s, p) in normalised(chain.start.iter()) {
            start[idx[s.as_str()]] = p;
        }
        let mut next = vec![Vec::new(); states.len()];
        for (s, row) in &chain.transitions {
            next[idx[s.as_str()]] = normalised(row.iter())
                .into_iter()
                .map(|(t, p)| (idx[t.as_str()], p))
                .collect();
        }

        let first: Vec<f64> = if chain.end_states.is_empty() {
            vec![1.0; states.len()]
        } else {
            let ends: BTreeSet<&str> = chain.end_states.iter().map(String::as_str).collect();
            states
                .iter()
                .map(|s| if ends.contains(s.as_str()) { 1.0 } else { 0.0 })
                .collect()
        };
        let mut table = Vec::with_capacity(max_len as usize);
        if max_len > 0 {
            table.push(first);
        }
        for _ in 1..max_len {
            let prev = &table[table.len() - 1];
            let mut row: Vec<f64> = next
                .iter()
                .map(|out| out.iter().map(|&(t, p)| p * prev[t]).sum())
                .collect();
            let max = row.iter().copied().fold(0.0, f64::max);
            if max > 0.0 {
                for x in &mut row {
                    *x /= max;
                }
            }
            table.push(row);
        }
        Ok(Self {
            segment: segment.to_owned(),
            states,
            start,
            next,
            table,
        })
    }

    fn row(&self, len: u32) -> Option<&Vec<f64>> {
        self.table.get(usize::try_from(len).ok()?.checked_sub(1)?)
    }

    /// `true` when at least one chain of exactly `len` units ends in an end state.
    /// Lengths above the `max_len` given to [`ChainSampler::new`] report `false`.
    #[must_use]
    pub fn feasible(&self, len: u32) -> bool {
        self.row(len)
            .is_some_and(|b| self.start.iter().zip(b).any(|(p, x)| p * x > 0.0))
    }

    /// Sample a chain of exactly `len` units; [`crate::Error::NoChainOfLength`] when infeasible.
    pub fn sample(&self, len: u32, rng: &mut Stream) -> crate::Result<Vec<String>> {
        let infeasible = || crate::Error::NoChainOfLength {
            segment: self.segment.clone(),
            length: len,
        };
        let b = self.row(len).ok_or_else(infeasible)?;
        let w: Vec<f64> = self.start.iter().zip(b).map(|(p, x)| p * x).collect();
        let mut s = rng.categorical(&w).ok_or_else(infeasible)?;
        let mut out = Vec::with_capacity(len as usize);
        out.push(self.states[s].clone());
        for k in 1..len {
            let b = self.row(len - k).ok_or_else(infeasible)?;
            let out_edges = &self.next[s];
            let w: Vec<f64> = out_edges.iter().map(|&(t, p)| p * b[t]).collect();
            s = out_edges[rng.categorical(&w).ok_or_else(infeasible)?].0;
            out.push(self.states[s].clone());
        }
        Ok(out)
    }
}

fn bad_model(problem: &str) -> crate::Error {
    crate::Error::InvalidPack {
        id: "length model".into(),
        problems: vec![problem.into()],
    }
}

/// Parse empirical pmf keys; any non-u32 key is an error.
fn empirical(pmf: &BTreeMap<String, f64>) -> crate::Result<Vec<(u32, f64)>> {
    pmf.iter()
        .map(|(k, &w)| {
            k.parse::<u32>()
                .map(|n| (n, w))
                .map_err(|_| bad_model(&format!("pmf key {k:?}")))
        })
        .collect()
}

/// Draw a unit count from a length model.
pub fn sample_length(model: &LengthModel, rng: &mut Stream) -> crate::Result<u32> {
    match *model {
        LengthModel::Fixed { value } => Ok(value),
        LengthModel::Uniform { min, max } => {
            if min > max {
                return Err(bad_model("uniform min > max"));
            }
            let span = u64::from(max - min) + 1;
            Ok(min + u32::try_from(rng.below(span)).map_err(|_| bad_model("uniform span"))?)
        }
        LengthModel::TruncatedNormal { mean, sd, min, max } => {
            // MucOneUp semantics: round the draw (ties to even, like Python), reject outside.
            for _ in 0..10_000 {
                let x = rng.normal(mean, sd).round_ties_even();
                if x >= f64::from(min) && x <= f64::from(max) {
                    #[expect(
                        clippy::cast_possible_truncation,
                        clippy::cast_sign_loss,
                        reason = "checked in [min, max]"
                    )]
                    return Ok(x as u32);
                }
            }
            Err(bad_model(&format!(
                "truncated_normal: no draw in [{min}, {max}] after 10000 tries"
            )))
        }
        LengthModel::Empirical { ref pmf, .. } => {
            let pairs = empirical(pmf)?;
            let w: Vec<f64> = pairs.iter().map(|&(_, w)| w).collect();
            let i = rng
                .categorical(&w)
                .ok_or_else(|| bad_model("empirical pmf sums to 0"))?;
            Ok(pairs[i].0)
        }
    }
}

/// The unit counts a model draws with positive probability, as inclusive ranges (an empirical
/// pmf gives one single-length range per key of weight > 0). Errors name a bad or empty pmf.
pub(crate) fn length_support(model: &LengthModel) -> Result<Vec<(u32, u32)>, String> {
    match model {
        LengthModel::Fixed { value } => Ok(vec![(*value, *value)]),
        LengthModel::Uniform { min, max } | LengthModel::TruncatedNormal { min, max, .. } => {
            Ok(vec![(*min, *max)])
        }
        LengthModel::Empirical { pmf, .. } => {
            let mut keys = Vec::new();
            for (k, w) in pmf {
                let n: u32 = k
                    .parse()
                    .map_err(|_| format!("length pmf key {k:?} is not a unit count"))?;
                if *w > 0.0 {
                    keys.push((n, n));
                }
            }
            if keys.is_empty() {
                return Err("length pmf has no length of weight > 0".into());
            }
            Ok(keys)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{Pack, Segment};

    fn muc1_chain() -> Chain {
        let text = include_str!("../../../packs/ADTKD_MUC1/pack.json");
        let pack: Pack = serde_json::from_str(text).expect("pack parses");
        match pack.segments.into_iter().next() {
            Some(Segment::Repeat { chain, .. }) => chain,
            _ => panic!("first MUC1 segment is the repeat"),
        }
    }

    #[test]
    fn muc1_invariants() {
        let chain = muc1_chain();
        let sampler = ChainSampler::new("vntr", &chain, 130).expect("table");
        let mut rng = Stream::new(1, "test/muc1");
        let (n, mut v_before) = (10_000u32, 0u32);
        for i in 0..n {
            let len = 20 + i % 111;
            let c = sampler.sample(len, &mut rng).expect("feasible");
            assert_eq!(c.len(), len as usize);
            assert_eq!(c.last().map(String::as_str), Some("9"));
            assert!(chain.start.get(&c[0]).is_some_and(|w| *w > 0.0));
            for pair in c.windows(2) {
                let w = chain
                    .transitions
                    .get(&pair[0])
                    .and_then(|r| r.get(&pair[1]));
                assert!(
                    w.is_some_and(|w| *w > 0.0),
                    "forbidden {} -> {}",
                    pair[0],
                    pair[1]
                );
            }
            if let Some(p) = c.iter().position(|u| u == "6" || u == "6p") {
                v_before += u32::from(p > 0 && c[p - 1] == "V");
            }
        }
        let share = f64::from(v_before) / f64::from(n);
        assert!(share >= 0.90, "V before first 6/6p in {share}");
        assert!(!sampler.feasible(5));
        assert!(matches!(
            sampler.sample(5, &mut rng),
            Err(crate::Error::NoChainOfLength { length: 5, .. })
        ));
    }

    #[test]
    fn long_chain_does_not_underflow() {
        let sampler = ChainSampler::new("vntr", &muc1_chain(), 10_000).expect("table");
        assert!(sampler.feasible(10_000));
        let c = sampler
            .sample(10_000, &mut Stream::new(1, "long"))
            .expect("sample");
        assert_eq!(c.len(), 10_000);
    }

    fn one_state(end: &[&str]) -> Chain {
        let cag = || BTreeMap::from([("CAG".to_owned(), 1.0)]);
        Chain {
            start: cag(),
            transitions: BTreeMap::from([("CAG".to_owned(), cag())]),
            end_states: end.iter().map(|s| (*s).to_owned()).collect(),
        }
    }

    #[test]
    fn htt_one_state() {
        for chain in [one_state(&["CAG"]), one_state(&[])] {
            let s = ChainSampler::new("cag", &chain, 50).expect("table");
            let c = s.sample(42, &mut Stream::new(3, "htt")).expect("sample");
            assert_eq!(c, vec!["CAG".to_owned(); 42]);
            assert!(!s.feasible(0) && !s.feasible(51));
        }
    }

    fn pmf_model(pmf: BTreeMap<String, f64>) -> LengthModel {
        LengthModel::Empirical {
            pmf,
            below_band_mass: None,
            above_band_mass: None,
            dropped_mass: None,
            above_band_artefact: None,
        }
    }

    #[test]
    fn lengths() {
        let mut rng = Stream::new(5, "len");
        assert_eq!(
            sample_length(&LengthModel::Fixed { value: 7 }, &mut rng).ok(),
            Some(7)
        );
        let tn = LengthModel::TruncatedNormal {
            mean: 60.0,
            sd: 27.5,
            min: 20,
            max: 130,
        };
        let un = LengthModel::Uniform { min: 10, max: 26 };
        let pmf = BTreeMap::from([("3".to_owned(), 1.0), ("12".to_owned(), 3.0)]);
        let emp = pmf_model(pmf);
        let mut twelves = 0;
        for _ in 0..4000 {
            let x = sample_length(&tn, &mut rng).expect("tn");
            assert!((20..=130).contains(&x));
            assert!((10..=26).contains(&sample_length(&un, &mut rng).expect("un")));
            let e = sample_length(&emp, &mut rng).expect("emp");
            assert!(e == 3 || e == 12);
            twelves += i32::from(e == 12);
        }
        assert!((2800..3200).contains(&twelves));
        assert_eq!(length_support(&tn), Ok(vec![(20, 130)]));
        assert_eq!(
            length_support(&emp),
            Ok(vec![(12, 12), (3, 3)]),
            "string key order"
        );
        let zero = BTreeMap::from([("5".to_owned(), 0.0), ("6".to_owned(), 1.0)]);
        let zero = pmf_model(zero);
        assert_eq!(length_support(&zero), Ok(vec![(6, 6)]));
        let none = BTreeMap::from([("5".to_owned(), 0.0)]);
        assert!(length_support(&pmf_model(none)).is_err());
        let bad = pmf_model(BTreeMap::from([("x".to_owned(), 1.0)]));
        assert!(length_support(&bad).is_err());
        assert!(sample_length(&bad, &mut rng).is_err());
        let impossible = LengthModel::TruncatedNormal {
            mean: 0.0,
            sd: 0.1,
            min: 50,
            max: 60,
        };
        assert!(sample_length(&impossible, &mut rng).is_err());
    }

    /// A single-length pack may move from uniform{N,N} to a one-bin pmf {N: 1}: both draw one
    /// u64, so the stream (and every byte simulated after it) stays the same.
    #[test]
    fn one_bin_pmf_draws_like_uniform_n_n() {
        let un = LengthModel::Uniform { min: 12, max: 12 };
        let emp = pmf_model(BTreeMap::from([("12".to_owned(), 1.0)]));
        let (mut a, mut b) = (Stream::new(9, "len"), Stream::new(9, "len"));
        for _ in 0..100 {
            assert_eq!(sample_length(&un, &mut a).ok(), Some(12));
            assert_eq!(sample_length(&emp, &mut b).ok(), Some(12));
        }
        assert_eq!(a.next_u64(), b.next_u64());
    }
}
