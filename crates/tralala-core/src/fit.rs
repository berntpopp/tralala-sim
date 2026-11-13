//! Fit a repeat segment's first-order chain from observed unit chains (`tralala fit-transitions`).
//!
//! Maximum likelihood: start and transition weights are normalised counts, `end_states` is the set
//! of observed last units. An optional pseudocount is added to every transition between observed
//! states (never to `start`). The result is checked with the conditioned sampler's backward table:
//! every observed length must be reachable.

use std::collections::{BTreeMap, BTreeSet};

use crate::grammar::ChainSampler;
use crate::pack::{Chain, Weights};

/// A fitted chain and its fit statistics.
#[derive(Debug, Clone, PartialEq)]
pub struct Fit {
    pub chain: Chain,
    /// Number of chains (alleles) the fit used.
    pub alleles: usize,
    /// Natural-log likelihood of the input chains under the fitted start and transitions.
    pub log_likelihood: f64,
    /// Shortest and longest observed chain, in units.
    pub lengths: (u32, u32),
}

fn bad(reason: impl Into<String>) -> crate::Error {
    crate::Error::Fit(reason.into())
}

/// Parse one allele per line (blank lines and `#` comments skipped). With `raw = false` a line is
/// unit symbols separated by whitespace, commas or dashes (MucOneUp `1-2-3-...-9` works as is);
/// with `raw = true` it is a repeat sequence in the units' orientation, tiled by [`tile`].
pub fn parse(
    text: &str,
    units: &BTreeMap<String, String>,
    raw: bool,
) -> crate::Result<Vec<Vec<String>>> {
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let at = |e: crate::Error| match e {
            crate::Error::Fit(m) => bad(format!("line {}: {m}", i + 1)),
            other => other,
        };
        let chain = if raw {
            tile(units, line).map_err(at)?
        } else {
            let syms: Vec<String> = line
                .split(|c: char| c.is_whitespace() || matches!(c, ',' | '-' | '‐' | '–' | '—'))
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
                .collect();
            if let Some(s) = syms.iter().find(|s| !units.contains_key(*s)) {
                return Err(at(bad(format!("symbol {s:?} is not a unit of the pack"))));
            }
            syms
        };
        out.push(chain);
    }
    Ok(out)
}

/// Tile `seq` exactly into pack units. Errors when no tiling exists or when two tilings do.
pub fn tile(units: &BTreeMap<String, String>, seq: &str) -> crate::Result<Vec<String>> {
    let seq = seq.to_ascii_uppercase();
    let n = seq.len();
    // ways[i]: tilings of seq[..i], capped at 2; back[i]: the last unit of the first one found.
    let mut ways = vec![0u8; n + 1];
    let mut back: Vec<Option<(usize, &String)>> = vec![None; n + 1];
    ways[0] = 1;
    for i in 0..n {
        if ways[i] == 0 {
            continue;
        }
        for (sym, u) in units.iter().filter(|(_, u)| !u.is_empty()) {
            let j = i + u.len();
            if seq.get(i..j) == Some(u.as_str()) {
                ways[j] = (ways[j] + ways[i]).min(2);
                back[j].get_or_insert((i, sym));
            }
        }
    }
    match ways[n] {
        0 => {
            let reached = (0..=n).rev().find(|&i| ways[i] > 0).unwrap_or(0);
            Err(bad(format!(
                "sequence ({n} bp) does not tile into pack units (no unit matches at bp {reached})"
            )))
        }
        1 => {
            let mut out = Vec::new();
            let mut j = n;
            while let Some((i, sym)) = back[j] {
                out.push(sym.clone());
                j = i;
            }
            out.reverse();
            Ok(out)
        }
        _ => Err(bad(format!(
            "sequence ({n} bp) tiles into pack units in more than one way"
        ))),
    }
}

fn normalised(counts: &BTreeMap<String, f64>) -> Weights {
    let total: f64 = counts.values().sum();
    counts.iter().map(|(k, c)| (k.clone(), c / total)).collect()
}

/// Maximum-likelihood chain from non-empty `chains`, `pseudocount` on every transition between
/// observed units out of a unit that has an observed successor.
fn counted(chains: &[Vec<String>], pseudocount: f64) -> Chain {
    let mut start = BTreeMap::new();
    let mut trans: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
    let mut ends = BTreeSet::new();
    let mut states = BTreeSet::new();
    for c in chains {
        *start.entry(c[0].clone()).or_insert(0.0) += 1.0;
        ends.insert(c[c.len() - 1].clone());
        states.extend(c.iter().cloned());
        for w in c.windows(2) {
            let row = trans.entry(w[0].clone()).or_default();
            *row.entry(w[1].clone()).or_insert(0.0) += 1.0;
        }
    }
    if pseudocount > 0.0 {
        // Observed rows only: a unit never followed by another (a 3' cap) keeps no row, so the
        // conditioned sampler places it last and nowhere else.
        for row in trans.values_mut() {
            for b in &states {
                *row.entry(b.clone()).or_insert(0.0) += pseudocount;
            }
        }
    }
    Chain {
        start: normalised(&start),
        transitions: trans
            .iter()
            .map(|(a, r)| (a.clone(), normalised(r)))
            .collect(),
        end_states: ends.into_iter().collect(),
    }
}

/// Fit the chain of `segment` from `chains`; `pseudocount` must be finite and ≥ 0.
pub fn fit(segment: &str, chains: &[Vec<String>], pseudocount: f64) -> crate::Result<Fit> {
    if !pseudocount.is_finite() || pseudocount < 0.0 {
        return Err(bad(format!("pseudocount {pseudocount} must be >= 0")));
    }
    if chains.iter().any(Vec::is_empty) {
        return Err(bad("empty chain"));
    }
    let (Some(lo), Some(hi)) = (
        chains.iter().map(Vec::len).min(),
        chains.iter().map(Vec::len).max(),
    ) else {
        return Err(bad("no chains in input"));
    };
    let too_long = || bad(format!("chain of {hi} units is too long"));
    let lengths = (
        u32::try_from(lo).map_err(|_| too_long())?,
        u32::try_from(hi).map_err(|_| too_long())?,
    );

    let chain = counted(chains, pseudocount);

    let mut log_likelihood = 0.0;
    for c in chains {
        log_likelihood += chain.start[&c[0]].ln();
        for w in c.windows(2) {
            log_likelihood += chain.transitions[&w[0]][&w[1]].ln();
        }
    }

    let sampler = ChainSampler::new(segment, &chain, lengths.1)?;
    let observed: BTreeSet<u32> = chains
        .iter()
        .map(|c| u32::try_from(c.len()).unwrap_or(u32::MAX))
        .collect();
    if let Some(len) = observed.into_iter().find(|&l| !sampler.feasible(l)) {
        return Err(crate::Error::NoChainOfLength {
            segment: segment.to_owned(),
            length: len,
        });
    }
    Ok(Fit {
        chain,
        alleles: chains.len(),
        log_likelihood,
        lengths,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{Pack, Segment};
    use crate::rng::Stream;

    fn syms(s: &str) -> Vec<String> {
        s.split(' ').map(str::to_owned).collect()
    }

    fn units(pairs: &[(&str, &str)]) -> BTreeMap<String, String> {
        pairs
            .iter()
            .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
            .collect()
    }

    fn w(p: &[(&str, f64)]) -> Weights {
        p.iter().map(|(k, v)| ((*k).to_owned(), *v)).collect()
    }

    #[test]
    fn counts_pseudocount_and_likelihood() {
        let chains = [syms("A A B"), syms("A B"), syms("B B")];
        let f = fit("s", &chains, 0.0).expect("fit");
        assert_eq!(f.alleles, 3);
        assert_eq!(f.lengths, (2, 3));
        assert_eq!(f.chain.end_states, ["B"]);
        let p = |a: &str, b: &str| f.chain.transitions[a][b];
        assert!((f.chain.start["A"] - 2.0 / 3.0).abs() < 1e-12);
        assert!((p("A", "A") - 1.0 / 3.0).abs() < 1e-12);
        assert!((p("A", "B") - 2.0 / 3.0).abs() < 1e-12);
        assert!((p("B", "B") - 1.0).abs() < 1e-12);
        let (third, two_thirds) = ((1.0f64 / 3.0).ln(), (2.0f64 / 3.0).ln());
        // starts A, A, B; transitions A->A, A->B, A->B, B->B
        let ll = 2.0 * two_thirds + third + third + 2.0 * two_thirds;
        assert!((f.log_likelihood - ll).abs() < 1e-12);

        let s = fit("s", &chains, 1.0).expect("fit");
        assert!((s.chain.transitions["B"]["A"] - 1.0 / 3.0).abs() < 1e-12);
        assert_eq!(s.chain.start, f.chain.start, "no pseudocount on start");
        assert!(fit("s", &chains, -1.0).is_err());
        assert!(fit("s", &[], 0.0).is_err());
    }

    /// C only ever ends a chain: no row even with a pseudocount, so it is never sampled inside.
    #[test]
    fn pseudocount_keeps_a_cap_unit_last() {
        let capped = [syms("A B C"), syms("A A B C"), syms("B C")];
        let fitted = fit("s", &capped, 1.0).expect("fit");
        assert!(!fitted.chain.transitions.contains_key("C"));
        let sampler = ChainSampler::new("s", &fitted.chain, 8).expect("table");
        let mut rng = Stream::new(3, "fit/cap");
        for _ in 0..500 {
            let drawn = sampler.sample(8, &mut rng).expect("sample");
            assert_eq!(drawn.iter().position(|x| x == "C"), Some(7), "{drawn:?}");
        }
    }

    #[test]
    fn parse_and_tile() {
        let u = units(&[("c", "CAG"), ("a", "CAA"), ("x", "CA")]);
        let text = "# comment\nc,c-a\n\n c  c\n";
        assert_eq!(
            parse(text, &u, false).expect("parse"),
            [syms("c c a"), syms("c c")]
        );
        let e = parse("c\nc q\n", &u, false)
            .expect_err("unknown")
            .to_string();
        assert!(e.contains("line 2") && e.contains("\"q\""), "{e}");
        assert_eq!(tile(&u, "cagcaacag").expect("tile"), syms("c a c"));
        let e = tile(&u, "CAGCTT").expect_err("no tiling").to_string();
        assert!(e.contains("bp 3"), "{e}");
        let amb = units(&[("c", "CAG"), ("cc", "CAGCAG")]);
        assert!(tile(&amb, "CAGCAG").is_err());
        assert_eq!(parse("CAGCAA\n", &u, true).expect("raw"), [syms("c a")]);
    }

    /// No end states: the conditioned sampler is the plain Markov chain, so the MLE is consistent.
    #[test]
    fn round_trip_unconditioned() {
        let truth = Chain {
            start: w(&[("A", 0.7), ("B", 0.3)]),
            transitions: BTreeMap::from([
                ("A".to_owned(), w(&[("A", 0.8), ("B", 0.15), ("C", 0.05)])),
                ("B".to_owned(), w(&[("A", 0.5), ("B", 0.5)])),
                ("C".to_owned(), w(&[("A", 1.0)])),
            ]),
            end_states: Vec::new(),
        };
        let sampler = ChainSampler::new("s", &truth, 40).expect("table");
        let mut rng = Stream::new(7, "fit/round-trip");
        let chains: Vec<_> = (0..3000)
            .map(|_| sampler.sample(40, &mut rng).expect("sample"))
            .collect();
        let f = fit("s", &chains, 0.0).expect("fit");
        for (a, row) in &truth.transitions {
            for (b, p) in row {
                let q = f.chain.transitions[a][b];
                assert!((q - p).abs() < 0.02, "{a}->{b}: {q} vs {p}");
            }
        }
        assert!((f.chain.start["A"] - 0.7).abs() < 0.03);
        assert_eq!(f, fit("s", &chains, 0.0).expect("refit"), "reproducible");
    }

    /// MUC1 (end state "9"): the refit keeps the pack's support, start, end and fixed rows.
    #[test]
    fn round_trip_muc1() {
        let text = include_str!("../../../packs/ADTKD_MUC1/pack.json");
        let pack: Pack = serde_json::from_str(text).expect("pack parses");
        let Some(Segment::Repeat { chain: truth, .. }) = pack.segments.into_iter().next() else {
            panic!("first MUC1 segment is the repeat");
        };
        let sampler = ChainSampler::new("vntr", &truth, 130).expect("table");
        let mut rng = Stream::new(11, "fit/muc1");
        let chains: Vec<_> = (0..2000)
            .map(|i| sampler.sample(20 + i % 111, &mut rng).expect("sample"))
            .collect();
        let f = fit("vntr", &chains, 0.0).expect("fit");
        assert_eq!(f.chain.start, truth.start);
        assert_eq!(f.chain.end_states, truth.end_states);
        assert_eq!(f.lengths, (20, 130));
        for (a, row) in &f.chain.transitions {
            for b in row.keys() {
                assert!(truth.transitions[a].contains_key(b), "new edge {a}->{b}");
            }
        }
        for a in ["1", "2", "4", "5", "7", "8"] {
            assert_eq!(f.chain.transitions[a], truth.transitions[a], "row {a}");
        }
    }
}
