//! Structure sampling: lengths, conditioned Markov unit chains, choices and allele classes.
//!
//! The conditioned sampler (architecture.md §3) draws a chain from the Markov distribution
//! conditioned on exactly `L` units and on ending in an end state, via a backward table
//! `B[1][s] = [s ∈ E]`, `B[n][s] = Σ_t T[s][t]·B[n−1][t]`. No forbidden transition can occur.

use crate::pack::{Chain, LengthModel};
use crate::rng::Stream;

/// Precomputed backward table for one chain up to `max_len` units.
#[derive(Debug, Clone)]
pub struct ChainSampler {
    segment: String,
}

impl ChainSampler {
    /// Build the table; `max_len` is the largest length that will be requested.
    pub fn new(segment: &str, chain: &Chain, max_len: u32) -> crate::Result<Self> {
        let _ = (chain, max_len);
        Ok(Self { segment: segment.to_owned() })
    }

    /// `true` when at least one chain of exactly `len` units ends in an end state.
    #[must_use]
    pub fn feasible(&self, len: u32) -> bool {
        let _ = len;
        todo!("agent core-engine")
    }

    /// Sample a chain of exactly `len` units; [`crate::Error::NoChainOfLength`] when infeasible.
    pub fn sample(&self, len: u32, rng: &mut Stream) -> crate::Result<Vec<String>> {
        let _ = (len, rng, &self.segment);
        todo!("agent core-engine")
    }
}

/// Draw a unit count from a length model.
pub fn sample_length(model: &LengthModel, rng: &mut Stream) -> crate::Result<u32> {
    let _ = (model, rng);
    todo!("agent core-engine")
}

/// Smallest and largest unit count the model can produce.
#[must_use]
pub fn length_support(model: &LengthModel) -> (u32, u32) {
    let _ = model;
    todo!("agent core-engine")
}
