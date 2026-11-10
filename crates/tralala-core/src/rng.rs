//! Seed derivation and the only random streams in tralala.
//!
//! `derive_seed(master, path) = u64_le(SHA-256("tralala/1\0" || master_le || path)[0..8])`.
//! Each stream is a fresh ChaCha8 generator. Distributions are hand-rolled and pinned by test
//! vectors so a fixed seed gives the same output across dependency bumps.

/// Derive the seed of one named stream, e.g. `hap/1/len/vntr` or `reads/pbsim3/hap2/rep0`.
#[must_use]
pub fn derive_seed(master: u64, path: &str) -> u64 {
    let _ = (master, path);
    todo!("agent core-engine")
}

/// A deterministic random stream (ChaCha8).
#[derive(Debug, Clone)]
pub struct Stream {
    inner: rand_chacha::ChaCha8Rng,
}

impl Stream {
    /// Stream for `path` under `master`.
    #[must_use]
    pub fn new(master: u64, path: &str) -> Self {
        let _ = (master, path);
        todo!("agent core-engine")
    }

    pub fn next_u64(&mut self) -> u64 {
        let _ = &mut self.inner;
        todo!("agent core-engine")
    }

    /// Uniform in `[0, n)` without modulo bias; `n > 0`.
    pub fn below(&mut self, n: u64) -> u64 {
        let _ = n;
        todo!("agent core-engine")
    }

    /// Uniform in `[0, 1)` from 53 random bits.
    pub fn unit_f64(&mut self) -> f64 {
        todo!("agent core-engine")
    }

    /// Index drawn proportionally to non-negative `weights`; `None` if they sum to 0.
    pub fn categorical(&mut self, weights: &[f64]) -> Option<usize> {
        let _ = weights;
        todo!("agent core-engine")
    }

    /// Standard-normal draw scaled to `mean`, `sd`.
    pub fn normal(&mut self, mean: f64, sd: f64) -> f64 {
        let _ = (mean, sd);
        todo!("agent core-engine")
    }
}
