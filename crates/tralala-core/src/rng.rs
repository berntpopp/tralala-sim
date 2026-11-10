//! Seed derivation and the only random streams in tralala.
//!
//! `derive_seed(master, path) = u64_le(SHA-256("tralala/1\0" || master_le || path)[0..8])`.
//! Each stream is a fresh `ChaCha8` generator. Distributions are hand-rolled and pinned by test
//! vectors so a fixed seed gives the same output across dependency bumps.

use rand_chacha::ChaCha8Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use sha2::{Digest, Sha256};

/// Derive the seed of one named stream, e.g. `hap/1/len/vntr` or `reads/pbsim3/hap2/rep0`.
#[must_use]
pub fn derive_seed(master: u64, path: &str) -> u64 {
    let mut h = Sha256::new();
    h.update(b"tralala/1\0");
    h.update(master.to_le_bytes());
    h.update(path.as_bytes());
    let digest = h.finalize();
    let mut first = [0u8; 8];
    first.copy_from_slice(&digest[..8]);
    u64::from_le_bytes(first)
}

/// A deterministic random stream (`ChaCha8`).
#[derive(Debug, Clone)]
pub struct Stream {
    inner: ChaCha8Rng,
}

impl Stream {
    /// Stream for `path` under `master`.
    #[must_use]
    pub fn new(master: u64, path: &str) -> Self {
        Self {
            inner: ChaCha8Rng::seed_from_u64(derive_seed(master, path)),
        }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.inner.next_u64()
    }

    /// Uniform in `[0, n)` without modulo bias; `n > 0`.
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0, "below(0)");
        // Lemire's multiply-shift, rejecting the biased low zone.
        let threshold = n.wrapping_neg() % n;
        loop {
            let m = u128::from(self.next_u64()) * u128::from(n);
            #[expect(clippy::cast_possible_truncation, reason = "low 64 bits of a u128")]
            let low = m as u64;
            if low >= threshold {
                return (m >> 64) as u64;
            }
        }
    }

    /// Uniform in `[0, 1)` from 53 random bits.
    pub fn unit_f64(&mut self) -> f64 {
        #[expect(clippy::cast_precision_loss, reason = "a 53-bit value is exact in f64")]
        let top = (self.next_u64() >> 11) as f64;
        top / 9_007_199_254_740_992.0 // 2^53
    }

    /// Index drawn proportionally to non-negative `weights`; `None` if they sum to 0.
    pub fn categorical(&mut self, weights: &[f64]) -> Option<usize> {
        let total: f64 = weights.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            return None;
        }
        let r = self.unit_f64() * total;
        let mut cum = 0.0;
        for (i, &w) in weights.iter().enumerate() {
            cum += w;
            if w > 0.0 && r < cum {
                return Some(i);
            }
        }
        // Rounding can leave r == cum at the end: take the last positive weight.
        weights.iter().rposition(|&w| w > 0.0)
    }

    /// Standard-normal draw scaled to `mean`, `sd`.
    pub fn normal(&mut self, mean: f64, sd: f64) -> f64 {
        let u1 = 1.0 - self.unit_f64(); // (0, 1], so ln is finite
        let u2 = self.unit_f64();
        let z = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
        mean + sd * z
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pinned_vectors() {
        let mut s = Stream::new(42, "test");
        let got = [s.next_u64(), s.next_u64(), s.next_u64()];
        // Seed cross-checked with Python hashlib.sha256 (same byte layout).
        assert_eq!(derive_seed(42, "test"), 0x953c_026d_d66d_ebab);
        assert_eq!(
            got,
            [
                4_820_633_054_837_981_716,
                17_587_653_132_101_776_190,
                8_000_609_902_117_467_736
            ]
        );
    }

    #[test]
    fn streams_differ_by_path_and_master() {
        assert_ne!(derive_seed(42, "a"), derive_seed(42, "b"));
        assert_ne!(derive_seed(1, "a"), derive_seed(2, "a"));
    }

    #[test]
    fn distributions_sane() {
        let mut s = Stream::new(7, "dist");
        let n = 100_000;
        let mut counts = [0u32; 3];
        let (mut sum, mut sq, mut usum) = (0.0, 0.0, 0.0);
        for _ in 0..n {
            counts[usize::try_from(s.below(3)).unwrap_or(0)] += 1;
            let u = s.unit_f64();
            assert!((0.0..1.0).contains(&u));
            usum += u;
            let z = s.normal(10.0, 2.0);
            sum += z;
            sq += (z - 10.0) * (z - 10.0);
        }
        let nf = f64::from(n);
        for c in counts {
            assert!((f64::from(c) / nf - 1.0 / 3.0).abs() < 0.01);
        }
        assert!((usum / nf - 0.5).abs() < 0.01);
        assert!((sum / nf - 10.0).abs() < 0.03);
        assert!(((sq / nf).sqrt() - 2.0).abs() < 0.03);

        let w = [0.0, 1.0, 3.0, 0.0];
        let mut cat = [0u32; 5];
        for _ in 0..n {
            cat[s.categorical(&w).unwrap_or(4)] += 1;
        }
        assert_eq!((cat[0], cat[3], cat[4]), (0, 0, 0));
        assert!((f64::from(cat[2]) / nf - 0.75).abs() < 0.01);
        assert_eq!(s.categorical(&[0.0, 0.0]), None);
        assert_eq!(s.categorical(&[]), None);
        assert_eq!(s.below(1), 0);
    }
}
