# ADR 0005: rand_chacha

- **Status:** accepted
- **Date:** 2026-11-10
- **Crate:** rand_chacha — 0.10.0 (`default-features = false`; rand_core 0.10.1)
- **Licence:** MIT OR Apache-2.0
- **Last release:** 2026-02-02 (rand_core 2026-09-02)

## Decision
Use rand_chacha. ChaCha8 is the house RNG with a fully specified output stream; distributions are hand-rolled in `tralala-core::rng` and pinned by test vectors, so `rand` itself is not needed.

## Alternative rejected
rand_pcg 0.10.2 or a hand-rolled xoshiro256++ (smaller, but leaves the house pattern for no gain); `rand` distributions (outputs not guaranteed stable across major versions).

## Source
`.planning/research/05-rust-practice.md` §11 (crates.io API, 2026-11-10).
