# ADR 0003: thiserror

- **Status:** accepted
- **Date:** 2026-11-10
- **Crate:** thiserror — 2.0.21
- **Licence:** MIT OR Apache-2.0
- **Last release:** 2026-09-23

## Decision
Use thiserror. Typed library errors in `tralala-core` with near-zero cost next to serde_derive; the house pattern.

## Alternative rejected
anyhow (erases types in the library; deferred for the bin until `map_err` glue passes ~20 sites); hand-written `Display` impls.

## Source
`.planning/research/05-rust-practice.md` §11 (crates.io API, 2026-11-10).
