# ADR 0001: serde + serde_json

- **Status:** accepted
- **Date:** 2026-11-10
- **Crate:** serde + serde_json — serde 1.0.229 (derive), serde_json 1.0.154 (`float_roundtrip`)
- **Licence:** MIT OR Apache-2.0
- **Last release:** 2026-07-18 (serde), 2026-10-11 (serde_json)

## Decision
Use serde + serde_json. Packs, configs, truth and provenance are nested JSON/TOML; derive plus `deny_unknown_fields` catches typos, and `float_roundtrip` keeps provenance floats bit-exact.

## Alternative rejected
A hand-rolled JSON mapper: far more code for nested packs, and no unknown-field checking.

## Source
`.planning/research/05-rust-practice.md` §11 (crates.io API, 2026-11-10).
