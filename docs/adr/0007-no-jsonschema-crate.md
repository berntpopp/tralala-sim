# ADR 0007: No JSON Schema crate in the binary

- **Status:** accepted
- **Date:** 2026-11-10
- **Crate:** none (rejected: jsonschema 0.61.0)
- **Licence:** n/a (jsonschema is MIT)
- **Last release:** jsonschema 0.61.0, 2026-11-08

## Decision
`tralala validate` uses serde types with `deny_unknown_fields` plus a hand-written `validate()` for the
semantic rules (probabilities sum to 1, motif alphabet, coordinates in range) and the schema's
string `pattern`s, ported by hand as std char-class checks with ECMA semantics (ASCII digits, strict
`$`). The schema spells digits `[0-9]` so Python agrees; only `$` differs (Python's `re` also
matches before a final newline), and Rust is the stricter side. The committed
`schemas/*.schema.json` serve external users and are checked in CI and `make schemas` with Python
`jsonschema==4.26.0` (`.planning/research/tools/validate_pack.py`), which is also the executable
specification the Rust port follows.

## Alternative rejected
The `jsonschema` crate: its default features (`resolve-http`, `resolve-file`, `tls-aws-lc-rs`, `idna`)
pull in reqwest, tokio and rustls, and even without them it needs fancy-regex, ahash, uuid-simd and
more. Too heavy for a 33-crate static binary. Revisit if users need schema-exact error messages from
the binary itself.

## Source
`.planning/research/05-rust-practice.md` §7 and §11 (crates.io dependencies API, 2026-11-10).
