# ADR 0006: lexopt

- **Status:** accepted
- **Date:** 2026-11-10
- **Crate:** lexopt — 0.3.2
- **Licence:** MIT
- **Last release:** 2026-02-28

## Decision
Use lexopt. Zero dependencies; the CLI surface is tiny (`validate`, `simulate`, a few flags).

## Alternative rejected
clap 4.6.7 derive (richer help, ~10 more crates). Switch when there are more than 5 subcommands or completions are requested.

## Source
`.planning/research/05-rust-practice.md` §11 (crates.io API, 2026-11-10).
