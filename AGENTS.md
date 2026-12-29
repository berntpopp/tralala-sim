# AGENTS.md

Source of truth for humans and coding agents working on tralala. `CLAUDE.md` only imports this file.

tralala is a config-driven, truth-tracked diploid tandem-repeat haplotype and read simulator,
written in Rust (edition 2024, toolchain pinned in `rust-toolchain.toml`, which is also the MSRV).

## Hard rules

1. **Pure core.** `tralala-core` does no file, process, env or clock access and starts no threads.
   All I/O and external processes live in the `tralala` binary crate.
2. **Determinism.** The same config and seed give byte-identical output, for any `--threads`.
   All randomness comes from `rng::Stream` (ChaCha8, seeds derived by SHA-256 from the run seed).
   Iterate `BTreeMap`, never `HashMap`, wherever order reaches output.
3. **Data-only loci.** No locus names (`MUC1`, `HTT`, ...) in code outside tests and fixtures.
   A new locus is a pack in `packs/`; a new simulator is a TOML file in `adapters/`.
4. **Dependency policy.** The workspace dependencies are fixed: serde, serde_json, toml, thiserror,
   sha2, rand_chacha, lexopt, flate2 (miniz_oxide backend, binary only). Adding one needs an ADR in `docs/adr/` (licence, version, last
   release, justification, rejected alternative) and must pass `cargo deny check`. Prefer std.
5. **Synthetic data only.** Public reference sequence snippets are fine. Never commit data from real
   individuals or patients.
6. **Ponytail comments.** Every deliberate shortcut gets `// ponytail: <limit>; upgrade: <path>`
   (or `# ponytail:` in shell/YAML). Never cut validation, error handling, determinism or tests.
7. **Hard errors, no silent fallbacks.** Invalid packs, configs or adapters, and failed external
   simulators, stop the run with a clear message. Nothing falls back to liftover or defaults.
8. **Files stay under 700 lines** (`scripts/check.sh loc`); opt out only with `// loc-allow: <reason>`.

## Common commands

The root Makefile targets are the stable interface; CI runs the same `scripts/check.sh` steps.

```bash
make help          # list targets
make check         # fast gate: fmt lint loc test (run before every push)
make check-full    # + doctest docs shear typos deny schemas (before a PR)
make test          # nextest
make lint          # clippy -D warnings
make fmt           # cargo fmt --all
make deny          # cargo-deny
make cov           # coverage with a line floor
make schemas       # validate packs and fixtures (python3 + jsonschema)
make smoke         # end-to-end toy run, no external tools
make musl          # static x86_64 musl binary
make image         # container image; make image-scan adds hadolint + trivy
make release-patch # or release-minor / release-major: bump, commit, tag vX.Y.Z
```

Golden files are re-blessed with `TRALALA_BLESS=1 make test`.
Commits follow Conventional Commits (`feat:`, `fix:`, `docs:`, `ci:`, `chore:` ...).

## Repo map

| Path | Contents |
|---|---|
| `crates/tralala-core/` | pure library: packs, configs, grammar sampler, alleles, library model, truth, adapter trait, RNG |
| `crates/tralala/` | binary: CLI, file I/O, run orchestration, external command adapters |
| `packs/` | locus packs (JSON data, CC BY 4.0, see `LICENSE-DATA`) |
| `schemas/` | JSON Schemas (locus pack) |
| `adapters/` | simulator command templates (TOML) |
| `fixtures/` | small synthetic test fixtures (< 200 KB), including `fixtures/toy/` |
| `docs/` | user docs and `docs/adr/` (one ADR per dependency) |
| `scripts/check.sh` | every quality gate |
| `tools/` | pack validator (`validate_pack.py`), benchmark/gate scripts, and Python unit tests |
| `conda/recipe/` | staging copy of the bioconda recipe |
| `.planning/` | design records (`design/`) and research (`research/`; excluded from release archives via `.gitattributes`) |
