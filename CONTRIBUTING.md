# Contributing to tralala-sim

This guide covers building and testing tralala-sim, the quality budgets every change must meet,
adding locus packs, and submitting pull requests. For workspace rules and architecture, see
[AGENTS.md](AGENTS.md) and the [documentation index](docs/README.md).

## Building and testing

The Rust toolchain is pinned in `rust-toolchain.toml` (Rust 1.99.1). The full quality gate also
requires `cargo-nextest`, `cargo-shear`, `cargo-deny`, `typos`, and Python 3 with `jsonschema`.

```bash
# Build a release binary (target/release/tralala-sim)
cargo build --release --locked

# Fast gate: fmt, clippy, file length, nextest
./scripts/check.sh fast        # or: make check

# Full gate: adds doctests, rustdoc, cargo-shear, typos, cargo-deny, schemas
./scripts/check.sh full        # or: make check-full

# Strict Python tool tests (stdlib only, warnings as errors)
python3 -W error -I -m unittest discover -s tools
```

For faster iteration on one crate:

```bash
cargo nextest run -p tralala-core
cargo nextest run -p tralala
```

`./scripts/check.sh full` must pass with zero warnings before every commit.

## Quality budgets

All library, CLI, and tool changes follow the rules in [AGENTS.md](AGENTS.md):

- **Pure Rust, zero C:** only approved workspace dependencies in `Cargo.toml` (adding one requires an
  ADR in `docs/adr/`; `cargo deny check` and `cargo shear` enforced).
- **No `unsafe`:** `unsafe_code = "forbid"` workspace-wide.
- **No `HashMap` or `HashSet`:** use `BTreeMap` or `BTreeSet` so iteration order is deterministic.
- **Size and complexity:** at most 60 lines per function, 700 lines per `.rs` file, and cognitive
  complexity 15.
- **No panics in production code:** zero `unwrap`, `expect`, `panic!`, `todo!`, `println!`,
  `eprintln!`, or float `==` outside tests.
- **Strict TDD:** write a failing test before implementing a fix or feature.
- **Determinism:** all randomness comes from SHA-256-seeded `rng::Stream` (ChaCha8), producing
  thread-count-invariant, byte-identical output.
- **Python tools:** standard library only under `tools/`, passing
  `python3 -W error -I -m unittest discover -s tools`.

## Adding a locus pack

Clinical locus packs live under `packs/` (licensed under CC BY 4.0; see
[`LICENSE-DATA`](LICENSE-DATA)). Follow [docs/locus-pack.md](docs/locus-pack.md) to author a pack and
validate it against `schemas/locus-pack.schema.json` (`make schemas`), or open a locus pack request
using the issue form.

## Test data

Use synthetic data or public reference snippets only. Never commit, attach, or paste patient data or
other identifiable sequencing data in code, tests, issues, or pull requests.

## Branch, commit, and changelog conventions

- Create feature branches off `main`.
- Format commit subjects and pull request titles using Conventional Commits
  (`feat(scope): summary`, `fix(scope): summary`, `docs: summary`), enforced by CI.
- End the subject with `(OUTPUT-CHANGING)` whenever simulated reads, truth files, or catalogues can
  change, and note validation results in the commit body.
- For user-visible changes, add one line under `## [Unreleased]` in `CHANGELOG.md`.

## Issues and pull requests

Use the GitHub issue forms for bug reports, feature requests, and locus pack requests.

Before opening a pull request:

1. `./scripts/check.sh full` passes with zero warnings.
2. `python3 -W error -I -m unittest discover -s tools` passes cleanly.
3. Tests cover the change, written before the implementation.
4. Output-changing commits are tagged `(OUTPUT-CHANGING)` with validation results in the description.
5. Affected documentation in `docs/` and `README.md` is updated.

Follow the [pull request template](.github/PULL_REQUEST_TEMPLATE.md).

## Code of conduct and security

Participation is governed by the [Contributor Covenant](CODE_OF_CONDUCT.md). Report security
vulnerabilities privately per [SECURITY.md](SECURITY.md), never in a public issue or pull request.
