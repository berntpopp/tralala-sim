# 05 — Rust engineering practice for tralala

**Summary**
- References: the user's brief named a reference Rust repo as a placeholder that was never filled in. Per the user's later correction, this file uses three local Rust workspaces by the same author: **pulsar-sim** (primary; a deterministic diploid read simulator, the closest domain match), **PULSAR** and **ferrogram-pg**. Repo conventions (Makefile, AGENTS.md/CLAUDE.md, `.planning/`, pre-commit, gitleaks, hadolint, Trivy, CITATION.cff) come from **kidney-genetics-db**. ferrogram and fastVEP are not used.
- All three Rust repos share one house style, which tralala should copy almost verbatim: edition 2024, resolver 3, a pinned toolchain that is also the MSRV (1.99.1 / `rust-version = "1.99"`), the same `[workspace.lints]` (pedantic plus numeric and no-panic lints), the same `clippy.toml` budgets, `rustfmt.toml`, `deny.toml` and `.cargo/config.toml` aliases, and `scripts/check.sh` as the single gate.
- v0.1 needs **2 crates**: `tralala-core` (pure, no I/O) and `tralala` (the binary: CLI, file I/O, external-adapter process execution). pulsar-sim's separate io and score crates are not needed yet.
- Core dependencies (probed on crates.io, 2026-11-10): serde, serde_json, toml 1.x, thiserror, sha2 0.11, rand_chacha 0.10 (without `rand`), lexopt. The tree has 33 crates, passes `cargo deny check` with the house deny.toml, and builds a static-pie musl binary.
- Not in v0.1: clap, anyhow, the jsonschema crate (it pulls in reqwest, tokio and rustls by default), blake3, insta, criterion/divan, mdBook, release-plz, cargo-dist. Each has a named upgrade trigger.
- Release: plain `vX.Y.Z` tags via Makefile targets, as in kidney-genetics-db. A tag-triggered workflow builds the musl binary, SHA256SUMS and the GitHub Release. Zenodo archives the release from CITATION.cff. Bioconda uses a standard `{{ compiler('rust') }}` meta.yaml.

---

## 0. Evidence base

| Repo | Role | Key files read |
|---|---|---|
| `/home/bernt-popp/development/pulsar-sim` | primary Rust reference (deterministic diploid simulator) | `Cargo.toml:1-84`, `clippy.toml:1-21`, `rustfmt.toml:1-5`, `rust-toolchain.toml:1-5`, `deny.toml:1-45`, `.cargo/config.toml`, `.config/nextest.toml`, `scripts/check.sh`, `.github/workflows/ci.yml:1-27`, `AGENTS.md:1-17`, `crates/sim-cli/src/main.rs:21-190`, `crates/sim-core/src/config.rs:10,361-365,477-489`, `fixtures/MANIFEST.tsv` |
| `/home/bernt-popp/development/PULSAR` | second Rust reference (aligner, same layout) | `Cargo.toml:1-40`, `AGENTS.md:1-22`, `CLAUDE.md:1`, `CITATION.cff:1-23`; `clippy.toml`, `deny.toml` and `rustfmt.toml` are byte-identical to pulsar-sim's (checked with `diff`) |
| `/home/bernt-popp/development/ferrogram-pg` | third Rust reference (7-crate research workspace with JSON Schemas) | `Cargo.toml:1-74`, `clippy.toml:1-21`, `AGENTS.md`, `schemas/*.schema.json`, `crates/decon-data/src/loci.rs:212-215`, `crates/decon-cli/Cargo.toml` |
| `/home/bernt-popp/development/kidney-genetics-db` | repo conventions | `CLAUDE.md:1-5`, `AGENTS.md` ("Common Commands"), `Makefile:350-370,836-900`, `.pre-commit-config.yaml:1-5`, `.gitleaks.toml:1-9`, `.hadolint.yaml:1-6`, `.trivyignore`, `CITATION.cff:1-31`, `.zenodo.json`, `.github/workflows/{release,cd,gitleaks,trivy-security-scan}.yml`, `.planning/{specs,plans}` |

Gaps in the references, which tralala must not copy:
- pulsar-sim CI uses unpinned `actions/checkout@v4`, `dtolnay/rust-toolchain@master` and `Swatinem/rust-cache@v2` (`pulsar-sim/.github/workflows/ci.yml:17-22`). It also installs tools with `cargo install` on every run (line 25).
- PULSAR and ferrogram-pg have no `.github/` at all.
- None of the three Rust repos has a Makefile, release config, Dockerfile or conda recipe. Those parts are designed from kidney-genetics-db conventions and upstream docs.
- All three use the old `rand 0.8` / `rand_chacha 0.3` (`pulsar-sim/Cargo.toml:20-21`, `PULSAR/Cargo.toml:19-20`, `ferrogram-pg/crates/decon-cli/Cargo.toml`). Current is 0.10.

## 1. Workspace layout — how many crates

| Option | Crates | For | Against |
|---|---|---|---|
| A. One package, `src/lib.rs` + `src/main.rs` | 1 | least boilerplate | core purity (no fs/process I/O) depends on discipline, not on the dependency graph; CLI-only deps (lexopt) leak into library users |
| **B. core + bin** | **2** | the graph enforces a pure, deterministic core, which pulsar-sim and PULSAR both state as a rule (`pulsar-sim/AGENTS.md:15`, `PULSAR/AGENTS.md:15`); a later native simulator crate or Python binding depends only on core | one extra Cargo.toml |
| C. house DAG: core ← io ← score ← cli (pulsar-sim `Cargo.toml:3-8`) | 4 | matches pulsar-sim | v0.1 has no scoring and too little I/O to justify a separate crate |

**Recommendation: B.**
- `crates/tralala-core` (lib). Contents: config and locus-pack types (serde), pack validation, the Markov/grammar allele sampler, diploid haplotype assembly, coverage split, per-haplotype seed derivation, the amplicon length-bias model, truth-manifest types, the config fingerprint, and the `ReadSimulator` trait plus the declarative command-template *model* (pure data).
- `crates/tralala` (bin `tralala`). Contents: argument parsing, reading and writing files (FASTA/FASTQ/TSV/JSON), running external simulators via `std::process::Command` from the template, and writing provenance.
- The adapters live in the bin crate because they are process I/O. The trait lives in core, so native simulators can implement it later.
- `ponytail:` merge-io-into-bin. Split out `tralala-io` when a second consumer (a native simulator or a scorer) needs the readers and writers.
- Name the bin package `tralala`. The name is free on crates.io (API returned 404 on 2026-11-10) and not yet on bioconda (`recipes/tralala` 404). Keep `publish = false` until v1, as all three references do (`pulsar-sim/Cargo.toml:16`).

## 2. Edition, toolchain, MSRV

- `edition = "2024"`, `resolver = "3"`, as in all three references (`pulsar-sim/Cargo.toml:2,12`).
- `rust-toolchain.toml` with `channel = "1.99.1"`, components `rustfmt, clippy, llvm-tools-preview`, profile minimal. Copy `pulsar-sim/rust-toolchain.toml:1-5`.
- `rust-version = "1.99"`.
- MSRV policy: tralala ships an application, so the pinned toolchain *is* the MSRV. Bump both in one PR within one release of stable. This follows `pulsar-sim/rust-toolchain.toml:2`.
- No separate MSRV CI job: CI already builds with exactly that toolchain. Add a `cargo +<msrv> check` job only if `tralala-core` is ever published as a library.
- Bioconda risk: the conda-forge `rust` compiler is at 1.99.1 (anaconda.org API, 2026-11-10). conda-forge pinning lists `rust_compiler: rust` with no version cap (conda-forge-pinning `conda_build_config.yaml:130-132`), so the MSRV is buildable today. Do not bump MSRV ahead of conda-forge's `rust`.
- Local note: the user's default `rustc` outside these repos is 1.95.0. The pinned 1.99.1 is installed and used through `rust-toolchain.toml` (observed in the probe).

## 3. Lints

Copy `[workspace.lints]` from `pulsar-sim/Cargo.toml:33-73` with one change: `unsafe_code = "forbid"` instead of `"deny"`.
- The references use `deny` only so SIMD/mmap modules can opt in (`PULSAR/AGENTS.md:9`). tralala has no such need, and `forbid` cannot be overridden locally.
- Every crate opts in with `[lints] workspace = true`.
- Drop `undocumented_unsafe_blocks` and `multiple_unsafe_ops_per_block`; they are moot under `forbid`.

```toml
[workspace.lints.rust]
unsafe_code = "forbid"
missing_debug_implementations = "warn"
unreachable_pub = "warn"
unused_qualifications = "warn"
rust_2018_idioms = { level = "warn", priority = -1 }

[workspace.lints.clippy]
all = { level = "warn", priority = -1 }
pedantic = { level = "warn", priority = -1 }
module_name_repetitions = "allow"   # tralala_core::pack::PackError is fine
missing_errors_doc = "allow"
missing_panics_doc = "allow"
float_cmp = "deny"                  # probabilities, Markov weights
float_cmp_const = "deny"
integer_division = "warn"           # coverage split must round explicitly
allow_attributes_without_reason = "warn"
cast_possible_truncation = "warn"
cast_sign_loss = "warn"
cast_precision_loss = "warn"
lossy_float_literal = "warn"
too_many_lines = "warn"
too_many_arguments = "warn"
excessive_nesting = "warn"
cognitive_complexity = "warn"
fn_params_excessive_bools = "warn"
struct_excessive_bools = "warn"
unwrap_used = "warn"
expect_used = "warn"
panic = "warn"
todo = "warn"
unimplemented = "warn"
dbg_macro = "warn"
print_stdout = "warn"               # CLI writes through one explicit writer
print_stderr = "warn"
exit = "warn"
mem_forget = "warn"
rc_buffer = "warn"
```

- `clippy.toml`: copy `pulsar-sim/clippy.toml:1-21` verbatim. It allows unwrap/expect/panic/print in tests and disallows `std::env::set_var`/`remove_var`. Budgets: 60 lines per function, 5 params, nesting 6, cognitive complexity 15, max 2 bool params, max 3 bool struct fields.
- File length ≤ 700 lines, enforced by `step_loc` in `pulsar-sim/scripts/check.sh`.
- Local exceptions only via `#[expect(clippy::x, reason = "...")]`.
- CI runs clippy with `-D warnings` (`.cargo/config.toml` alias `lint`).

## 4. rustfmt

Copy `pulsar-sim/rustfmt.toml:1-5`: `style_edition = "2024"`, `newline_style = "Unix"`, `use_field_init_shorthand = true`, `use_try_shorthand = true`. These are stable options only, so formatting never needs nightly.

## 5. Error handling

| Style | Where seen | Verdict for tralala |
|---|---|---|
| `thiserror` enum in core | `pulsar-sim/crates/sim-core/src/config.rs:10-11` (`SimError`), `PULSAR/Cargo.toml:25` | **use in `tralala-core`** |
| `anyhow` in bin | none of the three references | **skip** |
| hand-rolled `impl Display + Error` | — | about 10 lines per variant set. thiserror costs almost nothing extra, because serde_derive already pulls in syn, quote and proc-macro2 (probe tree, §11) |

- Pattern: `main() -> ExitCode`, dispatch returns `Result<_, tralala_core::Error>`, print `Display` to stderr and return `ExitCode::FAILURE`. This mirrors `pulsar-sim/crates/sim-cli/src/main.rs:21-35`.
- Error variants must carry context: the file path, the pack field path and the adapter name, because users debug their packs and templates from these messages.
- Use distinct exit codes for "invalid config/pack" (2) and "external simulator failed" (3). Scripts and Snakemake rules can then tell the two apart (inferred value).
- `ponytail:` no anyhow. Add it only if the bin grows enough I/O glue that `map_err` boilerplate passes about 20 sites.

## 6. cargo-deny

Copy `pulsar-sim/deny.toml:1-45`. It is identical in PULSAR, and in substance in ferrogram-pg's AGENTS.md licence rule.
- `[advisories] yanked = "deny"`, `ignore = []`. Unmaintained and unsound advisories fail by default (cargo-deny 0.20.2).
- `[licenses] allow`: MIT, MIT-0, Apache-2.0, Apache-2.0 WITH LLVM-exception, BSD-2-Clause, BSD-3-Clause, ISC, Zlib, Unicode-3.0, CC0-1.0. All are permissive and compatible with distributing an MIT binary.
- **Drop `MPL-2.0` and `CDLA-Permissive-2.0`** from the house list until a dependency needs them. MPL-2.0 is file-level copyleft. It is compatible with an MIT binary, but carries source obligations the policy should approve explicitly.
- `[bans] wildcards = "deny"`, `multiple-versions = "warn"`, `deny = [{ crate = "openssl-sys" }]`.
- `[sources]`: crates.io only; unknown registries and git sources are denied.
- Probe result (scratch crate with the §11 dependency set, house deny.toml): `advisories ok, bans ok, licenses ok, sources ok`, no duplicate versions. Licences seen: MIT/Apache-2.0 duals, Unicode-3.0 (unicode-ident), BSD-2-Clause (zerocopy, as an alternative), Unlicense OR MIT (memchr).

## 7. Tests

| Layer | Tool | Recommendation |
|---|---|---|
| unit | `#[cfg(test)]` modules | yes |
| integration / CLI | `crates/tralala/tests/*.rs`, runs the built binary on `fixtures/` | yes |
| golden / snapshot | **hand-rolled**: run fixed configs with a fixed seed and compare output bytes (or their SHA-256) with committed fixtures; `TRALALA_BLESS=1` rewrites them | yes. Same pattern as pulsar-sim's committed seed-42 fixtures with a `MANIFEST.tsv` (`pulsar-sim/fixtures/MANIFEST.tsv:1-3`). insta 1.49.0 (Apache-2.0) adds review UX that byte goldens do not need. Fixtures stay < 200 KB (`pulsar-sim/AGENTS.md:7`) |
| property | seed-sweep loops using tralala's own RNG over N seeds | yes. Invariants: a sampled allele re-parses under its grammar; a pure STR (one self-loop state) yields only whole motif units; haplotype coverages sum to the target; truth coordinates map back into the haplotype |
| determinism | the same config gives byte-identical output with `--threads 1` and `--threads N`; the fingerprint is stable across runs | yes (`pulsar-sim/AGENTS.md:9`) |
| schema | validate committed JSON Schemas and example outputs with Python `jsonschema` in a test that skips when it is missing and fails under `TRALALA_REQUIRE_JSONSCHEMA=1` | yes, copying `ferrogram-pg/crates/decon-data/src/loci.rs:212-215`; zero Rust dependencies |
| runner | cargo-nextest 0.9.151 (`.cargo/config.toml` alias `t`, `.config/nextest.toml` `ci` profile with JUnit output) | yes, copy both files from pulsar-sim; doctests still run through `cargo test --doc` |

- `ponytail:` no proptest (1.12.0, MIT/Apache, MSRV 1.88, licence-OK) in v0.1. Add it as a dev-dependency when a failing case needs shrinking to be understood.
- Real-tool adapter tests (NanoSim, PBSIM3, ...) are opt-in: they `#[ignore]` unless the executable is on `PATH`. Default CI uses a tiny shell "simulator" fixture that copies its input to FASTQ. That exercises template expansion, seed passing and the haploid contract without third-party tools.

## 8. Benchmarks

**None in v0.1.** Record wall time and peak RSS in the provenance JSON, and keep a `make bench` target that times one fixed medium config (plain `time`/`/usr/bin/time -v`).

| Crate | Version / last release | Licence | Note |
|---|---|---|---|
| criterion | 0.8.2 / 2026-02-04 | Apache-2.0 OR MIT | standard, heavy dependency tree |
| divan | 0.1.21 / **2025-04-10** | MIT OR Apache-2.0 | no release in 19 months: a maintenance risk under the "no unmaintained crates" policy |

Upgrade trigger: the first optimisation PR that needs a microbenchmark. Use criterion then, as a dev-dependency only.

## 9. Docs

- rustdoc with `RUSTDOCFLAGS="-D warnings"` (`pulsar-sim/scripts/check.sh` `step_docs`, alias `docs`). Doc comments on all public core items.
- Prose lives in `docs/` as Markdown: `docs/locus-pack.md` (format reference), `docs/adapters.md` (command-template contract) and `docs/adr/NNNN-*.md` (one ADR per dependency, as the brief's dependency policy requires).
- No mdBook in v0.1. GitHub renders Markdown. Add mdBook when docs need a published site with search.
- AGENTS.md is the source of truth and CLAUDE.md is a thin bridge containing `@AGENTS.md` (`kidney-genetics-db/CLAUDE.md:1-5`, `PULSAR/CLAUDE.md:1`). Design records go in `.planning/` (`kidney-genetics-db/AGENTS.md`: `.planning/specs/` and `.planning/plans/` are durable design records).

## 10. CI, Makefile, hooks

**Makefile is the stable interface** (`kidney-genetics-db/AGENTS.md`, "root Makefile targets are the stable interface"). It is a thin wrapper over `scripts/check.sh`, which is copied from pulsar-sim. CI calls the same targets, so local green means CI green.

| Target | Runs |
|---|---|
| `make help` | lists targets |
| `make check` | `scripts/check.sh` fast: fmt, lint, loc, test |
| `make check-full` | adds doctest, docs, shear, typos, deny |
| `make cov` | `cargo llvm-cov --summary-only --fail-under-lines 90` (`pulsar-sim/scripts/check.sh` `step_cov`) |
| `make musl` | `cargo build --release --locked --target x86_64-unknown-linux-musl` |
| `make image` / `make image-scan` | docker build; hadolint; trivy image |
| `make release-patch|minor|major` | bump `Cargo.toml` and `CITATION.cff`, commit, annotated tag (`kidney-genetics-db/Makefile:853-900`) |
| `make release-verify` | Cargo.toml and CITATION.cff versions agree (`kidney-genetics-db/Makefile:836-851`) |

`.github/workflows/ci.yml` has one workflow with `permissions: contents: read`, `persist-credentials: false`, concurrency cancel on PRs, and timeouts.

| Job | Steps | When |
|---|---|---|
| lint | `rustup toolchain install` (reads rust-toolchain.toml, so no toolchain action is needed), rust-cache, `make` fmt/lint/docs/loc/shear | PR, main |
| test | nextest, doctest, golden and determinism tests | PR, main |
| deny | `cargo deny --locked check` | PR, main, weekly cron (new advisories against an unchanged lockfile) |
| coverage | `cargo llvm-cov nextest --lcov`, upload artifact | main and weekly (not per PR) |
| hygiene | typos, actionlint, zizmor, gitleaks, Conventional Commits PR title regex | PR |
| ci-ok | single required check; passes when every job succeeded or was skipped | always |

Pinned action SHAs (format `uses: owner/repo@<40-hex> # vX.Y.Z`):

| Action | Version | SHA | Source |
|---|---|---|---|
| actions/checkout | v7.0.1 | `3d3c42e5aac5ba805825da76410c181273ba90b1` | `kidney-genetics-db/.github/workflows/release.yml:17` |
| Swatinem/rust-cache | v2.9.3 | `d1527c8f67ef9af357290475d4af4b0fab8f12e0` | `gh api` latest release, 2026-11-10 |
| taiki-e/install-action (nextest, deny, llvm-cov, shear: prebuilt binaries instead of pulsar-sim's `cargo install`) | v2.90.3 | `cfdb7ed4ccc7c7dce37759eae89dc5674b469b39` | `gh api`, 2026-11-10 |
| gitleaks/gitleaks-action | v3.0.0 | `e0c47f4f8be36e29cdc102c57e68cb5cbf0e8d1e` | `kidney-genetics-db/.github/workflows/gitleaks.yml:22` |
| hadolint/hadolint-action | v3.5.0 | `06be81baf89a55ffd0e24b8f04a4185738dd3387` | `kidney-genetics-db/.github/workflows/cd.yml:31` |
| aquasecurity/trivy-action | v0.36.0 | `ed142fd0673e97e23eac54620cfb913e5ce36c25` | `kidney-genetics-db/.github/workflows/trivy-security-scan.yml:87` |
| softprops/action-gh-release | v3.0.3 | `efb35369e0ad2afab669f228072c1b0d510eae64` | `kidney-genetics-db/.github/workflows/release.yml:48` |
| orhun/git-cliff-action (optional) | v4.9.1 | `a9a95522b26fe6403f7bb24031f21fb573d0f5ff` | `gh api`, 2026-11-10 |

- Add `.github/dependabot.yml` for cargo and github-actions: weekly, 7-day cooldown, grouped minor/patch updates.
- pre-commit (`.pre-commit-config.yaml`): start from `kidney-genetics-db/.pre-commit-config.yaml:1-5` (gitleaks; bump from v8.24.2 to current at Phase 4). Add local hooks for `cargo fmt --check` and `typos`. Keep clippy and tests in `make check` / pre-push rather than pre-commit, for speed.
- `.gitleaks.toml`: allow-list paths `.planning/` and `Cargo.lock` (`kidney-genetics-db/.gitleaks.toml:1-9`).

## 11. Candidate crates for v0.1

All checked on crates.io API on 2026-11-10. "Ships" means compiled into the binary.

| Need | Choice | Version / last release | Licence | MSRV | Justification | Policy |
|---|---|---|---|---|---|---|
| (de)serialise config and packs | **serde** (derive) | 1.0.229 / 2026-07-18 | MIT OR Apache-2.0 | 1.56 | hand-rolling a TOML/JSON mapper for nested packs is far worse; `#[serde(deny_unknown_fields)]` catches typos in packs | OK |
| config and pack format | **toml** | 1.2.1 (TOML 1.1) / 2026-11-06 | MIT OR Apache-2.0 | 1.85 | human-edited configs; also gives a canonical serialisation for the fingerprint; pulsar-sim uses toml 0.8, move to 1.x | OK |
| provenance, truth JSON | **serde_json** | 1.0.154 / 2026-10-11 | MIT OR Apache-2.0 | 1.71 | enable `float_roundtrip` so floats in provenance round-trip bit for bit (`ferrogram-pg/crates/decon-cli/Cargo.toml`) | OK |
| library errors | **thiserror** | 2.0.21 / 2026-09-23 | MIT OR Apache-2.0 | 1.77 | house pattern; marginal dependency cost ~0 next to serde_derive | OK |
| CLI | **lexopt** | 0.3.2 / 2026-02-28 | MIT | none declared | zero dependencies; the CLI surface is tiny (`simulate <config>`, `validate <pack|config>`, `--seed`, `--out`, `--threads`, `--version`); avoids pulsar-sim's repeated hand-rolled "missing value for {flag}" code (`sim-cli/src/main.rs:86-190`) | OK |
| CLI (alt) | clap (derive) | 4.6.7 / 2026-09-14 | MIT OR Apache-2.0 | 1.85 | richer help and completions; ~10 more crates. `ponytail:` switch to clap when there are more than 5 subcommands or completions are requested | OK, deferred |
| RNG | **rand_chacha** (`default-features = false`) + its `rand_core` | 0.10.0 / 2026-02-02 (rand_core 0.10.1 / 2026-09-02) | MIT OR Apache-2.0 | 1.85 | ChaCha8 is the house RNG (`pulsar-sim/AGENTS.md:9`); fully specified output stream; cheap independent streams per haplotype via seed derivation | OK |
| RNG (alt) | rand_pcg / hand-rolled xoshiro256++ | 0.10.2 / 2026-04-11 | MIT OR Apache-2.0 | 1.85 | smaller, but leaves the house pattern; no gain | not chosen |
| distributions | **hand-rolled** in `tralala-core::rng` (uniform int by rejection, f64 from 53 bits, categorical over Markov rows, geometric/normal only if the length model needs them), pinned by test vectors | — | — | — | `rand`'s distribution outputs are not guaranteed identical across major versions (*inferred* from rand's portability policy; check the rand book at Phase 4). Owning roughly 60 lines keeps a fixed seed giving the same output across dependency bumps | OK |
| fingerprint and seed derivation | **sha2** | 0.11.1 / 2026-10-12 | MIT OR Apache-2.0 | 1.88 | house pattern (`pulsar-sim/crates/sim-core/src/config.rs:361-365, 477-489`); pure Rust; SHA-256 matches data-manifest, SHA256SUMS and bioconda checksums | OK |
| hashing (alt) | blake3 | 1.8.7 / 2026-08-20 | CC0-1.0 OR Apache-2.0 (OR with LLVM-exception) | none | faster, but its C/asm SIMD paths complicate static builds unless the `pure` feature is set; inputs are KB-sized, so speed does not matter | not chosen |
| JSON Schema validation | **none in the binary** | jsonschema 0.61.0 / 2026-11-08, MIT, MSRV 1.85 | — | — | default features `resolve-http`, `resolve-file`, `tls-aws-lc-rs` and `idna` pull in reqwest, tokio and rustls (crates.io dependencies API); even without them it needs fancy-regex, ahash, uuid-simd and others. Use serde types + `deny_unknown_fields` + a hand-written `validate()` for semantic rules (probabilities sum to 1, motif alphabet, coordinates in range). Commit `schemas/*.schema.json` for external users and check them in tests via Python (§7) | flag: jsonschema crate is too heavy for policy |
| schema generation | none (schemars 1.2.3, MIT, available) | — | — | — | write the schema by hand for v0.1; `ponytail:` generate it with schemars once pack types churn | deferred |
| gzip output | none in v0.1 | flate2 1.1.11 / 2026-11-06 | MIT OR Apache-2.0 | 1.67 | add with the pure-Rust `zlib-rs` backend (`pulsar-sim/Cargo.toml:19`) when an adapter emits `.fastq.gz` that tralala must parse | deferred |
| dev only | tempfile 3.27.0 (MIT OR Apache-2.0) | 2026-03-11 | | | temporary directories in CLI tests; or `std::env::temp_dir()` plus a unique name | optional |

- Probe of the shipped set (serde, serde_json, toml, thiserror, sha2, rand_chacha, lexopt): **33 unique crates**, no duplicate versions, all `cargo deny` checks pass. A release build of the empty `main` is 437 KB on glibc. `--target x86_64-unknown-linux-musl` produces a `static-pie linked` ELF (`ldd`: statically linked).
- Threads: use `std::thread::scope` over haplotypes and adapter runs; no rayon in v0.1.

## 12. Release automation and versioning

| Option | Fit |
|---|---|
| release-plz 0.4.3 | built around per-crate versions, crates.io publishing and release PRs; with `publish = false` it needs `git_only` workarounds and a PAT so release PRs trigger CI. Overkill for one binary |
| cargo-dist 0.34.0 | generates its own large release workflow and installers; useful for multi-OS binaries plus Homebrew/npm, which tralala does not need |
| **plain tags** | `make release-*` bumps, commits and tags (`kidney-genetics-db/Makefile:853-900`); a `v*` tag triggers `release.yml` (`kidney-genetics-db/.github/workflows/release.yml:1-53`) |

**Recommendation: plain tags.** On a `v*` tag, the release workflow:
1. Builds the musl binary with `--locked`, for x86_64 (aarch64 musl later).
2. Runs `tralala --version` and a smoke config.
3. Writes `SHA256SUMS`.
4. Creates the GitHub Release; tags with `-rc`/`-alpha`/`-beta` become prereleases (`kidney-genetics-db/.github/workflows/release.yml:53`).
5. Builds, hadolint-checks, Trivy-scans and pushes the container image.

- Versioning: SemVer, pre-1.0 (`0.y.z`). The locus-pack format and truth-manifest schema carry their **own** `format_version` fields, recorded in provenance. These, not the binary version, are the compatibility contract users depend on.
- Commits: Conventional Commits, enforced by a PR-title check (regex `^(feat|fix|perf|refactor|test|docs|ci|chore|build|revert)(\(scope\))?!?: `).
- Changelog: git-cliff 2.14.2 (`cliff.toml`, run in the release job or with `make changelog`). It replaces kidney-genetics-db's raw `git log` notes (`release.yml:22-45`) with grouped sections at the cost of one config file.
- `ponytail:` skip git-cliff and use the kidney-genetics-db notes step if a cliff.toml is unwanted.

## 13. Static musl binary

- Build with `rustup target add x86_64-unknown-linux-musl` then `cargo build --release --locked --target x86_64-unknown-linux-musl`. No C dependencies, so no musl-gcc or cross is needed (verified by the probe).
- Release profile: `lto = "fat"`, `codegen-units = 1`, `strip = "debuginfo"` (`pulsar-sim/Cargo.toml:81-84`).
- Use `panic = "abort"` only if no thread needs to survive a panic (inferred: fine for a CLI).
- musl's malloc is slow under heavy allocation. tralala builds KB–MB haplotypes and streams reads written by external tools, so this is unlikely to matter.
- `ponytail:` no mimalloc. Revisit if profiling shows allocator time.

## 14. CITATION.cff and Zenodo

- `CITATION.cff` with `type: software`, `version`, `date-released`, `license: MIT`, author ORCID 0000-0002-3679-1081 (`kidney-genetics-db/CITATION.cff:28-31`), `repository-code`, and `preferred-citation` pointing to the MucOneUp generalisation preprint (doi 10.64898/2026.05.08.723876) until a tralala paper exists.
- Add the Zenodo concept DOI after the first archived release (the pattern in `kidney-genetics-db/CITATION.cff:10,15-21`).
- Enable the Zenodo GitHub integration. Use **only CITATION.cff, no `.zenodo.json`**. Zenodo prefers `.zenodo.json` when both exist (per Zenodo's GitHub docs; *unverified* in this session), so carrying both, as kidney-genetics-db does, invites drift.
- `make release-verify` keeps the CITATION.cff version equal to Cargo.toml.

## 15. Container image

```dockerfile
# syntax=docker/dockerfile:1
FROM rust:1.99.1-alpine AS build          # or reuse the CI-built musl binary
WORKDIR /src
COPY . .
RUN cargo build --release --locked --target x86_64-unknown-linux-musl

FROM gcr.io/distroless/static-debian13:nonroot
COPY --from=build /src/target/x86_64-unknown-linux-musl/release/tralala /usr/local/bin/tralala
USER nonroot
ENTRYPOINT ["/usr/local/bin/tralala"]
```

- Distroless static over scratch: it provides CA certificates, `/etc/passwd` with `nonroot`, and tzdata. `static-debian13` exists (gcr.io tag list, 2026-11-10). Pin by digest at Phase 4.
- Caveat: the image contains only tralala. The external simulators (NanoSim, PBSIM3, ReSeq) are not inside it. Users needing those use bioconda or BioContainers images, or a separate "full" image, which is out of scope for v0.1.
- hadolint: `.hadolint.yaml` (`kidney-genetics-db/.hadolint.yaml:1-6`); the DL3008 ignore is not needed (no apt).
- Trivy: image and config scans with SARIF upload (`kidney-genetics-db/.github/workflows/trivy-security-scan.yml:87-133`); `.trivyignore` stays empty until a justified entry is needed.
- Bioconda's automatic BioContainers image covers most users. Keep the Dockerfile for the musl-only image.

## 16. Bioconda recipe

Shape taken from live bioconda Rust recipes `recipes/sylph/meta.yaml` and `recipes/skani/meta.yaml` (bioconda-recipes master, fetched 2026-11-10):

```yaml
{% set version = "0.1.0" %}
package: { name: tralala, version: {{ version }} }
source:
  url: https://github.com/berntpopp/tralala/archive/v{{ version }}.tar.gz
  sha256: <release tarball sha256>
build:
  number: 0
  run_exports:
    - {{ pin_subpackage('tralala', max_pin="x.x") }}   # bioconda lint expects run_exports
requirements:
  build:
    - {{ compiler('rust') }}
    - {{ stdlib('c') }}
    - cargo-bundle-licenses        # THIRDPARTY.yml for license_file (conda-forge practice, inferred)
  run:
    # optional: nanosim, pbsim3 ... only if adapters are declared hard deps; prefer leaving them optional
test:
  commands:
    - tralala --version
    - tralala validate --help
about:
  home: https://github.com/berntpopp/tralala
  license: MIT
  license_family: MIT
  license_file: [LICENSE, THIRDPARTY.yml]
  summary: Config-driven diploid truth-tracked tandem-repeat haplotype and read simulator
extra:
  additional-platforms: [linux-aarch64, osx-arm64]
  identifiers: [doi:10.64898/2026.05.08.723876]
```

`build.sh`:
```bash
#!/bin/bash -euo
export CARGO_HOME="$(pwd)/.cargo"
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
cargo install --locked --no-track --path crates/tralala --root "${PREFIX}"
```

- `--locked` is a deliberate change from sylph and skani, which omit it: it makes the conda build use the committed lockfile.
- Keep bioconda's build native (glibc), not musl. conda provides its own sysroot through `stdlib('c')`.

## 17. Proposed Phase 4 skeleton

```
tralala/
├── AGENTS.md                    # source of truth (hard rules: determinism, data-only loci, deps policy, synthetic data only)
├── CLAUDE.md                    # "@AGENTS.md" only
├── README.md
├── LICENSE                      # MIT
├── CITATION.cff
├── CHANGELOG.md                 # git-cliff output
├── Makefile                     # stable interface: help check check-full cov musl image image-scan release-*
├── Cargo.toml                   # workspace: resolver 3, [workspace.package], [workspace.dependencies], [workspace.lints], profiles
├── Cargo.lock                   # committed
├── rust-toolchain.toml          # 1.99.1
├── rustfmt.toml
├── clippy.toml
├── deny.toml
├── cliff.toml
├── _typos.toml
├── Dockerfile
├── .hadolint.yaml
├── .trivyignore                 # empty
├── .gitleaks.toml
├── .pre-commit-config.yaml      # gitleaks, cargo fmt --check, typos
├── .gitignore
├── .cargo/config.toml           # aliases lint / t / docs
├── .config/nextest.toml         # default + ci profiles
├── .github/
│   ├── dependabot.yml
│   └── workflows/
│       ├── ci.yml               # lint, test, deny, coverage, hygiene, ci-ok
│       └── release.yml          # v* tag: musl binary, SHA256SUMS, GH release, image + hadolint + trivy
├── scripts/check.sh             # from pulsar-sim; Makefile and CI call it
├── crates/
│   ├── tralala-core/
│   │   ├── Cargo.toml           # serde, toml, serde_json, thiserror, sha2, rand_chacha
│   │   └── src/
│   │       ├── lib.rs
│   │       ├── error.rs
│   │       ├── config.rs        # run config + canonical TOML + fingerprint
│   │       ├── pack.rs          # locus-pack types + validate()
│   │       ├── grammar.rs       # prefix/body/suffix + Markov sampler
│   │       ├── rng.rs           # seed derivation (sha2) + hand-rolled distributions + test vectors
│   │       ├── haplotype.rs     # diploid assembly
│   │       ├── coverage.rs      # diploid split + amplicon length bias
│   │       ├── truth.rs         # per-read truth manifest types
│   │       └── adapter.rs       # ReadSimulator trait + CommandTemplate model (pure)
│   └── tralala/
│       ├── Cargo.toml           # tralala-core, lexopt; [[bin]] tralala
│       ├── src/
│       │   ├── main.rs          # ExitCode, lexopt dispatch
│       │   ├── io.rs            # FASTA/FASTQ/TSV/JSON writers + readers
│       │   ├── run.rs           # orchestrate: config -> haplotypes -> adapters -> truth -> provenance
│       │   └── external.rs      # std::process execution of CommandTemplate adapters
│       └── tests/
│           ├── cli.rs           # validate/simulate end-to-end on fixtures
│           ├── golden.rs        # byte goldens, TRALALA_BLESS=1
│           └── determinism.rs   # threads 1 vs N, fingerprint stability
├── packs/
│   └── muc1/                    # first locus pack (data only) + provenance
├── adapters/                    # simulator command templates (TOML): nanosim, pbsim3, reseq, fake-copy (test)
├── schemas/                     # pack, config, truth, provenance JSON Schemas (validated in tests via python jsonschema)
├── fixtures/                    # < 200 KB, MANIFEST.tsv with seeds and provenance; fake-simulator.sh
├── docs/
│   ├── locus-pack.md
│   ├── adapters.md
│   └── adr/                     # 0001-serde-toml.md, 0002-thiserror.md, 0003-sha2.md, 0004-rand_chacha.md, 0005-lexopt.md
├── conda/recipe/{meta.yaml,build.sh}   # staging copy of the bioconda recipe
└── .planning/                   # design records (research/, design/, specs/, plans/)
```

Skipped in v0.1, each with an upgrade trigger above: clap, anyhow, proptest, insta, criterion, mdBook, release-plz, cargo-dist, jsonschema, schemars, flate2, rayon, mimalloc, aarch64-musl, a "full" container with simulators.
