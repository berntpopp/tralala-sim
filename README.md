# tralala-sim

<p align="center">
  <a href="https://github.com/berntpopp/tralala-sim/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/tralala-sim/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="#license"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/tralala-sim/releases/tag/v0.8.0"><img src="https://img.shields.io/badge/version-v0.8.0-informational" alt="Version v0.8.0"></a>
</p>

**tralala-sim** is a pure-Rust, truth-tracked diploid tandem-repeat haplotype and read simulator.
It models short tandem repeats (STRs), interrupted repeats, motif switches, degenerate coding repeats,
and coding variable number tandem repeat (VNTR) frameshifts, writing per-read truth, `truth.vcf`, and
caller catalogues.

> **Research use only.** tralala-sim generates synthetic data for method development and benchmarking.
> It is not a medical device and is not certified for clinical diagnostic use. See
> [SECURITY.md](SECURITY.md#intended-use).

## What it does

- **Truth-tracked repeats and twins:** builds diploid haplotypes by exact-length conditioned Markov
  sampling and records per-read origins (`manifest.tsv`), `truth.json`, `truth.vcf`, caller
  catalogues, and optional wildtype twins.
- **78 curated clinical locus packs:** ships data-only packs in [`packs/`](packs/) covering pure and
  interrupted STRs, motif switches, degenerate coding repeats (`GCN`), and coding VNTR frameshifts
  across hg19, hg38, and T2T-CHM13.
- **Native and external adapters:** simulates PacBio HiFi, ONT (with post-error CpG `MM`/`ML`/`MN`
  methylation tags), and Illumina PCR-free or capture reads with bounded chunked streaming, plus
  external templates for ReSeq2, PBSIM3, NanoSim, `bwa mem`, and `minimap2`.
- **Libraries and assays:** models WGS, hybrid capture, PCR amplicons, Cas9 targeting, somatic
  mosaicism, stutter, paralogs, and parameter sweeps, with downstream scoring via `tralala-sim assay`.
- **Fail-closed benchmark gates:** ships paired referee and regression gates in
  [`tools/gate/`](tools/gate/) to evaluate repeat callers against synthetic and real truth sets.
- **Pure Rust and deterministic:** compiles with `#![forbid(unsafe_code)]`, zero `HashMap` or
  `HashSet` use, and SHA-256-seeded streams for thread-count-invariant, byte-identical output.

## Quick start

Pull the GHCR container image, download a static Linux musl binary from
[GitHub Releases](https://github.com/berntpopp/tralala-sim/releases), or build from source.

```bash
# Container image
docker pull ghcr.io/berntpopp/tralala-sim:0.8.0

# Or build from source (binary at target/release/tralala-sim)
cargo build --release --locked
```

Validate the bundled toy pack and run an end-to-end simulation with the built-in `native_basic`
adapter (no external tools required):

```bash
tralala-sim validate fixtures/toy/toy.pack.json
tralala-sim simulate fixtures/toy/toy.run.toml
```

Run `make smoke` to build and execute the toy workflow, or `tralala-sim --help` for all subcommands
and options.

## Documentation

| Guide | Purpose |
| --- | --- |
| [Documentation index](docs/README.md) | Full map of guides, outputs, benchmarks, and architecture records |
| [Adapters, outputs, and assays](docs/adapters.md) | Read simulators, alignment, [run outputs](docs/outputs.md), and [assays](docs/assays.md) |
| [Locus packs](docs/locus-pack.md) | Pack JSON schema, segments, allele classes, and fitting transition chains |
| [Benchmarks and refereeing](docs/referee.md) | Pinned referee cells, [short-read](docs/benchmark-short.md) and [long-read](docs/benchmark-long.md) benchmarks |
| [Architecture and tools](docs/adr/) | Dependency ADRs, [proposals](docs/proposals/), and the [`tools/` index](tools/README.md) |

## Contributing and citing

See [CONTRIBUTING.md](CONTRIBUTING.md) for build checks and pull request guidelines,
[CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) for community standards, and [SECURITY.md](SECURITY.md) for
private vulnerability reporting.

If you use tralala-sim in your work, cite it using [`CITATION.cff`](CITATION.cff).

## License

- **Code:** licensed under the [MIT License](LICENSE).
- **Locus packs:** curated packs in [`packs/`](packs/) are licensed under CC BY 4.0 with upstream
  attributions in [`LICENSE-DATA`](LICENSE-DATA).
