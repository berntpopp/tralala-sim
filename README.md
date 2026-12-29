# tralala-sim

<p align="center">
  <a href="https://github.com/berntpopp/tralala-sim/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/tralala-sim/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="#license"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/tralala-sim/releases/tag/v0.8.0"><img src="https://img.shields.io/badge/version-v0.8.0-informational" alt="Version v0.8.0"></a>
</p>

**tralala-sim** is a pure-Rust tandem repeat simulator. It builds diploid haplotypes and sequencing
reads with known truth for short tandem repeats (STRs), interrupted repeats, motif switches,
degenerate coding repeats, and coding variable number tandem repeat (VNTR) frameshifts. It writes
per-read truth, `truth.vcf`, and caller catalogs.

> **Research use only.** tralala-sim is research software, not a medical device, and is not certified
> for clinical diagnostic use. It generates synthetic data for method development and benchmarking.
> See [SECURITY.md](SECURITY.md#intended-use).

## What it does

- **Known truth:** builds diploid haplotypes by Markov sampling conditioned on an exact length.
  Writes each read's origin (`manifest.tsv`), `truth.json`, `truth.vcf`, caller catalogs, and
  optional wildtype twins.
- **Curated packs:** ships 78 data-only clinical locus packs in [`packs/`](packs/) for pure and
  interrupted STRs, motif switches, degenerate coding repeats (`GCN`), and coding VNTR frameshifts
  on hg19, hg38, and T2T-CHM13.
- **Native and external adapters:** simulates PacBio HiFi, ONT, and Illumina (PCR-free or capture)
  reads, streamed in bounded chunks. ONT reads carry CpG methylation tags (`MM`/`ML`/`MN`) stamped
  after sequencing errors. Templates cover ReSeq2, PBSIM3, NanoSim, `bwa mem`, and `minimap2`.
- **Libraries and assays:** models WGS, hybrid capture, PCR amplicons, Cas9 targeting, somatic
  mosaicism, stutter, and paralogs. Also runs parameter sweeps and downstream scoring
  (`tralala-sim assay`).
- **Benchmark gates:** ships paired tests in [`tools/gate/`](tools/gate/) that check repeat callers
  against synthetic and real truth sets. Invalid input never counts as a pass.
- **Pure Rust and deterministic:** compiles with `#![forbid(unsafe_code)]` and uses SHA-256-seeded
  random streams, so output is byte-identical at any thread count.

## Quick start

Pull the GHCR container image, download a static Linux musl binary from
[GitHub Releases](https://github.com/berntpopp/tralala-sim/releases), or build from source.

```bash
# Container image
docker pull ghcr.io/berntpopp/tralala-sim:0.8.0

# Or build from source (binary at target/release/tralala-sim)
cargo build --release --locked
```

From a clone of this repository, with `tralala-sim` on your `PATH`, validate the toy pack and
simulate reads with the built-in `native_basic` adapter (no external tools required):

```bash
tralala-sim validate fixtures/toy/toy.pack.json
tralala-sim simulate fixtures/toy/toy.run.toml
```

`make smoke` builds the binary and runs the toy workflow. Run `tralala-sim --help` for all
subcommands and options.

## Documentation

| Guide | Purpose |
| --- | --- |
| [Documentation index](docs/README.md) | Full map of guides, outputs, benchmarks, and architecture records |
| [Adapters, outputs, and assays](docs/adapters.md) | Read simulators, alignment, [run outputs](docs/outputs.md), and [assays](docs/assays.md) |
| [Locus packs](docs/locus-pack.md) | Pack JSON schema, segments, allele classes, and fitting transition chains |
| [Benchmarks](docs/benchmark.md) | Overview, [short-read](docs/benchmark-short.md) and [long-read](docs/benchmark-long.md) results, and [release gate results](docs/referee.md) |
| [Dependency decisions](docs/adr/) | Dependency ADRs, [proposals](docs/proposals/), and the [`tools/` index](tools/README.md) |

## Contributing and citing

See [CONTRIBUTING.md](CONTRIBUTING.md) for build checks and pull request guidelines,
[CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) for community standards, and [SECURITY.md](SECURITY.md) for
private vulnerability reporting.

If you use tralala-sim in your work, cite the software and the MucOneUp preprint, both listed in
[`CITATION.cff`](CITATION.cff).

## License

- **Code:** licensed under the [MIT License](LICENSE).
- **Locus packs:** curated packs in [`packs/`](packs/) are licensed under CC BY 4.0 with upstream
  attributions in [`LICENSE-DATA`](LICENSE-DATA).
