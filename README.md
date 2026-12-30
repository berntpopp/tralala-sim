# tralala-sim

[![CI](https://github.com/berntpopp/tralala-sim/actions/workflows/ci.yml/badge.svg)](https://github.com/berntpopp/tralala-sim/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)
[![Version v0.9.1](https://img.shields.io/badge/version-v0.9.1-informational)](https://github.com/berntpopp/tralala-sim/releases/tag/v0.9.1)
[![MSRV 1.99](https://img.shields.io/badge/MSRV-1.99-orange)](#build-from-source)
[![Research use only](https://img.shields.io/badge/use-research%20only-lightgrey)](#disclaimer)

tralala-sim simulates tandem repeat haplotypes and sequencing reads, and records the true origin of
each simulated read. Use it to test repeat callers against a known answer. It is a clean-room,
pure-Rust program that forbids `unsafe` code. It generalizes
[MucOneUp](https://doi.org/10.64898/2026.05.08.723876), a simulator for the *MUC1* VNTR, to:

- short tandem repeats (STRs), pure or interrupted
- motif switches
- degenerate coding repeats, such as `GCN` polyalanine tracts
- frameshifts in coding variable number tandem repeats (VNTRs)

## Capabilities in v0.9.1

| Area | What you get |
| --- | --- |
| **Locus packs** | 78 curated clinical loci as [data-only JSON packs](docs/locus-pack.md). All cover hg38 and T2T-CHM13; 77 also cover hg19 (`NIID_NOTCH2NLC` does not) |
| **Truth** | Origin of each read, haplotype structure, `truth.vcf`, and catalogs for repeat callers ([run outputs](docs/outputs.md)) |
| **Reads** | Built-in Illumina, PacBio HiFi, and ONT models; templates for ReSeq2, PBSIM3, and NanoSim ([adapters](docs/adapters.md)) |
| **Libraries** | Whole genome, hybrid capture, PCR amplicon, Cas9-targeted, and ONT adaptive sampling |
| **Pedigrees** | `[pedigree]` simulates families across generations. Children inherit flank SNPs identical by descent (IBD) and keep *FMR1* `AGG` interruptions unless you configure their loss ([fields](crates/tralala-core/src/pedigree.rs)) |
| **Somatic instability** | Optional right-skewed expansion, dampened by repeat interruptions ([fields](crates/tralala-core/src/somatic.rs)) |
| **Methylation** | CpG `MM`/`ML`/`MN` tags on built-in ONT reads, added after sequencing errors so that they match the final bases |
| **Benchmark checks** | `realexp` (real expansions), `triomie` (Mendelian concordance), `wgsdiff` (call set identity), and `critic` (read realism). Invalid input exits with an error, never a pass ([tools](tools/README.md)) |
| **Determinism** | The same config and seed give SHA-256-identical output at any thread count with the built-in read models. External simulators [declare their own determinism](docs/adapters.md#shipped-external-adapters) |

## Installation

### Container

```bash
docker pull ghcr.io/berntpopp/tralala-sim:0.9.1
docker run --rm ghcr.io/berntpopp/tralala-sim:0.9.1 --help
```

The image contains tralala-sim only, without external simulators or aligners.

### Linux binary

Each [release](https://github.com/berntpopp/tralala-sim/releases) provides a static musl binary for
x86_64 Linux:

```bash
curl -fLO https://github.com/berntpopp/tralala-sim/releases/download/v0.9.1/tralala-sim-v0.9.1-x86_64-unknown-linux-musl
curl -fLO https://github.com/berntpopp/tralala-sim/releases/download/v0.9.1/SHA256SUMS
sha256sum -c SHA256SUMS
install -Dm755 tralala-sim-v0.9.1-x86_64-unknown-linux-musl ~/.local/bin/tralala-sim
```

### Build from source

You need Rust 1.99 or later ([rustup](https://rustup.rs/)).

```bash
git clone https://github.com/berntpopp/tralala-sim.git
cd tralala-sim
cargo build --release --locked
# Binary: target/release/tralala-sim
```

## Quick start

The toy example needs no external tools or reference genome. Run it from a clone of this repository,
with `tralala-sim` on your `PATH`:

```bash
tralala-sim validate fixtures/toy/toy.pack.json
tralala-sim simulate fixtures/toy/toy.run.toml
```

The run writes to `out/toy/`:

| Output | Contents |
| --- | --- |
| `haplotypes.fa` | Simulated haplotypes with flanking sequence |
| `truth.json`, `truth.vcf` | True alleles, in full and as VCF |
| `reads/` | FASTQ files, and a `*.manifest.tsv` with the origin of each read |
| `catalogs/` | Locus definitions for repeat callers |
| `provenance.json` | Seed, input hashes, and tool versions |

To simulate a clinical locus, choose a pack from [`packs/`](packs/) and set your reference FASTA in the
run config. [`toy.run.toml`](fixtures/toy/toy.run.toml) is a commented starting point.

## Documentation

| Guide | Read it to |
| --- | --- |
| [Documentation index](docs/README.md) | Find every guide and reference page |
| [Locus packs](docs/locus-pack.md) | Understand, write, and validate a pack |
| [Adapters](docs/adapters.md) | Choose a read simulator and align reads |
| [Run outputs](docs/outputs.md) | Interpret output files and configure libraries |
| [Assays](docs/assays.md) | Score simulated downstream assays |
| [Benchmarks](docs/benchmark.md) | See how repeat callers perform on simulated data |
| [Changelog](CHANGELOG.md) | See what changed in each release |

## Crates

| Crate | Purpose | Kind |
| --- | --- | --- |
| [`tralala-core`](crates/tralala-core/) | Locus packs, allele sampling, read models, and truth; no file access or threads | library |
| [`tralala`](crates/tralala/) | The `tralala-sim` command: file I/O, run orchestration, and external tools | binary |

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for build, test, and pull request
guidelines, and [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) for community standards. Report security
vulnerabilities privately, as described in [SECURITY.md](SECURITY.md). Never submit patient data.

## Citing

If you use tralala-sim in your work, cite both the software and the MucOneUp preprint.
[`CITATION.cff`](CITATION.cff) lists both in machine-readable form.

> Popp B, Saei H. *MucOneUp: A Simulation Framework for MUC1-VNTR Variant Benchmarking.* Preprint
> (2026). [doi:10.64898/2026.05.08.723876](https://doi.org/10.64898/2026.05.08.723876)

## License

The code is licensed under the [MIT License](LICENSE). The locus packs in [`packs/`](packs/) are
licensed under CC BY 4.0; [`LICENSE-DATA`](LICENSE-DATA) lists the upstream sources.

## Disclaimer

tralala-sim is for research use only. It generates synthetic data for method development and
benchmarking. It is not a medical device and is not certified for clinical diagnostic use. Do not use
its output for patient care. See [intended use](SECURITY.md#intended-use).
