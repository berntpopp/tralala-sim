# Documentation

New to tralala-sim? Start with the [installation and quick start](../README.md#installation).

## Guides

| Page | Read it to |
| --- | --- |
| [Locus packs](locus-pack.md) | Understand, write, and validate a pack, or fit a repeat model to observed alleles |
| [Adapters](adapters.md) | Choose a built-in or external read simulator, align reads, and set threads |
| [Assays](assays.md) | Score simulated downstream assays with `tralala-sim assay` |
| [Cas9 example](examples/puretarget_cas9.toml) | Adapt a Cas9-targeted run config and its [cut sites](examples/puretarget_cuts_hg38.bed) |

## Reference

| Page | Contents |
| --- | --- |
| [Run outputs](outputs.md) | Output files, plus settings for sweeps, SNPs, libraries, methylation, and somatic mosaicism |
| [Locus pack schema](../schemas/locus-pack.schema.json) | JSON Schema for `pack.json` |
| [Tools](../tools/README.md) | Benchmark gates, scorers, calibration scripts, and pack builders |
| [Changelog](../CHANGELOG.md) | Changes in each release |

## Benchmarks

| Page | Contents |
| --- | --- |
| [Overview](benchmark.md) | How to run the benchmarks, caller results, and read realism checks |
| [Short reads](benchmark-short.md) | Short-read caller results |
| [Long reads](benchmark-long.md) | Long-read caller results, ONT adaptive sampling, and repeat slips |
| [Release gates](referee.md) | Gate scripts, exit codes, and the simulated test sets used for each release |

## Design records

| Page | Contents |
| --- | --- |
| [Dependency decisions](adr/) | One record per dependency decision, and a [template](adr/0000-template.md) |
| [Long-read gate sets](proposals/gate2-long-read-sets.md) | Proposal: judge long reads on the built-in read models |
| [GC-run damage](proposals/gc-run-damage.md) | Proposal: model read damage in GC-rich repeats |
| [Real long-read expansions](proposals/real-long-expansion-data.md) | Proposal: public long-read data with validated expansions |
| [Real short-read expansions](proposals/real-short-expansion-data.md) | Proposal: public short-read data for a sealed test set |

Proposals record plans at the time of writing. Where a proposal and the code differ, trust the code.

## Project

- [Contributing](../CONTRIBUTING.md)
- [Workspace rules and repository map](../AGENTS.md)
- [Security policy](../SECURITY.md)
