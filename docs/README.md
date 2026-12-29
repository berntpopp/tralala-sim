# Documentation

Find the guide or reference page for your task. See also the project [README](../README.md),
[contributing guide](../CONTRIBUTING.md), [security policy](../SECURITY.md), and
[`tools/` index](../tools/README.md).

## Guides

| Page | Purpose |
| --- | --- |
| [Locus packs](locus-pack.md) | Pack JSON schema, segments, allele classes, coordinates, and `fit-transitions` |
| [Adapters](adapters.md) | Built-in Illumina, HiFi, and ONT simulators, external templates, alignment, and threads |
| [Assays](assays.md) | Downstream `tralala-sim assay` modules (`orf-motif-score`, `pcr-digest-snapshot`) |
| [Examples](examples/) | Example Cas9 run config ([`puretarget_cas9.toml`](examples/puretarget_cas9.toml)) and cut sites |

## Reference and outputs

| Page | Purpose |
| --- | --- |
| [Run outputs](outputs.md) | `haplotypes.fa`, `truth.json`, `truth.vcf`, `catalogs/`, `manifest.tsv`, sweeps, SNPs, methylation, and libraries |
| [Tools index](../tools/README.md) | Paired release gates (`tools/gate/`), benchmark scorers, calibration scripts, and pack builders |

## Benchmarks and refereeing

| Page | Purpose |
| --- | --- |
| [Referee state](referee.md) | Pinned benchmark cells and paired gate verdicts across releases |
| [Benchmark overview](benchmark.md) | End-to-end caller benchmarks, realism checks, and spike-in runs |
| [Short-read benchmark](benchmark-short.md) | Short-read caller results, GC healing, and acceptance cells |
| [Long-read benchmark](benchmark-long.md) | Long-read caller results, ONT adaptive sampling, and repeat slip calibration |

## Architecture and proposals

| Page | Purpose |
| --- | --- |
| [Dependency ADRs](adr/) | Accepted dependency decisions ([0001](adr/0001-serde-serde-json.md)–[0008](adr/0008-flate2.md)) and [template](adr/0000-template.md) |
| [Proposals](proposals/) | Design notes for [gate 2 long-read sets](proposals/gate2-long-read-sets.md), [GC run damage](proposals/gc-run-damage.md), [real long-read](proposals/real-long-expansion-data.md), and [real short-read](proposals/real-short-expansion-data.md) holdouts |

Design proposals reflect planning-time decisions. Where a proposal differs from the code, the code
and guides take precedence. Every code change must follow [`CONTRIBUTING.md`](../CONTRIBUTING.md)
and [`AGENTS.md`](../AGENTS.md).
