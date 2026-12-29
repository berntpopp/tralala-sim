# tralala

**Truth-tracked diploid tandem-repeat haplotype and read simulator.**

tralala builds diploid haplotypes for tandem-repeat loci (STRs and VNTRs) from a run config, hands
each haplotype to a read simulator, and records exact truth for every read: which haplotype, which
repeat units and which variants it covers. It generalises
[MucOneUp](https://github.com/berntpopp/MucOneUp), which simulates only the MUC1 VNTR
(preprint: [doi:10.64898/2026.05.08.723876](https://doi.org/10.64898/2026.05.08.723876)), to any
locus described by a data-only locus pack.

> Status: v0.8.0 (pre-1.0). Simulated data only; not for clinical use.

## Install

From source (Rust toolchain pinned in `rust-toolchain.toml`):

```bash
cargo build --release --locked        # target/release/tralala-sim
make musl                             # static x86_64 musl binary
```

Release binaries (static musl, with `SHA256SUMS`) are attached to each GitHub Release, and a
container image is published to `ghcr.io/berntpopp/tralala-sim`. A bioconda recipe is in preparation
(`conda/recipe/`).

## Smoke test (no external tools)

```bash
make smoke
```

This builds the release binary and runs:

```bash
target/release/tralala-sim validate fixtures/toy/toy.pack.json
target/release/tralala-sim simulate fixtures/toy/toy.run.toml
```

The toy run uses the built-in `native_basic` simulator, so it needs no NanoSim, PBSIM3 or ReSeq.

## Concepts

- **Locus packs** (`packs/<STRchive_ID>/pack.json`): JSON data that describes one region. No locus
  has code of its own. See [docs/locus-pack.md](docs/locus-pack.md).
- **Segments:** a region is an ordered list of `fixed`, `choice`, `repeat`, `array` and `reference`
  (a reference interval copied per build, for region packs) segments. A repeat is
  a Markov chain over repeat units, sampled conditioned on exact length and end state; a pure STR
  is a one-state self-loop.
- **Adapters:** read simulators. Built-in native simulators (`native_basic`, `native_illumina_pcrfree`,
  `native_illumina_capture`, `native_hifi`, `native_ont`, `native_ont_panel`) need no external tools;
  external simulators (`reseq2`, `pbsim3_*`, `nanosim`) and aligners (`bwa_mem*`, `minimap2_*`) are
  TOML command templates under `adapters/`. Each sees one haploid FASTA; tralala owns ploidy,
  coverage, seeds and truth. See [docs/adapters.md](docs/adapters.md).
- **Builds:** hg19, hg38 and T2T-CHM13 (or any other) are data: a reference FASTA in the run config
  and a coordinate block per pack. Flanks always come from the reference.

## Capabilities (v0.8.0)

| # | Area | Shipped |
|---|---|---|
| 1 | Validation | `tralala validate` checks locus packs, run configs (including sweep expansion), adapters (including native parameters) and aligners |
| 2 | Conditioned sampler | Exact-length conditioned Markov chain sampling, motif replacements (`allele_classes`), segmented and `array` loci, somatic mosaicism, and MucOneUp golden parity (G1–G5, G8–G9, G13–G16, G18) |
| 3 | Locus packs | 78 curated pathogenic STR/VNTR packs in `packs/` (plus `packs-region/` and `packs-stress/`) across hg19, hg38 and T2T-CHM13 |
| 4 | Libraries & artefacts | WGS, amplicon (PCR length bias + size selection), hybrid capture (`probes`), Cas9 targeted/off-target (`guides`/`cuts`), genome `background` / `background_snps` / `background_alleles`, stutter, chimeras, adaptive sampling, paralogs, haplotags and parameter sweeps |
| 5 | Adapters & alignment | Built-in calibrated native Illumina PCR-free/capture, PacBio HiFi and ONT R10.4.1 adapters; external ReSeq2, PBSIM3 and NanoSim templates; region- and genome-mode alignment (`bwa mem`, `minimap2`) with SAM lifting |
| 6 | Truth & catalogues | Per-read `manifest.tsv`, `truth.json`, `truth.vcf`, wildtype twins, and caller catalogues (ExpansionHunter, TRGT, LongTR, straglr, strkit); see [docs/outputs.md](docs/outputs.md) |
| 7 | Assays & fitting | `tralala assay` (ORF/toxic-protein score, PCR–digest–SNaPshot; [docs/assays.md](docs/assays.md)) and `tralala fit-transitions` ([docs/locus-pack.md](docs/locus-pack.md#fitting-a-chain-from-observed-alleles)) |
| 8 | Determinism & packaging | Thread-count-invariant byte-identical output, static musl binary, distroless container image, `CITATION.cff`, and bioconda staging recipe (`conda/recipe/`) |

Full design notes and roadmap: [.planning/design/roadmap.md](.planning/design/roadmap.md).

## Development

`make help` lists every target; `make check` is the fast gate. Rules for contributors and agents
are in [AGENTS.md](AGENTS.md).

## Citation

See [CITATION.cff](CITATION.cff). Until a tralala paper exists, please cite the MucOneUp preprint
(doi:10.64898/2026.05.08.723876).

## Licence

- **Code:** MIT ([LICENSE](LICENSE)).
- **Pack data** (`packs/`): CC BY 4.0 ([LICENSE-DATA](LICENSE-DATA)).

Locus data derived from STRchive (https://strchive.org, https://github.com/dashnowlab/STRchive,
version 2.28.0, commit 84a798a) by Harriet Dashnow et al., licensed under CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/). Modified by tralala: fields remapped to the
tralala locus-pack schema and supplemented with other sources. Cite: Hiatt L. et al.,
Genome Medicine 2025, doi:10.1186/s13073-025-01454-4.
