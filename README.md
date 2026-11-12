# tralala

**Truth-tracked diploid tandem-repeat haplotype and read simulator.**

tralala builds diploid haplotypes for tandem-repeat loci (STRs and VNTRs) from a run config, hands
each haplotype to a read simulator, and records exact truth for every read: which haplotype, which
repeat units and which variants it covers. It generalises
[MucOneUp](https://github.com/berntpopp/MucOneUp), which simulates only the MUC1 VNTR
(preprint: [doi:10.64898/2026.05.08.723876](https://doi.org/10.64898/2026.05.08.723876)), to any
locus described by a data-only locus pack.

> Status: pre-release (v0.1 in development). Simulated data only; not for clinical use.

## Install

From source (Rust toolchain pinned in `rust-toolchain.toml`):

```bash
cargo build --release --locked        # target/release/tralala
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
target/release/tralala validate fixtures/toy/toy.pack.json
target/release/tralala simulate fixtures/toy/toy.run.toml
```

The toy run uses the built-in `native_basic` simulator, so it needs no NanoSim, PBSIM3 or ReSeq.

## Concepts

- **Locus packs** (`packs/<STRchive_ID>/pack.json`): JSON data that describes one region. No locus
  has code of its own. See [docs/locus-pack.md](docs/locus-pack.md).
- **Segments:** a region is an ordered list of `fixed`, `choice`, `repeat` and `reference`
  (a reference interval copied per build, for region packs) segments. A repeat is
  a Markov chain over repeat units, sampled conditioned on exact length and end state; a pure STR
  is a one-state self-loop.
- **Adapters:** read simulators. `native_basic` is built in; external tools are TOML command
  templates under `adapters/`. Each sees one haploid FASTA; tralala owns ploidy, coverage, seeds and
  truth. See [docs/adapters.md](docs/adapters.md).
- **Builds:** hg19, hg38 and T2T-CHM13 (or any other) are data: a reference FASTA in the run config
  and a coordinate block per pack. Flanks always come from the reference.

## Status

v0.1 definition of done (all in progress):

| # | Deliverable | Acceptance |
|---|---|---|
| 1 | `tralala validate` for packs, configs and adapters | MUC1 + HTT packs pass; the six negative packs fail with the right error (Python spec = `tools/validate_pack.py`) |
| 2 | Conditioned sampler | MUC1 invariants: exact length, ends in "9", 0 forbidden transitions over 10⁴ chains, V before 6/6p ≥ 90%; impossible lengths error |
| 3 | Variant edits + coordinate map | **golden parity G1–G5**: all 19 MUC1 variants on all 49 allowed units are byte-equal to MucOneUp; ordered-edit cases from `tests/test_mutate.py` |
| 4 | Fixed chains → haplotype | **G8**: flank + units + flank is byte-equal to MucOneUp `simulate_from_chains` for the same reference flanks |
| 5 | Builds | the same config on hg19, hg38 and T2T (reference FASTA per build); HTT T2T reference flagged non-normal in truth |
| 6 | Library | wgs split; amplicon with PCR length bias: **G9** (500/500 for equal lengths, mirror symmetry, total preserved, madritsch slope −0.056 ± 0.006 per 60 bp) |
| 7 | Adapters | `native_basic` (no tools); ReSeq2 and PBSIM3 command templates; **G13**: PBSIM3 reads byte-identical to MucOneUp's for the identical template FASTA and seed; **G14**: argv contract |
| 8 | Truth + provenance | every read traceable (hard error otherwise, G12); fingerprint invariant to key order and sensitive to model-file content (G18, A5) |
| 9 | Determinism | `threads=1` vs `threads=8` byte-identical; double run identical; NanoSim example adapter recorded as `none` |
| 10 | Packaging | static musl binary, container image, CITATION.cff, bioconda recipe draft |

Every run also writes `truth.vcf` and caller catalogues (ExpansionHunter, TRGT, LongTR, straglr,
strkit); see [docs/outputs.md](docs/outputs.md). `tralala assay <pack.json> <run_dir> [module]`
runs a pack's assay modules (ORF/toxic-protein score, PCR–digest–SNaPshot; parity G15/G16) on a
finished run; see [docs/assays.md](docs/assays.md). `tralala fit-transitions <pack.json> <chains.txt>`
fits a repeat segment's chain from observed unit chains or sequences (`--sequences`) and prints it
or writes a patched pack (`--write-pack`); see
[docs/locus-pack.md](docs/locus-pack.md#fitting-a-chain-from-observed-alleles).

Later: the rest of the 82 STRchive loci and region packs (v0.2);
catalogue-scale runs and capture/GC realism (v0.3). Full roadmap:
[.planning/design/roadmap.md](.planning/design/roadmap.md).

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
