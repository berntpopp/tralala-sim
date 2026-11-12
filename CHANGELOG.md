# Changelog

All notable changes to this project are documented here. Generated with git-cliff (`cliff.toml`).

## [Unreleased]

## [0.2.0] - 2026-11-12

### Features

- Locus packs: 69 packs, most built by `tools/build_pack.py` from the curated STRchive drafts: pure, interrupted, polyalanine codon, motif-replacement and ordered-segment loci, plus opt-in interruption classes (FMR1 AGG, SCA1, DM1, FRDA).
- Region packs with a `reference` segment kind (#31); per-build `reverse` orientation.
- Structural alleles: `array` segments with allele-class block duplication, and hybrid classes built from `reference` segments (#15, #16; engine only).
- Truth VCF and caller catalogues for ExpansionHunter, TRGT, LongTR, straglr and strkit; per-segment ExpansionHunter regions (#57); patched-build loci listed in `catalogs/skipped.tsv`.
- SNP injection from a file or at random; methylation and somatic length distributions in truth.
- WGS realism: capture and GC read thinning, and paralog background reads (#34).
- `tralala assay`: ORF motif score and PCR-digest SNaPshot modules, matching MucOneUp G15/G16 (#35).
- Adapters: PBSIM3 CLR/ONT/HiFi (multi-pass + ccs), ReSeq2, NanoSim with read-name origins (#25), SAM origins, post commands, gzip I/O.
- Aligned, sorted, indexed BAM per library (region or genome mode).
- `[sweep]` Cartesian child runs; parallel haplotype jobs (`run.threads`), byte-identical for any thread count.
- `tools/bench.py` and `make bench`: ExpansionHunter calls against truth.vcf, with a SLURM wrapper; hg38 results in `docs/benchmark.md`.

### Fixes

- Catalogue primary motif comes from `counted_segments`; symlinked reference paths keep their aligner indexes.
- Somatic components and duplicate copies capped at 1000; relative provenance paths, u64 seed bounds, R1/R2 mate-name check.
- Pack curation fixes (XYLT1, SCA1, FGF14, contraction labels, provenance PMIDs).

## [0.1.0] - 2026-11-10

### Features

- Workspace skeleton: pure `tralala-core` and the `tralala` binary.
- Locus-pack schema `tralala-locus-pack/1` with the ADTKD_MUC1 and HD_HTT packs.
- Conditioned Markov sampler, variant edits with a coordinate map, NativeBasic simulator, command adapters, truth manifest and fingerprinted provenance.

### Maintenance

- Makefile, `scripts/check.sh`, CI and release workflows, container image, bioconda recipe draft.
