# Changelog

All notable changes to this project are documented here. Generated with git-cliff (`cliff.toml`).

## [Unreleased]

## [0.3.0] - 2026-11-12

### Features

- Amplicon molecule artefacts: PCR stutter (±1 unit, length-dependent, contraction-biased) and chimeras at shared 12-mers, library stage only; manifest column `molecule` (#34).
- `tralala fit-transitions`: fit a repeat segment's chain from unit chains or raw sequences (#11).
- ExpansionHunter per-segment regions for multi-unit chains with exact IUPAC motifs (RUNX2, ARX, CNBP, polyalanine).
- `trgt.bed` carries explicit structures accepted by TRGT v0.5.0 and current TRGT; HiFi reads keep the ccs `rq` tag into BAMs.
- Packs: gnomAD v3.1 STR length distributions for 41 loci (#10) and pathogenic/likely-pathogenic ClinVar records for 39 packs (#9).
- MUC1: unit L per Wenzel 2018, bimodal length model by default with MucOneUp's as class `muconeup_parity`, Olinger 2020 PMID fixed (#1, #3, #19).
- Benchmark harness: LongTR, straglr, strkit and TRGT v0.5.0; hg19, hg38 and T2T results in `docs/benchmark.md`.

### Fixes

- Every adapter command gets its own `TMPDIR` (parallel ccs jobs collided).
- Reverse primer must be unique on the whole haplotype; PCR tie rule asserted (#36).
- `strkit.bed` starts at the VCF padding base.

### Changed

- Read manifests have an 11th column, `molecule`.
- Default MUC1 runs no longer match MucOneUp on unit L or length unless `muconeup_parity` is selected.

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
