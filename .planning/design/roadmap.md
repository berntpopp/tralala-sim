# Roadmap

**Summary**
- **v0.1:** the engine, the MUC1 and HTT packs, the native simulator, one Illumina adapter (ReSeq2), one long-read adapter (PBSIM3), the truth manifest, and parity tests against MucOneUp.
- **v0.2:** multi-locus packs. A pack builder turns the 82 curated STRchive drafts into schema packs. Adds truth VCF and caller catalogues, structural variant kinds, region packs, and the assay plugins.
- **v0.3:** catalogue-scale runs (all packs × builds × sweeps), plus capture, GC and paralog realism and a benchmark harness.
- Phase 4 (after approval) builds only the v0.1 skeleton: tooling, schemas, packs, the trait, one working command adapter, and a minimal end-to-end path.

## v0.1 — engine + MUC1 (definition of done)
| # | Deliverable | Acceptance |
|---|---|---|
| 1 | `tralala validate` for packs, configs and adapters | MUC1 + HTT packs pass; the six negative packs fail with the right error (Python spec = `tools/validate_pack.py`) |
| 2 | Conditioned sampler | MUC1 invariants: exact length, ends in "9", 0 forbidden transitions over 10⁴ chains, V before 6/6p ≥ 90%; impossible lengths error |
| 3 | Variant edits + coordinate map | **golden parity G1–G5**: all 19 MUC1 variants on all 49 allowed units are byte-equal to MucOneUp; ordered-edit cases from `tests/test_mutate.py` |
| 4 | Fixed chains → haplotype | **G8**: flank + units + flank is byte-equal to MucOneUp `simulate_from_chains` for the same reference flanks |
| 5 | Builds | the same config on hg19, hg38 and T2T (reference FASTA per build); HTT T2T reference flagged non-normal in truth |
| 6 | Library | wgs split; amplicon with PCR length bias: **G9** (500/500 for equal lengths, mirror symmetry, total preserved, madritsch slope −0.056 ± 0.006 per 60 bp) |
| 7 | Adapters | `native_basic` (no tools); ReSeq2 and PBSIM3 command templates; **G13** (redefined): PBSIM3 reads through tralala byte-equal to a direct PBSIM3 run with the same argv and seed (MucOneUp read parity is a non-goal, `fixtures/parity/README.md`); **G14**: argv contract |
| 8 | Truth + provenance | every read traceable (hard error otherwise, G12); fingerprint invariant to key order and sensitive to model-file content (G18, A5) |
| 9 | Determinism | `threads=1` vs `threads=8` byte-identical; double run identical; NanoSim example adapter recorded as `none` |
| 10 | Packaging | static musl binary, container image, CITATION.cff, bioconda recipe draft |

Golden fixtures are generated once from MucOneUp at commit e85ccdf, with synthetic data only, and committed with their generating command in `fixtures/MANIFEST.tsv`.

## v0.2 — multi-locus packs
- **Pack builder:** `tools/build_pack` (Python first, Rust later) turns merged drafts into `tralala-locus-pack/1`. Order of work:
  1. pure and interrupted STRs (55);
  2. polyalanine codon alphabets;
  3. motif-replacement and insertion classes (RFC1, FAME ×7, BEAN1, DAB1, TAF1);
  4. multi-tract regions (CNBP, ARX, HOXA13, RUNX2, TBP);
  5. CEL and PLIN4 structural kinds.
- **Truth formats:** truth VCF (TRGT-style `TRID`/`AL`/`MC`, EH-style `REPCN`) and caller catalogue emission (ExpansionHunter JSON, TRGT BED, LongTR, straglr, strkit) using STRchive IDs.
- **Engine additions:** the `reference` segment kind, `duplicate_units` and `hybrid` variants, the `fit-transitions` tool, and methylation in truth.
- **Plugins:** SNaPshot and ORF/protein-score modules (parity G15/G16).
- **Data gaps:** ClinVar repeat variants re-queried (GeneFoundry timed out in Phase 1); MUC1 L/R/S unit conflicts resolved; MUC1 empirical bimodal length model.

## v0.3 — catalogue-scale runs
- `tralala simulate --catalog packs/ --builds hg19,hg38,t2t --sweep` writes one run per pack × build × sweep point, each with its own fingerprint, plus an index TSV.
- Realism: a haplotype-space capture model, GC-dependent coverage, paralog background reads, and the molecule artefacts (MucOneUp spec).
- A benchmark harness that compares caller output against the truth VCF (outside the core; Makefile target).
- Performance target (inferred): all 82 loci × 3 builds × 10 lengths with the native simulator in minutes on one workstation, because core work is linear in haplotype length.
