# Ponytail ledger: left out of v0.1 on purpose

**Summary**
- v0.1 has three goals: prove the formalism on MUC1 (VNTR) and HTT (STR), give exact truth, and run reproducibly with zero external tools. Everything below is deferred, and each item names the trigger that brings it in.
- Never cut: validation at trust boundaries (packs, configs, adapter TOML, argv rendering), hard errors instead of silent fallbacks, determinism, and provenance.

## Deferred features
| Item | v0.1 instead | Upgrade trigger / path |
|---|---|---|
| Capture / target-enrichment model | done (issue #34): `wgs` `capture = { <segment or flank> = w }`, haplotype-space read thinning after simulation (oversimulate by the max weight, keep w/M; docs/outputs.md); one weight per segment id across packs, `reference` segments share `flank`; amplicon libraries have none; off-target capture outside the extracted region is not modelled | per-locus or per-unit weights; a bait-interval model; off-target reads from the genome |
| Molecule artefacts: stutter and chimera | done (issue #34, docs/outputs.md, `tralala-core::artefact`): `amplicon` `stutter = { per_unit, expand_fraction }` (slip fraction `1 − (1 − per_unit)^units`, ±1 unit of a `repeat`/`array` segment) and `chimera_rate` (junction at a shared 12-mer with another template); extra template jobs whose reads are carved from the parent's PCR count, manifest column `molecule`, never in the truth. One slipped unit per parent and direction, one junction per parent, no multi-unit slips, no per-cycle or per-motif stutter model | ONT/PacBio amplicon benchmarks of interrupted repeats: a molecule per drawn unit/junction (grouped by sequence), a stutter pmf over unit deltas (HipSTR-style geometric), per-cycle accumulation |
| Molecule artefacts: smear, concatemer, off-target | none (MucOneUp `MoleculeModel`, 01 §2.8: beta-placed junction deletion, amplicon ×2, log-normal flank pieces) | first ONT amplicon parity test: more molecule kinds in `artefact.rs`; off-target needs reference sequence outside the amplicon |
| Empirical error channel (MucOneUp native) | `NativeBasic`: substitutions only, fixed Phred | when a native long-read simulator is needed without pbsim. Implement as a second native `ReadSimulator` |
| Methylation output (MM/ML tags, bisulfite) | done (issue #33): config/class allele attribute in [0, 1], in `truth.json` and `truth.vcf` `METH`; no read tags (`ponytail:` in `sample.rs`); no shipped pack sets a class value | FMR1/C9orf72/FRA benchmarks. MM/ML need BAM/uBAM output |
| Somatic mosaicism beyond fixed fractions (length distributions per tissue) | done (issue #33): `somatic = { segment, sd, components, shift }` expands one spec into equal-fraction components, lengths `max(1, round(normal(base + shift, sd)))`; one segment, one rounded normal, no per-tissue model; VCF reports the median draw | DMPK/HTT instability benchmarks needing skewed or empirical shapes: a length pmf per spec |
| Region packs (`reference` segment kind) | done (issue #31): `reference` segments copy a reference interval per build; `packs/REGION_ARX` (PRTS + EIEE1 tracts). truth.vcf and catalogues give a region pack one record over the whole interval (EH `(primary)*` across the gap too: its tracts are multi-state chains); one `ranges` block per pack, so REGION_ARX has no bands and REPCN sums both tracts; random SNPs in `region = "flanks"` include reference segments (no separate region) | per-tract VCF records and catalogue entries; per-segment bands; a `reference` SNP region; HOXA13 ×3 and RUNX2 region packs |
| Structural variant kinds (CEL-HYB, PLIN4 block duplication) | engine done (issues #15, #16): `array` segments (fixed unit list) and an allele class `duplicate {segment, start, end, copies}` applied at structure resolution, one block per class, `array` segments only; hybrids are allele classes with `reference` segments (inside the pack interval, no overlap on the class's haplotype). Synthetic fixture only (`fixtures/toy/toy_struct.pack.json`); no PLIN4 or CEL pack (data uncurated; CEL-HYB1 needs a pack spanning CEL through CELP) | curated PLIN4 duplicated blocks and CEL-HYB breakpoints + CELP VNTR: the packs; several blocks per class or duplication of sampled repeats when a locus needs it |
| Paralog background reads | done (issue #34): `wgs` `paralogs = true` simulates each `paralogs[]` interval of the sample build ± `flank_bp` as `{pack}.paralog{i}` at the library coverage; the reference sequence only (no paralog-specific variants), the locus copy number (`ponytail:` in `run/libjobs.rs`), origins as offsets from the interval start recorded in provenance; with `align` only in genome mode; no shipped pack lists paralogs (the toy fixture does) | NOTCH2NLC and GOLGA8A packs; a `chrom_class` and copy number per paralog; paralog SNVs/PSVs |
| GC-dependent coverage | done (issue #34): `wgs` `gc = [[gc, w], ...]`, piecewise linear over the template's GC fraction, applied by the same thinning as capture; one curve per library, not per platform | GC-rich CGG loci (v0.3): an empirical curve per adapter/platform; a per-base fragment-sampler weight |
| Truth VCF + caller catalogues | done (v0.2, docs/outputs.md): pack interval, not STRchive's; EH per-segment regions (issue #57) only when every repeat segment is single-motif and the reference tiles greedily (by structure: HD_HTT, SCA17_TBP, SCA8_ATXN8OS), else `(primary)*`; EH `VariantId`s join to truth.json segments, truth.vcf stays one record per locus; no MS/AP; mosaic minor components only in truth.json | structured STRchive interval per build; per-run EH regions for multi-state chains; per-segment truth.vcf records |
| Region-mode alignment | BAM files aligned to the loci ± `align_pad_bp` and lifted to the genome; no read can land outside the region | paralog benchmarks (NOTCH2NLC, GOLGA8A): `[reference.<build>] align = "genome"` already exists; make it the default there |
| SAM lift tag list | only `SA:Z` and `XA:Z` carry coordinates (bwa 0.7.18, minimap2 2.30); other tags copied | an aligner that writes another coordinate tag: a per-aligner tag list |
| gzip I/O | adapter outputs ending in `.gz` are read with flate2 + miniz_oxide (ADR 0008, whole file in memory); `[run] gzip = true` writes `reads/*.fastq.gz` (plain gzip, not BGZF, compressed in memory); manifest/truth/provenance stay plain | first run whose outputs exceed about 1 GB: stream instead of buffering; BGZF when a reader needs random access |
| NanoSim read origins | done (issue #25): `origin.kind = "nanosim"` parses the fixed name suffix right to left; aligned and perfect reads get `[pos, pos + middle)` clamped to the haplotype, unaligned reads none; chimeric reads are an error; determinism stays `none` | `--chimeric` support: one origin per segment |
| BAM/SAM parsing for origins | MAF and name-regex origins; plain-text SAM | first adapter that emits only BAM |
| ccs (PacBio multi-pass → HiFi) | `pbsim3_hifi` (issue #22): PBSIM3 multi-pass (10 passes, ERRHMM 0.85), then ccs 6.4.0 writes FASTQ; origins via `origin.kind = "maf_zmw"` (a ccs read takes its ZMW's subread span). ccs has no seed but was byte-identical across reruns and `-j 1/2/4`, so the adapter declares `exact` and `make test-external` re-checks it. ccs's version is not probed (only the executable's is); delivered coverage is below `--depth` by the ZMWs ccs drops at `--min-rq` | a rerun that differs: downgrade to `sorted_exact`/`none`; per-post version probes; yield-corrected depth |
| SNaPshot and ORF/toxic-protein modules | done (issue #35, docs/assays.md): `tralala assay <pack> <run_dir> [module]` runs `orf-motif-score/0` and `pcr-digest-snapshot/0` (renamed from `muc1-snapshot/0`), parity G15/G16; A20 fixed (cap in template order, `products_total` reported); gene-strand ORFs only; build read from `truth.vcf`'s `##tralala_build` | antisense ORFs or other assay kinds when a pack needs them: a new module id |
| Fitting transitions from structures (`fit-transitions`) | transitions taken from MucOneUp's table | v0.2 core tool, for building packs from HPRC/T2T structures |
| Ploidy > 2 for autosomes, aneuploidy | from sample sex + chrom_class (1 or 2 copies) | when requested |
| clap, anyhow, proptest, insta, criterion, mdBook, release-plz, cargo-dist, schemars, jsonschema, rayon | lexopt, thiserror, hand-rolled golden files, std threads | each named in 05 §11 with its trigger |
| JSON Schema for run config | serde types + this doc | Phase 4 (hand-written alongside the types) |

## Dropped from MucOneUp (not deferred: they don't come back)
| Item | Why (01 §3/§4) |
|---|---|
| Forced end block | replaced by the conditioned sampler (A1) |
| Silent random unit conversion | strict by default (A7) |
| SNP back-translation heuristics | coordinate map (A6); SNPs done (v0.2, docs/outputs.md): no SNPs in variant-edited units; mosaic components draw independently | per-copy draw; SNPs inside edited units via edit-aware offsets |
| Second truth system (source tracking from read names/BAMs) | single manifest from the coordinate map (A10) |
| Capture penalty + ratio downsampling after alignment | haplotype-space capture thinning (A12; issue #34) |
| Seeds spread over about 8 keys, implicit 42 | one seed, derived streams (A8) |
| Provenance error sentinels, env flags, ImportError fallbacks | fail loudly (A9) |
| Config auto-migration, extra CLI entry points, numpy | no legacy users (A14, A15) |
| NanoSim-specific correction factor in code | adapter param, if NanoSim is used at all |

## Shortcuts that will carry `ponytail:` comments in code
- first-order chains only (higher order through state expansion in packs);
- `.fai` required (no FASTA indexing of our own);
- adapters run one haplotype at a time;
- single-motif reference checker;
- in-repo goldens with `TRALALA_BLESS=1` instead of insta;
- hand-written schemas.
