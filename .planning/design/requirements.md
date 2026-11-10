# Requirements log (inputs to Phase 3)

Each entry gives the requirement, then its source.

## User-stated
| # | Requirement | Source |
|---|---|---|
| U1 | Works on **hg19, hg38 and T2T-CHM13**, selected by config. No build-specific code. A build is data: its name, reference FASTA path, aliases and chromosome naming (`chr1` vs `1`), and a coordinate block per locus. | user, 2026-11-10 |
| U2 | Everything is config-driven, with provenance for every value. STRchive is the base source, following best practice: seed plus curated overlay, pinned commit, checksums. | user, 2026-11-10 |
| U3 | All 82 STRchive loci are researched, each with GeneFoundry. The pipeline is reproducible and updatable (`.planning/research/tools/`). | user, 2026-11-10 |
| U4 | Rust reference repos: pulsar-sim, PULSAR, ferrogram-pg. | user, 2026-11-10 |

## Derived from research
| # | Requirement | Evidence |
|---|---|---|
| R1 | Coordinates are 0-based half-open per build, and each build holds its **own reference allele description** (copy count, interruptions, normal-or-not). Reference alleles differ between builds: HTT 19/19/28, FMR1 20/20/30, PRNP 4/4/3 octarepeats, PRDM12 12/12/9, HOXA13-III 18/18/12 (hg19/hg38/T2T). | 04-loci overlays; UCSC checks |
| R2 | **Per-build sequence patches**: a locus may be missing from or truncated in a build. XYLT1 has only a (GCC)5 remnant in hg19 and hg38. | DBQD2_XYLT1 overlay |
| R3 | A pack describes a **region holding several repeat segments**, simulated together on one haplotype: ARX tracts 84 bp apart, HOXA13 ×3 within 288 bp, RUNX2 polyQ next to polyA, TBP and CNBP multi-tract, AR's second CAG tract. | batch 1/5/7 overlays |
| R4 | **Copy number depends on sex** for chrX loci (AR, ARX, FMR1, AFF2, BCLAF3, SOX3, ZIC3, ...): one haplotype for 46,XY. | overlays |
| R5 | Allele attributes beyond sequence: **methylation**, which is independent of length (DIP2B), and **somatic mosaicism**, meaning more than two haplotypes with fractions (FMR1, HTT, DMPK). | overlays |
| R6 | The length model supports pathogenic **intervals**, including contractions (SOX3 ≤8, VWA1 1-copy, CHNG3 3-unit), a **length-to-phenotype map** (COMP), and **biallelic-only** rules (PABPN1 11, PRDM12, FXN, RFC1). | overlays |
| R7 | Each pack carries an association type: Mendelian, risk or modifier, with disputed evidence (POLG, NIPA1, DMD, TYMS, GOLGA8A). | seeds (criTRia) + overlays |
| R8 | **Codon-alphabet tracts**: polyalanine as GCN codons, and in-frame duplications of a reference codon window. | batch 5/6 |
| R9 | Pack metadata states the unit-counting convention, because sources count differently (PRNP R1, PABPN1 GCG-only vs all Ala, HTT polyQ vs CAG). | overlays |
| R10 | Paralogous and off-target regions belong in the pack (GOLGA8A/B, NOTCH2NLC paralogs, CEL/CELP). | overlays |
| R11 | Each simulator adapter declares its seed range, its built-in mutation settings (off) and how it recovers read origins. NanoSim is non-deterministic and must be recorded as such. | 03-simulators.md |
