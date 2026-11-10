# OPDM4_RILPL1: RILPL1 5' UTR CGG repeat (OPDM4)

**Summary**
- A heterozygous CGG expansion (+ reference CGG = GGC rotation; gene orientation CCG on the − strand) causes OPDM4. Pathogenic range 120–197, with no correlation between size and age at onset.
- All three builds hold an identical 30 bp `(GGC)10` = 10 units: pure, normal, exact boundaries, unique (BLAT). Seed ref_copies 11.7 does not match.
- The seed's interruption lists are consistent: reference GGT/CGT/AGG are the reverse complements of gene-orientation ACC/ACG/CCT.
- Curation: GenCC Limited (Ambry); ClinGen none; STRchive Moderate.
- Pathogenic minimum differs by source: PanelApp AU 139, STRipy and STRchive 120.
- The flanks are the most GC-rich in this batch (76/81 %).
- Model: interrupted_str.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:26814 RILPL1 (12q24.31) | GeneFoundry `hgnc_resolve_symbol` |
| MANE | ENST00000376874.9 / NM_178314.5 | GeneFoundry hgnc xrefs |
| Region, strand | 5' UTR, − | seed |

## Coordinates (0-based half-open)
| Build | Interval | Sequence (+) | Units | Check |
|---|---|---|---|---|
| hg19 | chr12:124018267-124018297 | (GGC)10 | 10 | Exact |
| hg38 | chr12:123533720-123533750 | (GGC)10 | 10 | Exact; [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr12;start=123533720;end=123533750) |
| CHM13 | chr12:123532573-123532603 | (GGC)10 | 10 | Exact |

STRipy coordinates are identical. PanelApp gives 123533723-123533749 (1-based).

## Disease
| Item | Value | Source |
|---|---|---|
| OPDM4 | MONDO:0030712, OMIM 619790, ORPHA:98897, AD | GeneFoundry `mondo_resolve_disease` |
| ClinGen | none | GeneFoundry clingen not_found |
| GenCC | Limited (Ambry), AD | GeneFoundry `gencc_get_genes_curations` |
| HPO | ptosis 10/10, ophthalmoplegia 8/10 | GeneFoundry hpo |
| PanelApp | AU RILPL1_OPDM4_CGG green, normal 16, pathogenic 139 | GeneFoundry panelapp |
| ClinVar | VCV001344570 NC_000012.12:g.123533750CGG[40_1000] | NCBI eutils |
| Mechanism | seed says "polyglutamine… RNA GoF" (doubtful for a 5' UTR CGG; RAN polyG more likely) (inferred) | seed, PMID:38467784 |

## Ranges (CGG units)
| Source | Benign | Pathogenic |
|---|---|---|
| STRchive | 6–16 | 120–197 |
| STRipy | 4–20 | ≥120 |
| PanelApp AU | ≤16 | ≥139 |
| ClinVar | – | 40–1000 (placeholder) |
| **Chosen** | **6–16** | **120–197** |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | CGG ref / CCG gene | seed |
| Interruptions | AGG, TGG(=GGT), CGT (ref) | PMID:35148830, 35700120 |

## Assays and callers
| Kind | Tools | Source |
|---|---|---|
| Assays | RP-PCR, long-read | PMID:35148830, 35700120 |
| Callers | ExpansionHunter (STRipy); TRGT/Straglr | STRipy; (inferred) |

## Tralala modelling
- Class: interrupted_str (body (GGC)n; AGG/TGG/CGT alternative states at unknown positions).
- Features: GC-bias coverage.

## Gaps
- The intermediate range (17–119) is undefined.
- Interruption positions are unknown.

## Unverified
- The seed's mechanism text.
- Interruption frequencies.
