# OPDM2_GIPC1: GIPC1 5' UTR CGG repeat (OPDM2)

**Summary**
- A heterozygous CGG expansion (gene orientation; CCG on +) in the GIPC1 5' UTR (− strand) causes OPDM2, and is also reported in movement disorders and ataxia. Pathogenic range 73–164.
- References: hg19/hg38 34 bp `(CCG)11C` = 11.33 units; CHM13 37 bp = 12.33 units. All pure and normal, with exact boundaries. The locus is unique (BLAT).
- Seed ref_copies 14.7 does not match the interval (11.33).
- ClinGen has no record. GenCC: Strong (Labcorp) / Limited (PanelApp AU). STRchive criTRia: Definitive.
- PanelApp AU gives pathogenic ≥70; STRchive, STRipy and ClinVar give 73.
- A 650-repeat, methylated, asymptomatic father has been reported, so methylation modifies penetrance.
- Model: interrupted_str (mostly pure; rare CGA).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:1226 GIPC1 (19p13.12) | GeneFoundry `hgnc_resolve_symbol` |
| MANE | ENST00000393033.9 / NM_005716.4 | GeneFoundry hgnc xrefs |
| Region, strand | 5' UTR, − | seed |

## Coordinates (0-based half-open)
| Build | Interval | Sequence (+) | Units | Check |
|---|---|---|---|---|
| hg19 | chr19:14606853-14606887 | (CCG)11C | 11.33 | Exact, normal |
| hg38 | chr19:14496041-14496075 | (CCG)11C | 11.33 | Exact; [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr19;start=14496041;end=14496075) |
| CHM13 | chr19:14622655-14622692 | (CCG)12C | 12.33 | Exact, normal |

STRipy uses the same start with an end 1 bp shorter. PanelApp gives 14496042-14496074 (1-based).

## Disease
| Item | Value | Source |
|---|---|---|
| OPDM2 | MONDO:0030134, OMIM 618940, AD | GeneFoundry `mondo_resolve_disease` |
| ClinGen | none | GeneFoundry `clingen_get_gene_validity` not_found |
| GenCC | MONDO:0030134 Strong/Limited; MONDO:0025193 Supportive (Orphanet) | GeneFoundry `gencc_get_genes_curations` |
| HPO | ptosis 12/12, external ophthalmoplegia 11/12 | GeneFoundry `hpo_get_phenotypes_for_gene` |
| PanelApp | AU GIPC1_OPDM2_CGG green, normal 32, pathogenic 70 | GeneFoundry panelapp |
| ClinVar | VCV000972742 NM_005716.4:c.-211GGC[(73_?)] | NCBI eutils |
| Mechanism | predominantly RAN-translated toxic protein; not LoF | seed, PMID:41121761 |

## Ranges (CGG units)
| Source | Benign | Pathogenic |
|---|---|---|
| STRchive | 0–32 | 73–164 |
| STRipy | 12–32 | ≥73 |
| PanelApp AU | ≤32 | ≥70 |
| ClinVar | – | ≥73 |
| **Chosen** | **0–32** | **73–164** (33–72 = undetermined intermediate) |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | CGG gene / CCG ref | seed |
| Documented | CGA (ref) | PMID:35245110 |
| Proposed | TCG/CCT/TTG | PMID:38467784 (unconfirmed) |

## Assays and callers
| Kind | Tools | Source |
|---|---|---|
| Assays | RP-PCR, long-read sizing and methylation | PMID:32413282, 41975469 |
| Short-read | inaccurate (WGS/WES) | PMID:32413282 |
| Long-read | TRGT, Straglr | (inferred) |

GC context: flanks 65/71 % GC.

## Tralala modelling
- Class: interrupted_str (body (CCG)n plus a partial-unit suffix C).
- Features: methylation, GC-bias coverage.

## Gaps
- The intermediate range is undefined.
- No GeneReviews chapter.

## Unverified
- The position of the CGA interruption.
- The proposed interruptions.
- The 650-repeat father (PMID:41975469) was not read.
