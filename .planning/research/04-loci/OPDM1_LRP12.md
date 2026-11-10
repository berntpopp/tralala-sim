# OPDM1_LRP12: LRP12 5' UTR CGG repeat (OPDM1; also ALS28/IPN)

**Summary**
- A heterozygous CGG expansion (gene orientation; CCG on the + reference) in the LRP12 5' UTR (− strand) causes OPDM1. Pathogenic range 85–289. Shorter expansions are reported in ALS28 and IPN.
- hg19/hg38: the 29 bp interval holds a pure run of 9.67 CCG units. A 6 bp ACG-interrupted prefix (`CGCCGA`) lies just outside the interval; counted with it, the tract is 35 bp, which matches seed ref_copies 11.7.
- CHM13: a pure 32 bp tract (10.67 units) with no ACG interruption. STRchive's T2T interval spans the whole tract.
- **The reference alleles fall below STRchive's benign_min of 13**, so the overlay overrides benign_min to 2 (STRipy).
- Curation levels differ: ClinGen Moderate (2024-05-14), GenCC strongest Strong, STRchive criTRia Strong.
- Model: interrupted_str (pure CGG body with rare ACG/CCA states), with somatic mosaicism and methylation.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:31708 LRP12 (8q22.3) | GeneFoundry `hgnc_resolve_symbol` |
| MANE | ENST00000276654.10 / NM_013437.5 | GeneFoundry `hgnc_get_gene_cross_references` |
| Region, strand | 5' UTR, − | seed |

## Coordinates (0-based half-open)
| Build | Interval | Sequence (+) | Units | Check |
|---|---|---|---|---|
| hg19 | chr8:105601198-105601227 | `CG(CCG)9` with `GACGCCGA` 5' | 9.67 | Exact pure run; normal |
| hg38 | chr8:104588970-104588999 | same | 9.67 | Exact; [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr8;start=104588970;end=104588999) |
| CHM13 | chr8:105716409-105716441 | `CG(CCG)10`, no ACG prefix | 10.67 | Exact; normal |

Other sources give slightly different starts. STRipy hg38 starts at 104588972 and PanelApp/Ishiura at 104588973 (both 1-based, so 2–3 bp narrower than STRchive). All share the end. BLAT finds the locus unique.

## Disease
| Item | Value | Source |
|---|---|---|
| OPDM1 | MONDO:0020793, OMIM 164310, ORPHA:98897, AD | GeneFoundry `mondo_resolve_disease`, `orphanet_resolve_disease` |
| ALS28 | OMIM 620452, MONDO:0957538 | GeneFoundry hpo + mondo; PMID:37339631 |
| ClinGen | Moderate, AD, ALS GCEP, 2024-05-14 | GeneFoundry `clingen_get_gene_validity` CGGV:assertion_9f3f51a6… |
| GenCC | Strong (Ambry) / Moderate (ClinGen) | GeneFoundry `gencc_get_genes_curations` |
| HPO | 149 terms; tongue weakness, high palate, SNHL 2/47 | GeneFoundry `hpo_get_phenotypes_for_gene` |
| PanelApp | AU 3597: LRP12_OPDM1_CGG green, normal 45, pathogenic 85 | GeneFoundry `panelapp_get_panel_genes` |
| ClinVar | VCV000692233 NM_013437.5:c.-102CGG[(90_?)] Pathogenic | NCBI eutils (GeneFoundry clinvar errored) |
| GeneReviews | none in corpus | GeneFoundry `genereviews_search_passages` |
| Mechanism | GoF?; RNA toxicity / RAN; mosaicism, hypermethylation | seed; PMID:41131788, 41792844 |

## Ranges (CGG units)
| Source | Benign | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 13–45 | – | 85–289 |
| STRipy | 2–49 | 50–84 | ≥85 |
| PanelApp AU | ≤45 | – | ≥85 |
| Ishiura 2019 (PMID:31332380) | 13–45 (998/1000 controls) | – | – |
| Kume 2021 (PMID:34047774) | – | – | 85–289 |
| **Chosen** | **2–45** | **50–84** (46–49 unassigned) | **85–289** |

Why benign_min 2: the reference alleles hold 9.7–10.7 units.

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | CGG (gene), CCG (ref) | seed |
| Reference interruption | ACG in the + strand prefix (hg19/hg38 only) | UCSC |
| Expanded-allele interruptions | ACG, CCA (ref orientation) | seed, PMID:35245110 |

## Assays and callers
| Kind | Tools | Source |
|---|---|---|
| Assays | RP-PCR, Southern, fragment analysis, targeted long-read, methylation | PMID:31332380, 39013564, 41131788 |
| Short-read | ExpansionHunter/STRipy; unreliable for large expansions | PMID:40858832 |
| Long-read | TRGT, Straglr | (inferred) |

GC context: ±500 bp flanks are 68/75 % GC and the tract is 100 % GC, so GC-dependent Illumina dropout applies (PMID:21338519).

## Tralala modelling
- Class: interrupted_str.
- Grammar: optional fixed prefix `CGCCGA` (hg19/hg38 only) → body (CCG)n.
- Features: segment grammar, somatic mosaicism, methylation, GC-bias coverage.

## Gaps
- The positions of interruptions in expanded alleles are not catalogued.
- The ALS/IPN repeat-size window is not defined.
- No GeneReviews chapter.

## Unverified
- ACG/CCA interruptions (PMID:35245110, via seed).
- The ALS range (PMID:37339631) was not read.
- The seed's age-at-onset citation pmid:2124290 is an unrelated epilepsy paper and looks like a STRchive citation error.
