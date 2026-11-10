# OPDM_TBC1D7: TBC1D7 5' UTR CCG repeat (provisional OPDM)

**Summary**
- A provisional OPDM locus from a single medRxiv preprint (PMID:41959811; Van de Vondel et al. 2026). It describes CCG expansions of 87–134 repeats in 3 families of European or mixed descent, with methylation explaining one non-penetrant carrier.
- STRchive gives 83–148, and PanelApp AU (amber) agrees with the 83 minimum.
- The 127 bp STRchive interval is identical in all builds and is **complex**. It holds a `(CCGCTG)3(CCG)4` tract (32 bp at hg38 chr6:13328501-13328533, inferred), embedded in GC-rich non-repeat sequence. It contains only 4.33 pure CCG units.
- The seed itself says the true coordinates are likely narrower. The overlay proposes the 32 bp tract as a candidate and does not override.
- TBC1D7's only GenCC/ClinGen-style disease is AR macrocephaly (MONDO:0009544). OPDM has no curation, and ClinVar has no repeat record.
- Orientation is ambiguous: the paper title says "CCG", while STRchive gene orientation is CGG (gene on − strand).
- Model: complex (hexamer prefix plus CCG body). The expanded-allele structure is unknown.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:21066 TBC1D7 (6p24.1) | GeneFoundry `hgnc_resolve_symbol` |
| MANE | ENST00000379300.8 / NM_016495.6 | GeneFoundry hgnc xrefs |
| Region, strand | 5' UTR, − | seed |

## Coordinates (0-based half-open)
| Build | Interval | Content | Check |
|---|---|---|---|
| hg19 | chr6:13328708-13328835 | 127 bp, complex | Identical sequence across builds |
| hg38 | chr6:13328476-13328603 | `…CAG CGCCGCTGCCGCTGCCGCTGCCGCCGCCGCCG GACGTG…GCCGGGCGGGCGCCGGGCGGGCG…` | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr6;start=13328476;end=13328603) |
| CHM13 | chr6:13201716-13201843 | same | Unique (BLAT) |
| hg38 candidate | chr6:13328501-13328533 | (CCGCTG)3(CCG)4 | (inferred) |

## Disease
| Item | Value | Source |
|---|---|---|
| Disease | OPDM (generic) MONDO:0025193 | seed |
| ClinGen | none | GeneFoundry clingen not_found |
| GenCC | only MONDO:0009544 macrocephaly AR (Strong) | GeneFoundry `gencc_get_genes_curations` |
| HPO | only the macrocephaly syndrome | GeneFoundry hpo |
| PanelApp | AU TBC1D7_OPDM_CGG amber, normal 60, pathogenic 83 | GeneFoundry panelapp |
| ClinVar | no repeat record (VCV001195567 is a benign intronic deletion) | NCBI eutils |
| Mechanism | toxic GoF; increased expression, p62 inclusions, methylation, RAN | PMID:41959811 abstract (GeneFoundry `pubtator_search_literature`; PubMed efetch) |

## Ranges (CCG units; convention unknown)
| Source | Benign | Pathogenic |
|---|---|---|
| STRchive | 0–60 | 83–148 |
| PanelApp AU | ≤60 | ≥83 |
| PMID:41959811 abstract | – | 87–134 |
| **Chosen** | **0–60** | **83–148** (superset; flagged) |

## Assays and callers
Integrated long-read and short-read sequencing plus methylation (abstract). The callers used are not stated.

GC context: flanks 54/55 %, lower than the other loci in this batch.

## Tralala modelling
- Class: complex. Grammar: prefix (CCGCTG)3 → body (CCG)n.
- Features: segment grammar, methylation, GC-bias coverage.

## Gaps
- Whether CCGCTG expands as well.
- The counting convention.
- Only one preprint exists.

## Unverified
- The full text: the PMC page was blocked by reCAPTCHA.
- The candidate tract coordinates.
- The orientation label.
