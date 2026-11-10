# SCA51_THAP11 (spinocerebellar ataxia 51)

**Summary**
- THAP11 (HGNC:23194), + strand, coding exon 1 (polyQ). This is an interrupted CAG repeat.
- The reference is identical in hg19, hg38 and CHM13: (CAG)3 CAA (CAG)5 CAA (CAG)2 CAA (CAG)5 CAA (CAG)10, i.e. 29 units with 4 CAA and a 3' pure run of 10. All are normal.
- The seed start includes a 1-bp partial unit. I trimmed it to the codon-aligned tract, which matches STRipy.
- Ranges, total units (STRchive = STRipy = Tan 2023): normal 20-38, pathogenic 45-100; 39-44 is unobserved.
- Patients have fewer CAA (3 vs up to 5-6) and a long 3' pure CAG run (32-87 vs 4-16) (PMID 37148549). The 3' pure run is a second metric.
- Model: **interrupted STR**. The grammar is a fixed interrupted prefix plus an expanding pure 3' CAG body. It needs a polyQ protein-consequence module (CAA also codes Gln).
- GenCC and ClinGen have no SCA51 record; THAP11 is curated only for cobalamin disorders. Orphanet SCA51 was not found. ClinVar VCV003340129 is Pathogenic (no assertion criteria).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:23194 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000303596.3 / NM_020457.3 | hgnc_get_gene_cross_references |
| Region / strand | Coding exon 1, + | seed |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr16:67876765-67876853 | G + 29 units | override → 67876766-67876853 (= STRipy) |
| hg38 | chr16:67842862-67842950 | same | override → 67842863-67842950 (= STRipy) |
| T2T | chr16:73638636-73638724 | same | override → 73638637-73638724 |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / OMIM | MONDO:0975800 / 620947 | GeneFoundry mondo_resolve_disease (also via OMIM:620947 xref) |
| Orphanet | not found | orphanet_resolve_disease (not_found) |
| Inheritance / mechanism | AD; polyQ aggregation | PMID 37148549 |
| ClinGen | THAP11: methylmalonic aciduria and homocystinuria, Limited AR (unrelated) | clingen_get_gene_validity |
| GenCC | cobalamin disorders only (Limited) | gencc_get_genes_curations |
| HPO | 28 annotations (OMIM:620947, e.g. ptosis 1/5) | hpo_get_phenotypes_for_gene |
| PanelApp | 3 panels, gene-level max red | panelapp_get_panels_for_genes |
| ClinVar | VCV003340129 "THAP11, (CAG)n REPEAT EXPANSION", Pathogenic | GeneFoundry clinvar_search_variants |

## Ranges (CAG+CAA units)
| Source | Normal | Pathogenic | Secondary |
|---|---|---|---|
| STRchive | 20-38 | 45-100 | |
| STRipy | 20-38 | ≥45 | |
| Tan 2023 (PMID 37148549) | 20-38 (500 controls) | 45-100 | 3' pure CAG: controls 4-16, patients 32-87; CAA 5-6 vs 3 |
| **Chosen** | 20-38 | 45-100 | 3' pure run as a second label |

## Assays and callers
Long-read WGS plus linkage (PMID 37148549). Callers: ExpansionHunter, TRGT, LongTR (inferred).

## Modelling class
**interrupted_str**, with positional interruptions in the 5' part and a self-looping 3' CAG body. Engine needs: segment grammar, an interruption-loss class, and a polyQ protein-consequence module.

## Gaps
- No Orphanet entry and no GeneReviews chapter.
- Only Chinese families are reported.

## Unverified
- Exact patient interruption configurations; the abstract gives counts only.
