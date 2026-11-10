# SCA8_ATXN8OS (spinocerebellar ataxia type 8)

**Summary**
- ATXN8OS (HGNC:10561, lncRNA, + strand) / ATXN8 (CAG direction, polyQ) on 13q21.33. The repeat is a two-tract locus: (CTA)n followed by (CTG)n. Only the CTG part expands.
- The reference is (CTA)10(CTG)15 in hg19 and hg38, and (CTA)9(CTG)9 on CHM13. All three are normal.
- The seed hg19/hg38 interval ends 1 bp into the flank (a trailing C). I trimmed it to (CTG)15, which matches STRipy. CHM13 is already unit-aligned.
- Ranges: GeneReviews counts **combined CTA+CTG**: normal 15-50, intermediate 51-70, pathogenic 71-~1300. STRchive uses the same numbers but its interval covers only the CTG tract. STRipy counts CTG alone (normal 2-37, pathogenic ≥80).
- Penetrance is reduced at all sizes. Expanded alleles can carry CCG, CTA, CTC, CCA or CTT interruptions. Most normal alleles are pure.
- Model: **complex**, with a (CTA)n prefix segment and a (CTG)n body that has rare interruption states. Expansions grow on maternal transmission.
- GenCC: Moderate (Ambry), AD. ClinGen: no curation. PanelApp has no gene-level record.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:10561 ATXN8OS (lncRNA) | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000424524.3 / NR_185841.1 | GeneFoundry hgnc_get_gene_cross_references |
| Region / strand | Coding exon 1 or 3' UTR depending on transcript; + strand (ATXN8 runs the opposite way) | seed `location_in_gene`, `gene_strand`; PMID 16804541 |
| OMIM gene | 603680 | seed `omim_gene` |

## Coordinates (0-based half-open)
| Build | Seed | Sequence (UCSC) | Result |
|---|---|---|---|
| hg19 | chr13:70713515-70713561 | (CTG)15 + C; (CTA)10 directly upstream | override end → 70713560 (matches STRipy) |
| hg38 | chr13:70139383-70139429 | (CTG)15 + C; (CTA)10 upstream | override end → 70139428 (matches STRipy) |
| T2T (hs1) | chr13:69361243-69361270 | (CTG)9; (CTA)9 upstream | confirm |

The flanks are identical across builds. CHM13 has a shorter but normal allele (combined 18, compared with 25 in GRCh38).

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0012116 spinocerebellar ataxia type 8 | GeneFoundry mondo_resolve_disease |
| Orphanet | ORPHA:98760 | GeneFoundry orphanet_resolve_disease |
| OMIM | 608768 | seed |
| Inheritance | AD, reduced penetrance | seed; GeneReviews NBK1268 |
| Mechanism | bidirectional: CUG RNA (ATXN8OS) plus polyQ/RAN protein (ATXN8) | PMID 16804541; PMID 34632710 |
| ClinGen | none | GeneFoundry clingen_get_gene_validity (not_found) |
| GenCC | MONDO:0012116 Moderate, AD (Ambry) | GeneFoundry gencc_get_genes_curations |
| HPO | 69 gene annotations (OMIM:608768, ORPHA:98760); seed lists 33 terms | GeneFoundry hpo_get_phenotypes_for_gene |
| PanelApp | ATXN8OS not found at gene level | GeneFoundry panelapp_get_panels_for_genes |

## Ranges (repeat units)
| Source | Normal | Intermediate | Pathogenic | Convention |
|---|---|---|---|---|
| STRchive seed | 15-50 | 50-70 | 71-1300 | interval = CTG only |
| GeneReviews NBK1268 (passages 0036/0037) | 15-50 | 51-70 | 71-~1300 | combined (CTA)n+(CTG)n |
| STRipy | 2-37 | 38-79 | ≥80 | CTG only |
| ClinVar | VCV000000192 CTG[15_40] Benign; VCV000562101 CTG[(107_127)] Pathogenic/risk factor | | | CTG |
| **Chosen** | 15-50 | **51-70** (override: STRchive's 50 overlaps the normal range) | 71-1300 | combined CTA+CTG |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Prefix | (CTA)n, 1-21 units (hg38 10, CHM13 9) | GeneReviews NBK1268:0035; UCSC |
| Body | (CTG)n; interruptions CCG, CTA, CTC, CCA, CTT in full-penetrance expansions | NBK1268:0035; seed `interruption_*` |
| Effect | CCG/CGG interruptions increase RAN translation | PMID 34632710 (seed note) |

## Assays and callers
RP-PCR or TP-PCR, conventional PCR (normal sizing), long-range PCR, Southern blot and long reads (NBK1268:0037). Short reads underestimate size (seed `detection`). Callers: ExpansionHunter, TRGT, LongTR (inferred).

## Modelling class
**complex**: an ordered prefix (CTA)n segment and a (CTG)n body with low-probability interruption states. Engine needs: segment grammar, interruption states, a parent-of-origin instability flag, and reduced-penetrance labels. The length model must count CTA+CTG together to match GeneReviews.

## Gaps
- Interruption positions and frequencies in expanded alleles are not quantified.
- PanelApp STR-entity records were not checked.

## Unverified
- The (CTA)n range 1-21 is GeneReviews citing Koob 1999 and Moseley 2000; I did not read the primary papers.
- The caller list is generic (inferred).
