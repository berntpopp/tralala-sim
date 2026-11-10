# SCA_EP400 (provisional spinocerebellar ataxia)

**Summary**
- EP400 (HGNC:11958), + strand, exon 47 (per the seed). This is an interrupted CAG repeat encoding polyQ. The evidence is **Provisional**: 3 affected individuals in a preprint (Danzi et al., bioRxiv 2025, doi:10.1101/2025.01.06.631535, PMID 39868092).
- The reference matches the seed note exactly. hg19 and hg38 have (CAG)6(CAA)2(CAG)14 CAA (CAG)4 CAA CAG, i.e. 29 units. CHM13 has (CAG)15 in the middle, i.e. 30 units. All are normal. The intervals are unit-aligned and kept.
- Ranges (STRchive, broad definition, total units including CAA): normal 19-39, pathogenic 71-77.
- In pure-tract terms, patients had 56-58 and 75 pure CAG. Family 2 lost the 5' (CAG)6(CAA)2 block and the internal CAA.
- Model: **interrupted STR with an interruption-loss class**. It needs a polyQ protein-consequence module.
- Not present in STRipy, HPO, MONDO or GenCC for ataxia (EP400 has NDD records only). ClinGen: none.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:11958 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000389561.7 / NM_015409.5 | hgnc_get_gene_cross_references |
| Region / strand | Exon 47 (seed, not checked against MANE); + | seed |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr12:132547069-132547156 | 29 units as above | confirm |
| hg38 | chr12:132062524-132062611 | 29 units as above | confirm |
| T2T | chr12:132111361-132111451 | (CAG)6(CAA)2(CAG)15CAA(CAG)4CAACAG = 30 | confirm |

A narrower definition (hg38 chr12:132062548-132062611) is also in use and gives different counts (seed note).

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | none found for an EP400 ataxia | mondo_resolve_disease (not_found) |
| Inheritance / mechanism | AD (provisional); unknown | seed |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | NDD with or without epilepsy (Strong AR, PanelApp AU); NDD Limited (Ambry); no ataxia | gencc_get_genes_curations |
| HPO | none for the gene | hpo_get_phenotypes_for_gene |
| PanelApp | 3 panels, max green (NDD) | panelapp_get_panels_for_genes |
| ClinVar | no repeat record (E-utilities search) | |

## Ranges
| Source | Normal | Pathogenic | Convention |
|---|---|---|---|
| STRchive | 19-39 | 71-77 | total units including CAA, broad interval |
| Danzi 2025 preprint | | 56-75 pure CAG | longest pure CAG |
| **Chosen** | 19-39 | 71-77 | total; pure tract as a second metric |

## Assays and callers
Long reads with targeted Sanger (seed). Callers: TRGT, LongTR (inferred).

## Modelling class
**interrupted_str**. The prefix (CAG)6(CAA)2 and suffix CAA(CAG)4CAACAG are literal segments that can be lost; the body is a CAG self-loop. Engine needs: segment grammar with optional loss, an interruption-loss class, and polyQ consequence.

## Gaps
- Provisional, preprint-only association.
- No ontology IDs.
- Exon 47 vs MANE was not checked.

## Unverified
- The disease association (preprint, not peer reviewed at my source).
