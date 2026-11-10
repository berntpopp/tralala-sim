# SCA31_BEAN1 (spinocerebellar ataxia type 31)

**Summary**
- BEAN1 (HGNC:24160), + strand, intron 4. It shares the intron with TK2 on the opposite strand. This is an **insertion locus**.
- The reference holds a (TAAAA)n-family tract, written as AATAA on +: about 14 units in hg19 and hg38 and about 19 on CHM13, each with one frameshifted unit near the 3' end. No build contains TGGAA, so all are normal.
- Pathogenic alleles carry a 2.5-3.8 kb complex pentanucleotide insertion with a long (TGGAA)n stretch. Control insertions are 1.5-2.0 kb and lack TGGAA (PMID 19878914; ClinVar VCV000000733).
- Units: STRchive and STRipy count TGGAA inside the insertion (pathogenic 110-760, normal 0).
- The seed lists AATAG (TAGAA) as pathogenic as well. I record a conflict: TGGAA is the determinant, and TAGAA is an insertion component.
- Model: **motif_replacement / insertion**. A grammar prefix (TAAAA)n, an optional insertion block, then a suffix (TAAAA)n. Allele classes: none, benign insertion, pathogenic insertion.
- GenCC: Strong (Labcorp), AD. ClinGen: none. There is no GeneReviews chapter: seed NBK535148 is a generic table, and the nearest chapter is NBK1138.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:24160 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000536005.7 / NM_001178020.3 | hgnc_get_gene_cross_references |
| Region / strand | Intron 4/4, +; TK2 intron on the opposite strand | seed; PMID 19878914 |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr16:66524299-66524369 | (AATAA)12 then 2 TAAAA-phase units (70 bp) | confirm; STRipy starts +2 (66524301), nested |
| hg38 | chr16:66490396-66490466 | same | confirm |
| T2T | chr16:72284666-72284761 | (AATAA)17 + 2 (95 bp) | confirm |

The interval marks the insertion site only. The insertion breakpoint on hg38 was not mapped; ClinVar gives NG_021403.2:g.68486_68487.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0007296 / ORPHA:217012 / 117210 | GeneFoundry; seed |
| Inheritance / mechanism | AD; (UGGAA)n RNA foci, RNA GoF | seed; PMID 19878914 |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | Strong (Labcorp), Supportive (Orphanet), Limited (Ambry) | gencc_get_genes_curations |
| HPO | 21 annotations | hpo_get_phenotypes_for_gene |
| PanelApp | 5 panels, gene-level max red | panelapp_get_panels_for_genes |
| GeneReviews | NBK1138:0008 (SCA31 AD, common in Japan) | genereviews_search_passages |

## Ranges
| Source | Normal | Pathogenic | Convention |
|---|---|---|---|
| STRchive | (none given) | 110-760 | pure TGGAA units within the insertion |
| STRipy | 0 | ≥110 | TGGAA count (nested) |
| Sato 2009 (PMID 19878914) | no insertion, or 1.5-2.0 kb insertion without TGGAA | 2.5-3.8 kb insertion with (TGGAA)n | bp |
| ClinVar VCV000000733 | | insN[2500_3800] | bp |
| **Chosen** | 0 TGGAA | TGGAA 110-760 inside a 2.5-3.8 kb insertion | both |

## Motifs
| Unit | Role | Source |
|---|---|---|
| TAAAA (AATAA) | reference tract | UCSC; seed |
| TGGAA (AATGG) | pathogenic determinant | PMID 19878914 |
| TAGAA (AATAG), TAAAATAGAA | insertion components | seed; (unverified) composition |

## Assays and callers
TGGAA RP-PCR (PMID 22992774), long-range PCR, Southern blot, nanopore (PMID 36289212). Callers: TRGT and LongTR with a multi-motif catalogue (inferred).

## Modelling class
**motif_replacement**. The insertion is an optional segment made of several self-looping blocks, and its length model is in kb. Engine needs: insertion segment grammar, allele motif class, kb-scale lengths, anticipation.

## Gaps
- The order and length of blocks inside the insertion are not available.
- The hg38 breakpoint was not mapped.

## Unverified
- The TAGAA, TAAAA and TAAAATAGAA component list is from memory of the Sato 2009 full text. The abstract only says "complex penta-nucleotide repeats".
- pathogenic_max 760 was not checked against the primary paper.
