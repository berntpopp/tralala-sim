# FRA7A_ZNF713: ZNF713 intron 1 CGG repeat (FRA7A fragile site)

Summary (<=10 lines):
- ZNF713 (7p11.2, HGNC:22043), plus strand. CGG repeat in the 5' intron / CpG island region.
- Reference: **(CGG)13 in hg19/hg38. In T2T-CHM13 it is (CGG)15**, and the **STRchive T2T start is 6 bp too late**: it misses 2 leading units. Corrected T2T 0-based start is 56047894.
- Ranges: benign 5-22 (176 controls), premutation 42-85, full mutation ~450 (one de novo proband with ASD). Premutations were partially or mosaically methylated, and the 85-repeat premutation in the mother was unmethylated.
- criTRia **Limited** (2.5 pts), GenCC Limited (autism, 1 submitter), no ClinGen, PanelApp max red. Not in STRipy.
- Class: pure STR. Engine needs: methylation (partial or mosaic in premutations), mosaicism.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | ZNF713, HGNC:22043, 7p11.2 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_182633.3 / ENST00000429591.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | Q8N859 / 616181 | same; seed |
| Region / strand | Intron 1 / + | seed |

## Coordinates (0-based half-open)
| Build | STRchive | Verified pure run | Verification |
|---|---|---|---|
| hg19 | chr7:55955293-55955332 | same, (GCG)13 = (CGG)13 phase-shifted | UCSC hg19 |
| hg38 | chr7:55887600-55887639 | same, 13 units | UCSC hg38; page https://strchive.org/loci/fra7a_znf713/ shows chr7:55887601-55887639 (1-based) |
| T2T | chr7:56047900-56047939 | **chr7:56047894-56047939, 15 units** | UCSC hs1: the STRchive left flank `...ccaccGCGGCG` contains 2 more units. **Boundary error 6 bp** |

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Autism spectrum disorder associated with FRA7A | seed; MONDO:0005258 (ASD), MONDO:0005260 (autism) via GeneFoundry mondo_resolve_disease |
| Inheritance | AD (seed). The full mutation arose de novo from a maternal premutation | PMID 25196122 abstract |
| Mechanism | CpG island hypermethylation and reduced ZNF713 in the full mutation; premutations showed variable expression, including overexpression | PMID 25196122 |
| ClinGen | none | GeneFoundry clingen_get_gene_validity: not_found |
| GenCC | autism MONDO:0005260 Limited (1 submitter) | GeneFoundry gencc_get_genes_curations |
| criTRia | **Limited**, 2.5 (genetic 2.0, experimental 0.5), M. Weiner 2025-08-18 | seed |
| HPO / PanelApp | 0 terms / 2 panels, max red | GeneFoundry hpo_get_phenotypes_for_gene, panelapp_get_panels_for_genes |
| ClinVar | no repeat record (coding SNVs only) | NCBI esearch `ZNF713[title]` |
| STRipy / GeneReviews | not in STRipy; no chapter | api.stripy.org/locus/ZNF713 "Invalid locus" |

## Ranges (unit = CGG)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 5-22 | 42-85 | 450-450 |
| PMID 25196122 | 5-22 (controls) | 85 (unmethylated, mother); siblings' premutations partially methylated | ~450 |
| **Chosen** | 5-22 | 42-85 | 450 as a point estimate; simulate 400-500 (inferred spread) |

## Motifs and interruptions
Pure (CGG)n in every build. No interruptions are reported.

## Assays and callers
Cytogenetics (folate-sensitive fragile site), Southern blot, PCR, bisulfite methylation analysis (PMID 25196122). No long-read study was found.

## Modelling class
**pure_str**. Engine features: `methylation` (partial or mosaic states, not just on/off), `mosaicism` (mitotic instability of the premutation).

## Gaps
- One full-mutation case only, so there is no real pathogenic range.
- No T2T coordinate correction exists upstream (STRchive).

## Unverified
- Whether STRchive's hg38 interval was lifted to T2T (which would explain the 6-bp offset; inferred).
