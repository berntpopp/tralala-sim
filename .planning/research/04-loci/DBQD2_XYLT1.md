# DBQD2_XYLT1: XYLT1 promoter GGC repeat (Baratela-Scott syndrome / DBQD2)

Summary (<=10 lines):
- XYLT1 (16p12.3, HGNC:15516), minus strand. Gene-orientation GGC (reference GCC/CCG) in the promoter / exon 1 region. **The repeat is missing from hg19/hg38.** Those builds contain only a 15-bp (GCC)5 remnant. T2T-CHM13 contains the full locus (PMID 30554721: "not present in the reference genome"; seed note: 238 bp missing from hg38).
- T2T structure (reference orientation): `(GCC)7 | TCGGCTCGCCGCTGCTCCTCCTCC (24-bp spacer) | (GCC)8 GCT (GCC)7`. This matches the seed `locus_structure` (internal repeat, interruption, pathogenic repeat). The seed's `ref_copies` 0.0 reflects hg38 and is wrong for T2T.
- Ranges: benign 0-20 (STRchive) / 9-20 (STRipy); pathogenic 72-110 (STRchive, which actually means "the threshold lies between 72 and 110") / >=110 (STRipy). There is no true upper bound.
- AR: biallelic expansion, or expansion in trans with a SNV or the 16p13 deletion. Mechanism: exon 1 hypermethylation and silencing. **Methylation is an allele attribute.**
- Class: **complex** (internal GCC tract + fixed spacer + the pathogenic GCC tract, which has a GCT interruption). hg19/hg38 packs need a T2T-derived sequence patch.
- criTRia Moderate (8.5); GenCC Strong for DBQD2; no ClinGen.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | XYLT1, HGNC:15516, 16p12.3 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_022166.4 / ENST00000261381.7 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | Q86Y38 / 608124 | same; seed |
| Region / strand | 5' promoter (STRchive) / 5' UTR (STRipy) / - | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | Reference content | Verification |
|---|---|---|---|
| hg19 | chr16:17564764-17564779 (15 bp) | (GCC)5. The right flank `cccctcccc...` differs from T2T, so the locus is truncated | UCSC hg19 |
| hg38 | chr16:17470907-17470922 | (GCC)5, truncated | UCSC hg38; STRipy uses the same 15-bp interval; page https://strchive.org/loci/dbqd2_xylt1/ shows chr16:17470908-17470922 (1-based) |
| T2T | chr16:17477909-17478002 (93 bp) | full structure (above); left flank identical to hg38 | UCSC hs1. Pathogenic tract = 17477954-17478002 (inferred from the triplet parse) |

**Reference allele:** not normal-representative in hg19/hg38 (a sequence gap). T2T is normal: the pathogenic tract has 15 GCC + 1 GCT = 16 triplets (<=20).

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Baratela-Scott syndrome / Desbuquois dysplasia 2 | seed; GeneFoundry mondo_resolve_disease OMIM:615777 -> MONDO:0014343; orphanet ORPHA:1425 "Desbuquois syndrome" |
| Inheritance | AR | seed; HPO HP:0000007 |
| Mechanism | LoF: exon 1 hypermethylation, severely reduced expression of the methylated allele. 50% of disease alleles in 10 families; absent in 130 controls | PMID 30554721 abstract (NCBI efetch) |
| ClinGen | no assertion | GeneFoundry clingen_get_gene_validity (0 records) |
| GenCC | DBQD2 Strong (3 submitters); Desbuquois Supportive; XYLT1-CDG Supportive | GeneFoundry gencc_get_genes_curations |
| criTRia | **Moderate**, 8.5 (genetic 6, experimental 2.5) | seed |
| HPO | Cleft palate HP:0000175, Bifid uvula HP:0000193, Microcephaly HP:0000252 (141 total) | GeneFoundry hpo_get_phenotypes_for_gene |
| PanelApp | 17 panels, max green | GeneFoundry panelapp_get_panels_for_genes |
| ClinVar | no repeat record found | NCBI esearch `XYLT1[title] AND EXPANSION` = 0 |
| Key paper | LaCroix AJ et al. Am J Hum Genet 2019;104:35-44, PMID 30554721 | GeneFoundry pubtator_search_literature |

## Ranges (unit = GGC in the pathogenic tract)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 0-20 | - | 72-110 |
| STRipy | 9-20 | - | >=110 |
| T2T reference | 16 (with one GCT) | - | - |
| **Chosen** | 9-20 (STRipy; a 0 count is only an hg38 artefact) | 21-109 uncertain | >=110 for definite; 72-109 flagged uncertain. Upper bound unverified (Southern-sized; not in the abstract) |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Internal (non-pathogenic) tract | (GCC)7 | T2T sequence; seed `locus_structure` |
| Fixed spacer | TCGGCTCGCCGCTGCTCCTCCTCC | seed `locus_structure`; matches UCSC hs1 |
| Pathogenic tract | (GCC)8 GCT (GCC)7 in T2T | UCSC hs1 (this work). The GCT interruption is not mentioned in the seed |

## Assays and callers
Bisulfite sequencing (exon 1 methylation), Southern blot, and repeat-expansion analysis of genome data (PMID 30554721). hg38-based callers need a T2T or patched catalogue entry. ExpansionHunter on hg38 cannot represent the missing sequence (inferred).

## Modelling class
**complex**: two adjacent tracts plus a spacer; the pathogenic body has a GCT interruption state. Engine features: `methylation`, `segment_grammar`, reference patch for hg19/hg38 (sequence missing from the assembly).

## Gaps
- The pathogenic upper bound and the mosaicism of expanded alleles are not characterised in the sources I read.
- Whether the GCT interruption is polymorphic in normal alleles is unknown.

## Unverified
- The "238 bp missing from hg38" figure comes from the seed; I only confirmed that the hg38 right flank diverges.
- The exact T2T pathogenic-tract boundaries are my inference from the triplet parse.
