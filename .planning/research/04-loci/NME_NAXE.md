# NME_NAXE: NAXE promoter GGGCC repeat (NAXE-related mitochondrial encephalopathy)

Summary (<=10 lines):
- NAXE (1q22, HGNC:18453), plus strand. A GGGCC pentamer in the promoter / 5' UTR. Reference = **(GGGCC)3 + GGG in hg19/hg38** and **(GGGCC)5 + GGG in T2T-CHM13**. All are normal (benign 2-7).
- One proband only (Japanese cohort): biallelic expansion of about 200 units from **maternal chromosome 1 UPD**. The expansion is hypermethylated, with marked loss of NAXE RNA, protein and nascent promoter transcripts (PMID 39455596). **Methylation is an allele attribute.**
- **criTRia Limited (5.0)**, STRchive evidence Limited. The gene itself is ClinGen Definitive (mitochondrial disease, AR) and GenCC Strong for PEBEL1, but these are for SNVs.
- ClinVar has the repeat: VCV003381841 "NAXE, (GGGCC)n REPEAT EXPANSION, PROMOTER", Pathogenic (OMIM-sourced).
- Class: pure STR. Engine needs: methylation, and biallelic/UPD genotypes (both haplotypes expanded, identical).

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | NAXE, HGNC:18453, 1q22 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_144772.3 / ENST00000368235.8 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | Q8NCW5 / 608862 | same; seed |
| Region / strand | 5' UTR (STRchive) / promoter (paper) / + | seed; PMID 39455596 |

## Coordinates (0-based half-open)
| Build | STRchive | Content | Verification |
|---|---|---|---|
| hg19 | chr1:156561557-156561575 (18 bp) | (GGGCC)3 GGG | UCSC hg19 |
| hg38 | chr1:156591765-156591783 | (GGGCC)3 GGG | UCSC hg38; page https://strchive.org/loci/nme_naxe/ shows chr1:156591766-156591783 (1-based) |
| T2T | chr1:155728131-155728159 (28 bp) | **(GGGCC)5 GGG** | UCSC hs1; flanks identical |

The interval includes a 3-bp partial unit. The phase is ambiguous: GGCCG x3 starting at +1 is equivalent, and the seed gene orientation CCGGG is the same cyclic class.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | NAXE-related mitochondrial encephalopathy (PEBEL1) | seed; GeneFoundry mondo_resolve_disease OMIM:617186 -> MONDO:0020781; orphanet ORPHA:555407 |
| Inheritance | AR (the homozygous expansion came from UPD) | seed; PMID 39455596 |
| Mechanism | LoF via promoter silencing and CpG hypermethylation | PMID 39455596 abstract |
| ClinGen (gene-level) | mitochondrial disease MONDO:0044970 Definitive AR (2024-02-22); Leigh syndrome MONDO:0009723 Limited AR | GeneFoundry clingen_get_gene_validity |
| GenCC | mitochondrial disease Definitive; PEBEL1 MONDO:0020781 Strong (2); Leigh Limited | GeneFoundry gencc_get_genes_curations |
| criTRia (repeat-specific) | **Limited**, 5.0 (genetic 2, experimental 3), M. Weiner 2025-08-12, 1 publication | seed |
| ClinVar | VCV003381841 (GGGCC)n expansion, Pathogenic, 0 stars | GeneFoundry clinvar_search_variants; NCBI esummary |
| HPO | Torticollis HP:0000473, Strabismus HP:0000486, Ptosis HP:0000508 (69 total) | GeneFoundry hpo_get_phenotypes_for_gene |
| PanelApp | 17 panels, max green (gene-level) | GeneFoundry panelapp_get_panels_for_genes |

## Ranges (unit = GGGCC)
| Source | Normal | Pathogenic |
|---|---|---|
| STRchive | 2-7 (484 control alleles) | 200-200 |
| PMID 39455596 | - | "as long as ~200" |
| **Chosen** | 2-7 | ~200 (point estimate; simulate 180-220, inferred) |

## Motifs and interruptions
Pure in the reference. No interruptions are reported.

## Assays and callers
Long-read sequencing found the expansion; RP-PCR and Southern blot were used for family testing; NET-CAGE for transcription (seed criTRia; PMID 39455596). The locus is about 80% GC, so short reads will struggle (inferred).

## Modelling class
**pure_str**. Engine features: `methylation`, homozygous/UPD diploid configurations (no new engine feature needed if the config can set both haplotypes).

## Gaps
- One case, so there is no pathogenic range and no intermediate range.

## Unverified
- Whether expanded alleles are pure GGGCC (not stated in the abstract).
