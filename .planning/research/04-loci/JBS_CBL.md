# JBS_CBL: CBL 5' UTR CGG repeat (FRA11B fragile site, Jacobsen syndrome)

Summary (<=10 lines):
- CBL (11q23.3, HGNC:1541), plus strand. 5' UTR CGG repeat that forms the folate-sensitive fragile site FRA11B. Reference = **(CGG)11 + C in all three builds**. STRchive includes 1 trailing C; STRipy's interval is the pure 11 units.
- About 70% of alleles have 11 repeats (PMID 7603564). Ranges: STRchive benign 5-79, intermediate 80-100, pathogenic 101-300; STRipy 8-80 / 85-100 / >=101.
- **The disease mechanism is not a CBL gene effect.** An expanded, hypermethylated FRA11B is a breakage point for de novo distal 11q deletions in a subset of Jacobsen cases (PMID 7603564, 10767345). JBS itself is a contiguous-gene deletion syndrome. The ClinGen CBL Definitive entry is for the RASopathy (MONDO:0013308), **not this locus**.
- criTRia Definitive (14.5) for the fragile-site to JBS link. Inheritance AD (seed); STRipy says "Not inherited".
- Class: pure STR. Engine needs: methylation. The downstream 11q deletion is a structural consequence that tralala does not model.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | CBL, HGNC:1541, 11q23.3 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_005188.4 / ENST00000264033.6 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | P22681 / 165360 | same; seed |
| Region / strand | 5' UTR / + | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | Pure (CGG)11 | Verification |
|---|---|---|---|
| hg19 | chr11:119076999-119077033 | 119076999-119077032 | UCSC hg19; STRipy hg19 identical to the pure run |
| hg38 | chr11:119206289-119206323 | 119206289-119206322 | UCSC hg38; STRipy 119206289-119206322; page https://strchive.org/loci/jbs_cbl/ shows chr11:119206290-119206323 (1-based) |
| T2T | chr11:119226662-119226696 | 119226662-119226695 | UCSC hs1; flanks identical |

Boundary: STRchive includes 1 extra base (C) at the 3' end. That is a partial unit (11.3 copies); the run is unchanged.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Jacobsen syndrome (FRA11B) | seed; GeneFoundry mondo_resolve_disease OMIM:147791 -> MONDO:0007838; orphanet ORPHA:2308 |
| Inheritance | AD (seed). Deletions are mostly de novo; the expanded FRA11B allele is inherited (PMID 7603564) | seed; STRipy "Not inherited" |
| Mechanism | Fragile-site breakage -> terminal 11q deletion; DNA hypermethylation | seed (PMID 38467784, 19267933) |
| ClinGen | CBL-related disorder MONDO:0013308 Definitive AD (RASopathy GCEP, 2019). **Not relevant to the repeat** | GeneFoundry clingen_get_gene_validity |
| GenCC | CBL-related disorder Definitive (6); JMML Strong; Noonan Supportive. No Jacobsen entry | GeneFoundry gencc_get_genes_curations |
| criTRia | **Definitive**, 14.5 (genetic 12, experimental 2.5) | seed |
| HPO / PanelApp | Gene-level HPO terms are RASopathy terms (e.g. cryptorchidism HP:0000028), not JBS / 33 panels, green (RASopathy) | GeneFoundry hpo_get_phenotypes_for_gene, panelapp_get_panels_for_genes |
| ClinVar | no repeat record | NCBI esearch `CBL[title] AND EXPANSION` = 0 |

## Ranges (unit = CGG)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 5-79 | 80-100 | 101-300 |
| STRipy | 8-80 | 85-100 | >=101 |
| **Chosen** | 5-79 | 80-100 | 101-300 (STRchive: the bins are contiguous; STRipy leaves an 81-84 gap and overlaps at 80) |

"Pathogenic" here means a fragile-site-competent expansion. It is a risk for deletion in offspring, not a disease state in the carrier (inferred from PMID 7603564).

## Motifs and interruptions
Pure (CGG)n in every build. Composition changes in the STR are described in PMID 38467784 (not read).

## Assays and callers
Cytogenetics (folate-sensitive FRA11B), Southern blot, PCR. Diagnosis of JBS itself is by CMA/karyotype (deletion), not repeat sizing (inferred).

## Modelling class
**pure_str**. Engine features: `methylation` (expanded alleles are hypermethylated). The structural consequence (an 11q deletion distal to the repeat) is out of scope; note it only as metadata.

## Gaps
- No modelling of the deletion haplotype. A JBS benchmark would need a large-deletion SV, not a repeat.

## Unverified
- PMID 38467784 (sequence composition changes) was not read. It may contain interruption data.
- The 70% / 11-repeat figure was taken from the seed.
