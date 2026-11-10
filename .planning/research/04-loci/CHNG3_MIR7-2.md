# CHNG3_MIR7-2: 15q26.1 TTTG microsatellite (thyrotropin resistance / CHNG3)

Summary (<=10 lines):
- Non-coding (TTTG)4 STR inside a primate-specific **AluSx1** at 15q26.1. It is about 35 kb from the MIR7-2/MIR1179 locus, whose primate-specific thyroid enhancer the STR regulates (PMID 38714869). HGNC MIR7-2 (HGNC:31639) is an RNA gene with no MANE.
- Reference = **(TTTG)4 + TTT, normal, in all builds** (19 bp). Benign = 4 units.
- Pathogenic: a **contraction to (TTTG)3** (a 4-bp deletion; ClinVar VCV004685478, rs965243764, gene label "STRTS"). Also **SNVs inside the STR**: T>G in the 3rd unit (seed), and ClinVar "STRTS, T-C" (VCV004685479) and "T-G" (VCV004685480). This is a GoF mechanism.
- Evidence: 82 affected people in 12 families (PMID 38714869). STR changes in 137/989 congenital hypothyroidism vs 3/38,722 controls (PMID 38714868). **criTRia Strong (13.5)**; STRchive evidence Strong. ClinGen, GenCC, HPO and PanelApp have no gene entry.
- Class: **interrupted_str** (a length-3 or 4 pure STR plus a point-substitution state at a fixed unit position). No methylation. Tiny lengths, so this is a short-read-friendly locus.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | MIR7-2, HGNC:31639, 15q26.1, locus type "RNA, micro" | GeneFoundry hgnc_resolve_symbol |
| MANE | none (non-coding). RefSeq NR_029606; Ensembl ENSG00000207703 | GeneFoundry hgnc_get_gene_cross_references |
| OMIM gene | 620898 | seed |
| Region / strand | Non-coding, between DET1 and MIR7-2 / - (gene AAAC, reference GTTT/TTTG) | seed; criTRia description |

## Coordinates (0-based half-open)
| Build | STRchive | Content | Verification |
|---|---|---|---|
| hg19 | chr15:89112664-89112683 | (TTTG)4 TTT | UCSC hg19 |
| hg38 | chr15:88569433-88569452 | same | UCSC hg38; inside AluSx1 (88569428-88569631, minus strand; UCSC rmsk); page https://strchive.org/loci/chng3_mir7-2/ shows chr15:88569434-88569452 (1-based) |
| T2T | chr15:86324038-86324057 | same | UCSC hs1 |

The trailing TTT is a partial unit. The left flank `...ttgtttttc` is T-rich, so the unit boundaries are soft.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Nongoitrous congenital hypothyroidism 3 (thyrotropin resistance) / multinodular goiter | seed; GeneFoundry mondo_resolve_disease OMIM:609893 -> MONDO:0012360 |
| Inheritance | AD | seed |
| Mechanism | GoF: the mutant STR activates a thyroid-specific enhancer, upregulating MIR7-2/MIR1179 (PMID 38714869). PMID 38714868 describes it instead as disrupting a thyroid-specific repressor | NCBI efetch abstracts |
| ClinGen / GenCC | none (gene not in either) | GeneFoundry clingen_get_gene_validity, gencc_get_genes_curations |
| criTRia | **Strong**, 13.5 (genetic 12, experimental 1.5), M. Weiner 2025-08-18 | seed |
| ClinVar | VCV004685478 "STRTS, 4-BP DEL, TTTG (rs965243764)" Pathogenic; VCV004685479 "STRTS, T-C" Pathogenic; VCV004685480 "STRTS, T-G" Pathogenic | GeneFoundry clinvar_search_variants; NCBI esummary |
| HPO / PanelApp | 0 / not found | GeneFoundry |
| Orphanet | Congenital hypothyroidism ORPHA:442 (group term; inferred match) | GeneFoundry orphanet_resolve_disease |

## Ranges (unit = TTTG)
| Source | Normal | Pathogenic |
|---|---|---|
| STRchive | 4 | 3 (contraction) |
| PMID 38714869 | (TTTG)4 | deletions and SNVs |
| **Chosen** | 4 | 3; plus a 4-unit allele carrying a T>G or T>C SNV (position: 3rd unit for T>G per seed; the T>C position is unverified) |

## Motifs and interruptions
Reference is pure. The pathogenic variant catalog has 3 entries (del1 unit, T>G in unit 3, T>C).

## Assays and callers
PCR/Sanger or short-read WGS resolve it fully (19 bp). Linkage plus WGS were used (PMID 38714868). Long reads with Fiber-seq were used for function (PMID 38714869).

## Modelling class
**interrupted_str**: a TTTG self-loop; length 3 = pathogenic; an alternative unit state (TGTG or TTCG; inferred) at a fixed position. Engine features: `variant_catalog` with in-unit SNVs. No methylation or mosaicism.

## Gaps
- The exact SNV positions and bases (HGVS) are not in the seed. ClinVar has the OMIM-style titles only.
- Allele frequency of 5+ unit alleles in the population is not given.

## Unverified
- The T>C variant's unit position.
- "~35 kb downstream" is from the PMID 38714869 abstract; I did not check it against the annotation.
