# PRTS_ARX (ARX polyalanine, pA2 (second polyalanine tract), coding exon 2)

Summary (<=10 lines):
- ARX pA2: 12 Ala (36 bp), exact in all builds. Recurrent 24-bp dup (c.441_464dup, ClinVar VCV000096455, 2 stars) makes 20 Ala. X-linked; shares a haplotype with pA1.
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, sex_dependent_copy_number, multi_tract_locus, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/PRTS_ARX.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:18060 ARX (Xp21.3) | GeneFoundry hgnc_resolve_symbol HGNC:18060 |
| MANE Select | ENST00000379044.5 / NM_139058.3 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q96QS3 | same |
| Strand | - | seed identity.gene_strand; confirmed by reading frame |
| Region | pA2 (second polyalanine tract), coding exon 2 | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chrX:25031646-25031682 | chrX:25031646-25031682 | 12 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=25031646;end=25031682) |
| hg38 | chrX:25013529-25013565 | chrX:25013529-25013565 | 12 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=25013529;end=25013565) |
| t2t | chrX:24597766-24597802 | chrX:24597766-24597802 | 12 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chrX;start=24597766;end=24597802) |

Reference codons (hg38, gene orientation): `GCCGCCGCGGCAGCCGCGGCCGCGGCCGCCGCGGCC`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Partington syndrome | seed disease.disease |
| MONDO | MONDO:0010654 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 309510 | seed disease.omim |
| Orphanet | ORPHA:94083 | GeneFoundry orphanet_resolve_disease |
| Inheritance | XR | seed; ClinGen/STRipy |
| Mechanism | LoF | seed disease.mechanism |
| ClinGen (gene level) | Definitive XL MONDO:0100062 (CGGV:assertion_3a535...); Definitive XL MONDO:0100148 (CGGV:assertion_ccf3a...) | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0010632 DEE1: Strong (1 submitter); MONDO:0010654 Partington syndrome: Supportive (1); MONDO:0100062 genetic DEE: Definitive (2); MONDO:0100148 XL complex NDD: Definitive (2); MONDO:0010317 XLID with/without seizures, ARX-related: Moderate (1) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Definitive | seed disease.evidence |
| ClinVar | VCV000096455 c.441_464dup, pathogenic, 2 stars (GeneFoundry clinvar_search_variants). | GeneFoundry clinvar_search_variants |
| PanelApp | green on 22 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 12 | - | 20 |
| STRipy ARX_2 | 12 | - | >=20 (PRTS, DEE1); >=23 (MRXARX) |
| criTRia / ClinVar | 12 | - | 20 (24-bp dup c.441_464dup, legacy c.428_451dup) |

**Chosen:** STRchive: benign 12, pathogenic 20. All sources agree; the recurrent allele is a single 24-bp duplication.

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCC': 7, 'GCG': 4, 'GCA': 1} | UCSC sequence |
| pA2 24-bp dup (12->20) | NM_139058.3:c.441_464dup (legacy c.428_451dup) - VCV000096455 (pathogenic, 2 stars) | VCV000096455 |

## Assays and callers
| Method | Note | Source |
|---|---|---|
| Targeted PCR + fragment analysis / Sanger | standard | seed notes.detection |
| Short reads | tract < read length, but GC-rich dropout | GeneReviews NBK1423:0036; seed notes |
| Long reads | spans tract | PMID 39900460 (inferred for this locus) |
| Callers | ExpansionHunter/GangSTR/HipSTR, TRGT/LongTR | (unverified per locus) |

## Modelling
| Class | Engine features | Note |
|---|---|---|
| interrupted_str | codon_alphabet, in_frame_dup_of_ref_window, sex_dependent_copy_number, multi_tract_locus, protein_consequence | Same haplotype as EIEE1_ARX (pA1, 84 bp away). X-linked: hemizygous males. The recurrent mutation is a duplication of a fixed 24-bp reference window, so sample it as a catalog allele, not as Markov-grown codons. |

## Gaps
- Population length distribution not recorded

## Unverified
- STRipy MRXARX cutoff >=23 on ARX_2 vs >=18 on ARX_1 looks swapped; not resolved
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
