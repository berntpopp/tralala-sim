# CCHS_PHOX2B (PHOX2B polyalanine, second polyalanine tract (p.Ala241-Ala260), coding exon 3)

Summary (<=10 lines):
- PHOX2B tract 2: 20 Ala. STRchive interval is off by 1 bp in all builds (shift -1). Pathogenic floor set to 24 per GeneReviews (STRchive 26). NPARM frameshifts inside the tract need sub-unit indels.
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, sub_unit_frameshift_indels, mosaicism, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/CCHS_PHOX2B.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:9143 PHOX2B (4p13) | GeneFoundry hgnc_resolve_symbol HGNC:9143 |
| MANE Select | ENST00000226382.4 / NM_003924.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q99453 | same |
| Strand | - | seed identity.gene_strand; confirmed by reading frame |
| Region | second polyalanine tract (p.Ala241-Ala260), coding exon 3 | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chr4:41747989-41748049 | chr4:41747988-41748048 | 20 | off by -1 bp start / -1 bp end | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr4;start=41747988;end=41748048) |
| hg38 | chr4:41745972-41746032 | chr4:41745971-41746031 | 20 | off by -1 bp start / -1 bp end | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr4;start=41745971;end=41746031) |
| t2t | chr4:41719745-41719805 | chr4:41719744-41719804 | 20 | off by -1 bp start / -1 bp end | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr4;start=41719744;end=41719804) |

Reference codons (hg38, gene orientation): `GCAGCAGCAGCGGCGGCGGCCGCGGCAGCGGCGGCGGCGGCAGCGGCAGCGGCGGCAGCT`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Congenital central hypoventilation syndrome | seed disease.disease |
| MONDO | MONDO:0800026 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 209880 | seed disease.omim |
| Orphanet | ORPHA:661 | GeneFoundry orphanet_resolve_disease |
| Inheritance | AD | seed; ClinGen/STRipy |
| Mechanism | LoF/GoF | seed disease.mechanism |
| ClinGen (gene level) | Definitive AD MONDO:0800026 (CGGV:assertion_5ed68...); Definitive AD MONDO:0020493 (CGGV:assertion_07133...) | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0800026 CCHS1: Definitive (5); MONDO:0020493 Haddad syndrome: Definitive (2); MONDO:0700041 neuroblastoma susceptibility 2: Definitive (2) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Definitive | seed disease.evidence |
| ClinVar | Many PARM and NPARM records (59 hits for gene search); e.g. VCV001323446, VCV000006010 (both 2 stars). | GeneFoundry clinvar_search_variants |
| PanelApp | green on 18 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 9-20 | 21-25 | 26-33 |
| GeneReviews NBK1427:0004 | 20 (also 9,13,14,15; 7 in NBK1427:0044) | 21-23 (VUS) | 24, some 25: full penetrance, later onset; 26-33 neonatal |
| STRipy PHOX2B | 20 | - | >=24 |

**Chosen:** GeneReviews: benign 7-20, intermediate (VUS) 21-23, pathogenic 24-33. STRchive puts 24-25 in 'intermediate', but GeneReviews calls them fully penetrant with later onset, and STRipy agrees (>=24).

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCA': 7, 'GCG': 11, 'GCC': 1, 'GCT': 1} | UCSC sequence |
| PARM +5 (20/25) | NM_003924.4:c.779_780insGGCGGCGGCGGCAGC p.Ala256_Ala260dup - VCV000988333 (P, 1 star) | VCV000988333 |
| PARM +6 (20/26) | NM_003924.4:c.726_743dup p.Ala255_Ala260dup - VCV001323446 (P, 2 stars) | VCV001323446 |
| PARM +7 (20/27) | NM_003924.4:c.776_777insGGCGGCCGCGGCAGCGGCGGC - VCV001760500 (P, 1 star) | VCV001760500 |
| PARM +10 (20/30) | NM_003924.4:c.750_779dup p.Ala251_Ala260dup - VCV001323445 (P, 1 star) | VCV001323445 |
| PARM +12 (20/32) | NM_003924.4:c.732_767dup - VCV003345118 (P, 0 stars) | VCV003345118 |
| NPARM 38-bp deletion in tract (frameshift) | NM_003924.4:c.722_759del p.Ala241fs - VCV000006010 (P, 2 stars) | VCV000006010 |
| NPARM 1-bp dup upstream of tract (frameshift) | NM_003924.4:c.618dup p.Ser207fs - VCV000006009 (P, 2 stars) | VCV000006009 |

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
| interrupted_str | codon_alphabet, in_frame_dup_of_ref_window, sub_unit_frameshift_indels, mosaicism, protein_consequence | PARMs are in-frame GCN insertions; NPARMs include out-of-frame indels inside the tract (GeneReviews NBK1427:0005), so the engine must allow indels that are not a whole number of units and report a frameshift protein consequence. Low-level parental mosaicism for PARMs and NPARMs is reported (GeneReviews NBK1427:0044). A first 9-Ala tract is also in exon 3 but is not a STRchive locus. |

## Gaps
- 9-Ala tract 1 coordinates not recorded
- Whole-gene / exon 3 deletions (NPARM subset) out of scope for a TR simulator

## Unverified
- ClinVar VCV003348471 (c.741...[3], +14 Ala would be 34 > documented max 33); 0 stars, not used
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
