# HFG_HOXA13-III (HOXA13 polyalanine, tract III (most C-terminal, ends p.Ala133 per ClinVar HGVS), coding exon 1)

Summary (<=10 lines):
- HOXA13 tract III: 18 Ala in hg19/hg38 but **12 Ala in T2T-CHM13** (18-bp in-frame deletion; STRchive T2T interval is 36 bp and correct). Inside STRchive's benign 8-18 range, but not the modal allele.
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, multi_tract_locus, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/HFG_HOXA13-III.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:5102 HOXA13 (7p15.2) | GeneFoundry hgnc_resolve_symbol HGNC:5102 |
| MANE Select | ENST00000649031.1 / NM_000522.5 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P31271 | same |
| Strand | - | seed identity.gene_strand; confirmed by reading frame |
| Region | tract III (most C-terminal, ends p.Ala133 per ClinVar HGVS), coding exon 1 | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chr7:27239297-27239351 | chr7:27239297-27239351 | 18 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr7;start=27239297;end=27239351) |
| hg38 | chr7:27199678-27199732 | chr7:27199678-27199732 | 18 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr7;start=27199678;end=27199732) |
| t2t | chr7:27335684-27335720 | chr7:27335684-27335720 | 12 | exact; 12 Ala: 18-bp in-frame deletion vs hg38 (inside STRchive benign 8-18, but not the modal 18) | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr7;start=27335684;end=27335720) |

Reference codons (hg38, gene orientation): `GCTGCCGCCGCTGCTGCCGCGGCTGCCGCTGCAGCCGCCGCCGCCGCCGCCGCG`  
T2T: `GCTGCCGCCGCTGCAGCCGCCGCCGCCGCCGCCGCG`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Hand-foot-genital syndrome 3 | seed disease.disease |
| MONDO | MONDO:0007698 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 140000 | seed disease.omim |
| Orphanet | ORPHA:2438 | GeneFoundry orphanet_resolve_disease |
| Inheritance | AD | seed; ClinGen/STRipy |
| Mechanism | LoF | seed disease.mechanism |
| ClinGen (gene level) | Definitive AD MONDO:0007698 (CGGV:assertion_a138e...) | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0007698 HFGS: Definitive (6); MONDO:0008301 Guttmacher syndrome: Supportive (1) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Limited | seed disease.evidence |
| ClinVar | VCV000014891 c.366_389dup (P, 1 star); VCV000014895 c.366_392dup (P, 0 stars). | GeneFoundry clinvar_search_variants |
| PanelApp | green on 15 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 8-18 | - | 22-32 |
| STRipy HOXA13_3 | 18 | - | >=24 |
| ClinVar / criTRia | 18 | - | 26 (+8, c.366_389dup), 27 (+9, c.366_392dup), 32 (+14) |

**Chosen:** STRchive: benign 8-18, pathogenic 22-32. STRipy >=24 recorded; the smallest expansion I could verify is +8 (26).

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCT': 5, 'GCC': 10, 'GCG': 2, 'GCA': 1} | UCSC sequence |
| tract III +8 (18->26) | NM_000522.5:c.366_389dup p.Ala133_Ser134insAla[8] - VCV000014891 (P, 1 star) | VCV000014891 |
| tract III +9 (18->27) | NM_000522.5:c.366_392dup - VCV000014895 (P, 0 stars) | VCV000014895 |
| tract III +14 (18->32) | in_frame_insertion | critria_curation |
| tract III -6 (18->12), in STRchive benign range (significance of contractions unknown, GeneReviews) | in_frame_deletion | UCSC hs1 sequence |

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
| interrupted_str | codon_alphabet, in_frame_dup_of_ref_window, multi_tract_locus, protein_consequence | HOXA13 has three polyalanine tracts within 288 bp (hg38 III 27199678-27199732, II 27199825-27199861, I 27199924-27199966). Simulate them as one haplotype segment grammar: [flank][III][93 bp fixed][II][63 bp fixed][I][flank] (reference orientation). Expansions are stable over generations (GeneReviews NBK1423:0012), so no instability model. |

## Gaps
- Population allele-length distributions not recorded

## Unverified
- Whether the 12-Ala CHM13 allele is common in populations (gnomAD not queried)
- STRchive pathogenic_min 22 source
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
