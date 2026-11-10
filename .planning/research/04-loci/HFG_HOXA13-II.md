# HFG_HOXA13-II (HOXA13 polyalanine, tract II (middle), coding exon 1)

Summary (<=10 lines):
- HOXA13 tract II: 12 Ala, exact in all builds; pathogenic 18 (+6, 18-bp dup).
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, multi_tract_locus, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/HFG_HOXA13-II.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:5102 HOXA13 (7p15.2) | GeneFoundry hgnc_resolve_symbol HGNC:5102 |
| MANE Select | ENST00000649031.1 / NM_000522.5 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P31271 | same |
| Strand | - | seed identity.gene_strand; confirmed by reading frame |
| Region | tract II (middle), coding exon 1 | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chr7:27239444-27239480 | chr7:27239444-27239480 | 12 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr7;start=27239444;end=27239480) |
| hg38 | chr7:27199825-27199861 | chr7:27199825-27199861 | 12 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr7;start=27199825;end=27199861) |
| t2t | chr7:27335813-27335849 | chr7:27335813-27335849 | 12 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr7;start=27335813;end=27335849) |

Reference codons (hg38, gene orientation): `GCGGCGGCGGCCGCGGCTGCGGCGGCGGCCGCGGCC`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Hand-foot-genital syndrome 2 | seed disease.disease |
| MONDO | MONDO:0007698 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 140000 | seed disease.omim |
| Orphanet | ORPHA:2438 | GeneFoundry orphanet_resolve_disease |
| Inheritance | AD | seed; ClinGen/STRipy |
| Mechanism | LoF | seed disease.mechanism |
| ClinGen (gene level) | Definitive AD MONDO:0007698 (CGGV:assertion_a138e...) | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0007698 HFGS: Definitive (6); MONDO:0008301 Guttmacher syndrome: Supportive (1) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Limited | seed disease.evidence |
| ClinVar | No tract-II expansion among the 7 pathogenic HOXA13 ClinVar records. | GeneFoundry clinvar_search_variants |
| PanelApp | green on 15 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 12 | - | 18 |
| STRipy HOXA13_2 | 12 | - | >=18 |
| criTRia (PMID 12676922) | 12 | - | 18 (18-bp dup, 6-generation family) |

**Chosen:** STRchive: benign 12, pathogenic 18. All sources agree.

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCG': 8, 'GCC': 3, 'GCT': 1} | UCSC sequence |
| tract II 18-bp dup (12->18) | in_frame_dup_of_ref_window | critria_curation |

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
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
