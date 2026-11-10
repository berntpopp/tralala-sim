# BPES_FOXL2 (FOXL2 polyalanine, single polyalanine tract (p.Ala221-Ala234), single coding exon)

Summary (<=10 lines):
- FOXL2: 14 Ala. STRchive interval is 43 bp; start must move +1 (all builds) to get 14 codons; STRipy agrees. Common allele is the 30-bp dup c.672_701dup (+10, 24 Ala).
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, zygosity_dependent_pathogenicity, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/BPES_FOXL2.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:1092 FOXL2 (3q22.3) | GeneFoundry hgnc_resolve_symbol HGNC:1092 |
| MANE Select | ENST00000648323.1 / NM_023067.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P58012 | same |
| Strand | - | seed identity.gene_strand; confirmed by reading frame |
| Region | single polyalanine tract (p.Ala221-Ala234), single coding exon | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chr3:138664861-138664904 | chr3:138664862-138664904 | 14 | off by +1 bp start / +0 bp end | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr3;start=138664862;end=138664904) |
| hg38 | chr3:138946019-138946062 | chr3:138946020-138946062 | 14 | off by +1 bp start / +0 bp end | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr3;start=138946020;end=138946062) |
| t2t | chr3:141687011-141687054 | chr3:141687012-141687054 | 14 | off by +1 bp start / +0 bp end | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr3;start=141687012;end=141687054) |

Reference codons (hg38, gene orientation): `GCGGCAGCCGCAGCGGCTGCAGCAGCTGCGGCTGCAGCCGCG`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Blepharophimosis, epicanthus inversus, and ptosis | seed disease.disease |
| MONDO | MONDO:0007201 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 110100 | seed disease.omim |
| Orphanet | ORPHA:126 | GeneFoundry orphanet_resolve_disease |
| Inheritance | AD, AR | seed; ClinGen/STRipy |
| Mechanism | GoF/LoF | seed disease.mechanism |
| ClinGen (gene level) | none | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0007201 BPES: Definitive (4); MONDO:0012169 POF3: Limited (1) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Definitive | seed disease.evidence |
| ClinVar | VCV000004854 c.672_701dup, pathogenic, 2 stars. | GeneFoundry clinvar_search_variants |
| PanelApp | green on 8 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 14 | - | 15-24 |
| STRipy FOXL2 | 14 | - | >=19 |
| GeneReviews NBK1441:0035 | 14 | - | 24 (14->24, ~24% of intragenic variants) |
| seed notes (PMID 15591279) | 14 | - | 19 homozygous (AR); 24 heterozygous (AD) |

**Chosen:** STRchive: benign 14, pathogenic 15-24. 14 is invariant, so any expansion is flagged. Simulator truth label: 24 het = AD pathogenic, 19 = pathogenic only when homozygous, 15-18 = expanded, unreported.

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCG': 4, 'GCA': 5, 'GCC': 2, 'GCT': 3} | UCSC sequence |
| +10 Ala 30-bp dup (14->24) | NM_023067.4:c.672_701dup p.Ala225_Ala234dup - VCV000004854 (pathogenic, 2 stars) | NBK1441:0036 |
| +5 Ala (14->19), homozygous | in_frame_insertion | notes.details |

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
| interrupted_str | codon_alphabet, in_frame_dup_of_ref_window, zygosity_dependent_pathogenicity, protein_consequence | One tract. The common allele is a duplication of the 30-bp 3' window of the tract. Pathogenicity depends on zygosity for the 19-Ala allele, so the variant catalog needs a per-allele inheritance tag. |

## Gaps
- Exact codon window of the 19-Ala allele not checked

## Unverified
- Seed notes say allelic dropout in short reads (PMID 42100494); not read
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
