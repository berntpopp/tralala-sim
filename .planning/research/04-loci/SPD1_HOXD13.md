# SPD1_HOXD13 (HOXD13 polyalanine, polyalanine tract, coding exon 1)

Summary (<=10 lines):
- HOXD13: 15 Ala in all builds (T2T has a synonymous GCG->GCA). STRchive pathogenic_max 23 is too low; literature reports +7 to +14 (22-29).
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/SPD1_HOXD13.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:5136 HOXD13 (2q31.1) | GeneFoundry hgnc_resolve_symbol HGNC:5136 |
| MANE Select | ENST00000392539.4 / NM_000523.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P35453 | same |
| Strand | + | seed identity.gene_strand; confirmed by reading frame |
| Region | polyalanine tract, coding exon 1 | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chr2:176957786-176957831 | chr2:176957786-176957831 | 15 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr2;start=176957786;end=176957831) |
| hg38 | chr2:176093058-176093103 | chr2:176093058-176093103 | 15 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr2;start=176093058;end=176093103) |
| t2t | chr2:176581179-176581224 | chr2:176581179-176581224 | 15 | exact; 15 Ala; codon 12 GCG->GCA synonymous vs hg38 | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr2;start=176581179;end=176581224) |

Reference codons (hg38, gene orientation): `GCGGCGGCGGCGGCAGCGGCGGCTGCGGCGGCGGCGGCGGCAGCC`  
T2T: `GCGGCGGCGGCGGCAGCGGCGGCTGCGGCGGCGGCAGCGGCAGCC`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Synpolydactyly 1 | seed disease.disease |
| MONDO | MONDO:0008513 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 186000 | seed disease.omim |
| Orphanet | ORPHA:295195 | GeneFoundry orphanet_resolve_disease |
| Inheritance | AD | seed; ClinGen/STRipy |
| Mechanism | GoF | seed disease.mechanism |
| ClinGen (gene level) | none | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0008513 SPD1: Strong (3); MONDO:0012544 brachydactyly-syndactyly: Definitive (3); MONDO:0008516 syndactyly type 5: Strong (2) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Definitive | seed disease.evidence |
| ClinVar | 29 pathogenic HOXD13 records listed (GeneFoundry clinvar_search_variants); record details timed out, so expansion records are not identified. | GeneFoundry clinvar_search_variants |
| PanelApp | green on 10 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 15 | - | 22-23 (contractions 8-11 also in notes) |
| STRipy HOXD13 | 15 | - | >=22 |
| PubTator PMID 40083654 | 15 | - | +7 to +14 Ala (22-29) |
| PubTator PMID 39900460 | 15 | - | 27-bp dup (+9 -> 24) found by long reads |

**Chosen:** Benign 15, pathogenic 22-29. STRchive's max of 23 excludes the +9..+14 alleles that the literature reports.

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCG': 11, 'GCA': 2, 'GCT': 1, 'GCC': 1} | UCSC sequence |
| +7 Ala (15->22) | in_frame_insertion | PMID:40083654 |
| +9 Ala 27-bp dup (15->24) | in_frame_dup_of_ref_window | PMID:39900460 |
| +14 Ala (15->29) | in_frame_insertion | PMID:40083654 |
| contraction to 8-11 Ala | in_frame_deletion | notes.details |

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
| interrupted_str | codon_alphabet, in_frame_dup_of_ref_window, protein_consequence | One tract on + strand. Severity and penetrance rise with expansion size (criTRia), so length -> phenotype is monotone; contractions are also pathogenic. |

## Gaps
- Which of the 29 ClinVar pathogenic records are expansions

## Unverified
- ref_copies 14 vs verified 15 codons
- Contraction phenotype (seed cites NBK535148; not read)
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
