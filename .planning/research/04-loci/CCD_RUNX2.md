# CCD_RUNX2 (RUNX2 polyalanine, polyalanine tract of the Q/A domain, coding exon 3 (MANE))

Summary (<=10 lines):
- RUNX2: 17 Ala, exact boundaries; STRchive ref_copies 15 is wrong. Immediately preceded by (CAG/CAA)x23 + GAG, so model as complex (polyQ + polyA).
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **complex**; engine features: codon_alphabet, segment_grammar, multi_tract_locus, incomplete_penetrance, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/CCD_RUNX2.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:10472 RUNX2 (6p21.1) | GeneFoundry hgnc_resolve_symbol HGNC:10472 |
| MANE Select | ENST00000647337.2 / NM_001024630.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q13950 | same |
| Strand | + | seed identity.gene_strand; confirmed by reading frame |
| Region | polyalanine tract of the Q/A domain, coding exon 3 (MANE) | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chr6:45390487-45390538 | chr6:45390487-45390538 | 17 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr6;start=45390487;end=45390538) |
| hg38 | chr6:45422750-45422801 | chr6:45422750-45422801 | 17 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr6;start=45422750;end=45422801) |
| t2t | chr6:45257567-45257618 | chr6:45257567-45257618 | 17 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr6;start=45257567;end=45257618) |

Reference codons (hg38, gene orientation): `GCGGCGGCGGCGGCTGCGGCGGCGGCGGCGGCTGCGGCGGCGGCAGCTGCA`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Cleidocranial dysplasia | seed disease.disease |
| MONDO | MONDO:0007340 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 119600 | seed disease.omim |
| Orphanet | ORPHA:1452 | GeneFoundry orphanet_resolve_disease |
| Inheritance | AD | seed; ClinGen/STRipy |
| Mechanism | LoF | seed disease.mechanism |
| ClinGen (gene level) | not in ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0007340 CCD1: Definitive (5); MONDO:0007984 MDMHB: Strong (3) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Definitive | seed disease.evidence |
| ClinVar | No polyalanine record found (GeneFoundry clinvar_search_variants, 'RUNX2 insAlaAlaAla', 0 hits). | GeneFoundry clinvar_search_variants |
| PanelApp | green on 9 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 4-17 | (18 in notes, non-pathogenic) | 20-27 |
| STRipy RUNX2 | 17 | - | >=20 |
| seed notes (PMID 26220009, 20560987, 40585427) | 17 | 18 | 20 (sporadic CCD), 27 (family); up to 23 seen in asymptomatic carriers |

**Chosen:** STRchive: benign 4-17, pathogenic 20-27, with reduced penetrance flagged for 20-23.

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCG': 12, 'GCT': 3, 'GCA': 2} | UCSC sequence |
| +3 Ala (17->20) | in_frame_insertion | critria_curation |
| +10 Ala (17->27) | in_frame_insertion | critria_curation |
| polyQ 23->27 | in_frame_insertion | notes.details |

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
| complex | codon_alphabet, segment_grammar, multi_tract_locus, incomplete_penetrance, protein_consequence | Two adjacent coding tracts on + strand: (CAG/CAA)x23 polyQ, one GAG (Glu) spacer, then (GCN)x17 polyA. polyQ hg38 0-based 45422678-45422747 (verified from sequence; same in T2T at 45257497-45257566). Grammar: [flank][polyQ body: alphabet CAG,CAA][GAG fixed][polyA body: GCN][flank]. |

## Gaps
- hg19 polyQ interval inferred, not fetched

## Unverified
- Penetrance at 20-23 Ala (PMID 40585427 not read)
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
