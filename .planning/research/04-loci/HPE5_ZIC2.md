# HPE5_ZIC2 — ZIC2 polyalanine (GCN) tract, holoprosencephaly 5

Summary:
- ZIC2 C-terminal polyAla: 15 Ala (GCG-rich mixed GCN string) in hg19, hg38 and T2T; all normal.
- STRchive interval is 46 bp = 15 codons + 1 bp of the downstream GTG (Val); overlay trims end by 1 bp in all builds (STRipy agrees, 45 bp). Seed ref_copies 15.3 -> 15.
- Pathogenic: +10 Ala (25 total), recurrent, AD; ~40% of ZIC2 pathogenic variants per GeneReviews table.
- Evidence: STRchive Definitive; GenCC Definitive (5 submitters, MONDO:0012322); ClinGen has no ZIC2 curation in snapshot.
- Sizes 16-24 have no reported data; model the gap explicitly.
- Model: interrupted STR over GCN codon alphabet; protein consequence (Ala count).

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | ZIC2 / HGNC:12873 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000376335.8 / NM_007129.5 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | O95409 | GeneFoundry HGNC xref |
| Band / strand | 13q32.3 / plus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 3 (STRchive) | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `EPQSSSNLSP[A15]VSAVHRGGGS` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr13:100637702-100637748 (46 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr13;start=100637672;end=100637778) 15 GCN: GCG GCG GCG GCA GCG GCG GCG GCG GCT GCG GCG GCG GCG GCC GCG + G of GTG | chr13:100637702-100637747 | 15 (normal) |
| hg38 | chr13:99985448-99985494 (46 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr13;start=99985418;end=99985524) 15 GCN: GCG GCG GCG GCA GCG GCG GCG GCG GCT GCG GCG GCG GCG GCC GCG + G of GTG | chr13:99985448-99985493 | 15 (normal) |
| t2t | chr13:99196358-99196404 (46 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr13;start=99196328;end=99196434) 15 GCN: GCG GCG GCG GCA GCG GCG GCG GCG GCT GCG GCG GCG GCG GCC GCG + G of GTG | chr13:99196358-99196403 | 15 (normal) |

Flank sequences identical across builds. Boundary error: +1 bp at the 3' end in all three builds.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Holoprosencephaly 5 (OMIM 609637) | seed |
| MONDO / Orphanet | MONDO:0012322 / ORPHA:2162 | seed; GenCC |
| Inheritance / mechanism | AD / LoF (impaired DNA binding and transactivation, PMID 19177455, 15590697) | seed |
| STRchive association / evidence | Mendelian / Definitive | seed; criTRia |
| ClinGen | no assertion | GeneFoundry clingen_get_gene_validity (0 records) |
| GenCC | Definitive (5 submitters) | GeneFoundry gencc |
| PanelApp | 21 panels, green | GeneFoundry panelapp_resolve_gene |
| HPO | seed list (HPE spectrum terms) | seed disease.hpo_terms |

## Ranges
Counting convention: Ala codons (any GCN) in the tract; 1 unit = 3 bp.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 15 | - | 25 |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 15 | - | 25 |
| STRipy | 15 | - | >=25 |
| Primary PMID 11285244 | 15 | - | 25 (+10 Ala) |

**Chosen:** normal 15, pathogenic 25 (point mass); 16-24 undefined. Mild phenotype possible (doi:10.1016/j.gimo.2024.101607).

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif (both orientations) | GCN | GCN (confirm) |
| Interruptions | none | synonymous GCA (pos 4), GCT (pos 9), GCC (pos 14) within GCG |

## Assays and callers
| Assay / caller | Applicability | Source |
|---|---|---|
| PCR + capillary sizing; Sanger | Standard for short coding GCN tracts (alleles < 100 bp) | GeneReviews NBK535148 general text |
| Short-read WGS/WES | Whole allele spanned by 150-bp reads; GC-rich, low exome coverage likely | (inferred) from tract length; NBK1126 notes low NGS coverage of GC-rich exon 1 for PABPN1 |
| Callers | ExpansionHunter / TRGT / GangSTR style spanning-read genotyping should suffice | (inferred); catalogue membership unverified |

## Modelling class
| Item | Value |
|---|---|
| Class | interrupted_str |
| Engine features | protein_consequence, segment_grammar |
| Grammar | `{"segments": [{"name": "polyAla", "kind": "body", "reference_codons": "GCG GCG GCG GCA GCG GCG GCG GCG GCT GCG GCG GCG GCG GCC GCG"}]}` |
| Notes | Expansion is a large discrete jump (+10); length model = mixture of point masses, not geometric. |

## Gaps
- ClinVar not retrieved (timeout).
- No population distribution checked.

## Unverified
- Codon makeup of 25-Ala alleles.
- Exon number: STRchive says exon 3; not checked against MANE exon structure.
