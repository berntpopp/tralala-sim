# TOF_TBX1 — TBX1 C-terminal polyalanine (GCN) tract, tetralogy of Fallot (single case)

Summary:
- TBX1 polyAla: 15 Ala (mixed GCN), identical and normal in hg19/hg38/T2T; STRchive 45-bp interval exact.
- Single reported pathogenic allele: 25 Ala in one Turkish TOF patient (PMID 19948535).
- STRchive evidence **Limited**; ClinGen has no TBX1 assertion; GenCC lists TBX1 for conotruncal malformations/DiGeorge (gene-level), not TOF-by-repeat.
- Region sits in the 22q11.2 deletion interval; not relevant to read simulation but to copy-number realism (hemizygosity in del22q11 carriers).
- Model: interrupted STR over GCN codons; protein consequence.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | TBX1 / HGNC:11592 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000649276.2 / NM_001379200.1 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | O43435 | GeneFoundry HGNC xref |
| Band / strand | 22q11.21 / plus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 9 (GeneReviews: exon 9c, TBX1C isoform) | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `PHHHHHPVSP[A15]NMYSSAGAAP` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr22:19754285-19754330 (45 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr22;start=19754255;end=19754360) GCC GCC GCG GCC GCC GCC GCC GCT GCC GCA GCT GCC GCG GCC GCC | = STRchive | 15 (normal) |
| hg38 | chr22:19766762-19766807 (45 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr22;start=19766732;end=19766837) GCC GCC GCG GCC GCC GCC GCC GCT GCC GCA GCT GCC GCG GCC GCC | = STRchive | 15 (normal) |
| t2t | chr22:20143615-20143660 (45 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr22;start=20143585;end=20143690) GCC GCC GCG GCC GCC GCC GCC GCT GCC GCA GCT GCC GCG GCC GCC | = STRchive | 15 (normal) |

Boundaries exact (Pro upstream, Asn downstream).

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Tetralogy of Fallot (OMIM 187500) | seed |
| MONDO / Orphanet | MONDO:0008542 / ORPHA:3303 | seed |
| Inheritance / mechanism | AD / LoF/GoF (cytoplasmic aggregation) | seed |
| STRchive association / evidence | Mendelian / **Limited** (1 individual) | seed; criTRia |
| ClinGen | none | GeneFoundry clingen_get_gene_validity (0) |
| GenCC | no TOF entry; conotruncal Definitive | GeneFoundry gencc |
| PanelApp | 19 panels, green | GeneFoundry panelapp_resolve_gene |

## Ranges
Counting convention: Ala codons (GCN); 1 unit = 3 bp.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 15 | - | 25 |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 15 | - | 25 |
| STRipy | 15 | - | >=25 |
| PMID 19948535 | 15 | - | 25 (n=1) |

**Chosen:** 15 / 25 (point masses; single observation).

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif | GCN | GCN (confirm) |
| Interruptions | - | synonymous GCG, GCT, GCA within GCC string |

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
| Grammar | `{"segments": [{"name": "polyAla", "kind": "body", "reference_codons": "GCC GCC GCG GCC GCC GCC GCC GCT GCC GCA GCT GCC GCG GCC GCC"}]}` |
| Notes | Low-priority clinical locus; useful as a second 15-Ala GC-rich benchmark. |

## Gaps
- ClinVar not retrieved (timeout).
- Population allele spectrum not checked; STRchive page says many gnomAD large alleles failed manual review.

## Unverified
- Whether MANE NM_001379200.1 contains the exon 9C tract (coordinates verified on genome only).
