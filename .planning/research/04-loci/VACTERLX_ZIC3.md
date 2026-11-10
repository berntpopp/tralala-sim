# VACTERLX_ZIC3 — ZIC3 polyalanine (GCC) tract, X-linked VACTERL/heterotaxy

Summary:
- ZIC3 polyAla: (GCC)8 GCT GCC = 10 Ala, identical in hg19/hg38/T2T, all normal; STRchive 30-bp interval exact.
- Seed motifs.ref_copies = 9.0 is wrong: the interval holds 10 codons (STRchive notes and GeneReviews also give 10). Overridden to 10.
- Pathogenic 12 (+2 Ala) in a single VACTERL fetus; 11 (intermediate) in an OAVS family; 12 also seen in 3 apparently unaffected long-read cohort individuals (PMID 42686677).
- Association is weak: STRchive Limited, single case. ClinGen Definitive (XL) applies to ZIC3 gene vs heterotaxy CHD, not to the repeat.
- X-linked: sex-dependent copy number and X-inactivation skew relevant.
- Model: interrupted STR (GCC with a GCT at position 9); +1/+2 codon alleles need exact-length truth.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | ZIC3 / HGNC:12874 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000287538.10 / NM_003413.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | O60481 | GeneFoundry HGNC xref |
| Band / strand | Xq26.3 / plus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 1 | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `GLNPFGDSTH[A10]FKLSPAAAHD` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chrX:136648985-136649015 (30 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=136648955;end=136649045) (GCC)8 GCT GCC = 10 Ala | = STRchive | 10 (normal) |
| hg38 | chrX:137566826-137566856 (30 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=137566796;end=137566886) (GCC)8 GCT GCC = 10 Ala | = STRchive | 10 (normal) |
| t2t | chrX:135876774-135876804 (30 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chrX;start=135876744;end=135876834) (GCC)8 GCT GCC = 10 Ala | = STRchive | 10 (normal) |

Boundaries exact (His upstream, Phe downstream) in all builds.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | X-linked VACTERL (OMIM 314390) | seed |
| MONDO | MONDO:0010752 | seed; GenCC |
| Inheritance / mechanism | XR / unknown | seed |
| STRchive association / evidence | Mendelian / **Limited** (one patient) | seed; criTRia (Singular 3.5) |
| ClinGen | Definitive XL for MONDO:1060197 (gene-level) | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive (gene-level) | GeneFoundry gencc |
| PanelApp | 31 panels, green | GeneFoundry panelapp_resolve_gene |
| HPO | seed list (24 terms) | seed |

## Ranges
Counting convention: Ala codons (GCN); 1 unit = 3 bp.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 10 | 11 | 12 |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 10 | - | 12 |
| STRipy | 10 | - | >=12 |
| Primary PMID 20452998 / 32639022 / 42686677 | 10 | 11 (OAVS family) | 12 (1 VACTERL; also 3 unaffected carriers) |

**Chosen:** STRchive: 10 / 11 / 12, flagged low-penetrance and weak-evidence.

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif | GCN | GCN; dominant codon GCC (STRipy: GCC) |
| Interruptions | notes: (GCC)8(GCT)(GCC) | confirmed in all builds |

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
| Engine features | sex_dependent_copy_number, x_inactivation_skew (optional), protein_consequence, segment_grammar |
| Grammar | `{"segments": [{"name": "GCC_run", "kind": "body", "unit": "GCC", "ref_count": 8}, {"name": "GCT", "kind": "fixed"}, {"name": "GCC_tail", "kind": "fixed", "unit": "GCC"}]}` |
| Notes | Tiny +1/+2 changes; good benchmark for single-unit length accuracy in GC-rich sequence. |

## Gaps
- ClinVar not retrieved (timeout).
- No population frequency of 11/12 alleles extracted.

## Unverified
- Where expansions occur within the tract (GCC run assumed).
- PMID 42686677 details read only via STRchive notes.
