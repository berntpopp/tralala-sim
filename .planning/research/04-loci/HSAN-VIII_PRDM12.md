# HSAN-VIII_PRDM12 — PRDM12 polyalanine (GCC) tract, HSAN VIII (biallelic)

Summary:
- hg19/hg38: (GCC)11 GCG = 12 Ala (normal). **T2T-CHM13: (GCC)8 GCG = 9 Ala** - a different, still-normal allele (STRchive's own T2T interval is 27 bp).
- STRchive intervals are frame-shifted by 1 bp in all builds; overlay moves them +1 bp (whole codons). STRipy counts only the 11 GCC (33 bp).
- Pathogenic: homozygous 18-19 Ala in 2 consanguineous families (PMID 26005867); AR, LoF. Normal 7-14 (HGMD via GeneReviews table).
- Evidence: STRchive/criTRia Moderate; GenCC Definitive (gene-level, MONDO:0014662); not in ClinGen snapshot.
- Model: STR with fixed GCG suffix; biallelic genotype required for affected truth label.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | PRDM12 / HGNC:13997 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000253008.3 / NM_021619.3 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q9H4Q4 | GeneFoundry HGNC xref |
| Band / strand | 9q34.12 / plus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 5 (C-terminus) | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `PAPHAHAPAL[A12]HHLPAMVL*` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr9:133556992-133557028 (36 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr9;start=133556962;end=133557058) (GCC)11 GCG | chr9:133556993-133557029 | 12 (normal) |
| hg38 | chr9:130681605-130681641 (36 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr9;start=130681575;end=130681671) (GCC)11 GCG | chr9:130681606-130681642 | 12 (normal) |
| t2t | chr9:142886568-142886595 (27 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr9;start=142886538;end=142886625) (GCC)8 GCG; flanks identical to hg38 | chr9:142886569-142886596 | 9 (normal) |

T2T differs from GRCh38 by -3 GCC; flanks identical. Seed ref_copies 12 is correct for hg38 only.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | HSAN VIII (OMIM 616488) | seed |
| MONDO / Orphanet | MONDO:0014662 / ORPHA:478664 | seed; GenCC |
| Inheritance / mechanism | AR (biallelic) / LoF | seed |
| STRchive association / evidence | Mendelian / **Moderate** | seed; criTRia |
| ClinGen | none | GeneFoundry clingen_get_gene_validity not_found |
| GenCC | Definitive | GeneFoundry gencc |
| PanelApp | 13 panels, green | GeneFoundry panelapp_resolve_gene |

## Ranges
Counting convention: Ala codons (GCN) in the tract including the terminal GCG; STRipy counts GCC only (= GCN - 1).

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 7-14 | - | 18-19 |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 7-14 | - | 18-19 |
| STRipy (GCC only) | <=14 (listed as min 14) | - | >=18 |
| PMID 26005867 | 12 (ref) | - | 18, 19 homozygous |

**Chosen:** 7-14 normal, 15-17 undefined, 18-19 pathogenic when biallelic.

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif | CCG (ref phase) | GCC in frame; CCG is a rotation. Confirm. |
| Interruptions | - | terminal GCG (fixed suffix) |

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
| Engine features | segment_grammar, protein_consequence, biallelic_genotype_label, per_build_reference_allele |
| Grammar | `{"segments": [{"name": "GCC_body", "kind": "body", "unit": "GCC", "ref_count": 11}, {"name": "GCG", "kind": "fixed", "seq": "GCG"}]}` |
| Notes | Good test that the engine takes reference copy number per build, not per locus. |

## Gaps
- ClinVar not retrieved (timeout).
- Population frequency of 15-17 Ala alleles unknown.

## Unverified
- STRipy NormalRange (min 14, max null) looks like a data-entry inversion.
