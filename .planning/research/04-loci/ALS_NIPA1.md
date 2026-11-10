# ALS_NIPA1 — NIPA1 N-terminal GCG (polyalanine) tract, ALS modifier (disputed)

Summary:
- Reference (GCG)8 in all builds (pure run; flanked by GCA GCT GCG GCA upstream and GCC downstream, 13 Ala total). Normal.
- STRchive intervals are 26 bp (8.67 units) and the hg19 one is offset by 1 bp vs hg38; overlay sets the pure 24-bp (GCG)8 span (agrees with STRipy). Seed ref_copies 10.7 -> 8.
- The seed's '+' strand holds only for hg38/T2T; hg19 shows the reverse complement (CCG/CGC) because 15q11.2 is inverted between assemblies.
- Association: STRchive `association_type` **Modifier**, evidence **Disputed** (criTRia); Project MinE found equal expanded frequency in cases and controls (PMID 31286297); no association in Africans (PMID 34179866).
- Thresholds disagree: STRchive/STRipy pathogenic >=11; meta-analysis literature defines expanded as >8 GCG (cited in PMID 35464835). NIPA1 ClinGen: none; GenCC only SPG6 (coding variants).
- Model: interrupted STR (GCG body inside a fixed Ala-codon frame); label as risk allele, never as Mendelian pathogenic.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | NIPA1 / HGNC:17043 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000337435.9 / NM_144599.5 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q7RTP0 | GeneFoundry HGNC xref |
| Band / strand | 15q11.2 / plus in hg38/T2T, minus in hg19 (15q11.2 orientation differs between assemblies) | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 1 (N-terminus, codon 8 onward) | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `AGGMGT[A13]GEGARSPSP (A13 = GCA GCT GCG GCA (GCG)8 GCC)` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr15:23086363-23086389 (26 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr15;start=23086333;end=23086419) (CGC)8 on + strand (gene on minus in hg19) | chr15:23086366-23086390 | 8 (normal) |
| hg38 | chr15:22786677-22786703 (26 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr15;start=22786647;end=22786733) (GCG)8 then GCC | chr15:22786677-22786701 | 8 (normal) |
| t2t | chr15:20458510-20458536 (26 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr15;start=20458480;end=20458566) (GCG)8 then GCC; identical to hg38 | chr15:20458510-20458534 | 8 (normal) |

hg38 and T2T sequences and flanks identical. hg19 is the reverse complement with the same allele.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | ALS (OMIM 105400) | seed |
| MONDO / Orphanet | MONDO:0004976 / ORPHA:803 | seed |
| STRchive association / evidence | **Modifier** (tag proposed_modifier) / **Disputed** | seed disease.association_type, disease.evidence; criTRia Disputed |
| ClinGen | none | GeneFoundry clingen_get_gene_validity (0) |
| GenCC | SPG6 Strong only; no ALS | GeneFoundry gencc |
| PanelApp | 10 panels, green (gene-level) | GeneFoundry panelapp_resolve_gene |
| GeneReviews | no repeat passage found | GeneFoundry genereviews_search_passages (NIPA1 GCG ALS): only C9orf72 hits |
| Literature | PMID 22378146, 30342764 (association); 31286297, 34179866, 38667292 (null/mixed) | GeneFoundry pubtator_search_literature; seed |

## Ranges
Counting convention: pure GCG units of the (GCG)n run (STRipy, literature); the flanking GCA GCT GCG GCA and GCC are excluded.

| Source | Normal | Intermediate | Pathogenic / risk |
|---|---|---|---|
| STRchive seed | 6-10 | - | 11-56 (risk) |
| STRipy | 6-10 | - | >=11 |
| Meta-analysis (via PMID 35464835 text) | <=8 | - | >8 'expanded' |
| PMID 31286297 (Project MinE) | - | - | no association |

**Chosen:** keep STRchive 6-10 / >=11 as a **risk** class; record literature >8 as alternative threshold.

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif | CGG (ref orientation) | GCG in gene frame; CGG is a rotation. Confirm. |
| Interruptions | CAG, CTG, CCG (= GCA, GCT, GCC reported, PMID 40585427) | reference has GCA GCT GCG GCA upstream and GCC downstream; none inside the GCG8 |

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
| Engine features | segment_grammar, protein_consequence, build_dependent_strand, risk_allele_label |
| Grammar | `{"segments": [{"name": "prefix", "kind": "fixed", "seq": "GCAGCTGCGGCA"}, {"name": "GCG_body", "kind": "body", "unit": "GCG", "ref_count": 8}, {"name": "suffix", "kind": "fixed", "seq": "GCC"}]}` |
| Notes | Use as a modifier/risk benchmark locus; strand flip between builds is a good pack-loader test. |

## Gaps
- ClinVar not retrieved (timeout).
- Blauw 2012 / Tazelaar 2019 thresholds not read in full text.

## Unverified
- Exact threshold used in the meta-analysis (>8 inferred from a citing abstract).
- Origin of seed ref_copies 10.7.
- Exon/UTR label (STRipy says 5' UTR; sequence shows coding after ATG on MANE).
