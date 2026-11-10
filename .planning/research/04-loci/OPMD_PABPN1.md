# OPMD_PABPN1 — PABPN1 N-terminal GCN (polyalanine) tract, OPMD

Summary:
- Tract starts at codon 2 (after Met): (GCG)6 (GCA)3 GCG = GCN[10], identical in hg19/hg38/T2T, normal.
- STRchive interval 31 bp = 10 codons + 1 bp of the next Gly codon; overlay trims to 30 bp. Seed motifs.ref_copies 7.0 is wrong under the GCN convention it declares -> 10.
- Unit conventions disagree by 4: STRipy counts pure GCG (normal 6, pathogenic >=7; 18-bp interval); GeneReviews/STRchive count GCN (normal 10).
- GeneReviews: expanded GCN[11-18]; GCN[11] pathogenic only biallelic or in compound het (AR); heterozygous 12-18 AD. STRchive encodes 11 as intermediate, 12-18 pathogenic.
- Evidence: STRchive Definitive; GenCC Definitive (MONDO:0008116); PABPN1 absent from ClinGen snapshot.
- Model: interrupted STR with fixed (GCA)3 GCG suffix and variable GCG body; needs zygosity-aware labelling (11/11 affected, 10/11 not).

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | PABPN1 / HGNC:8565 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000216727.9 / NM_004643.4 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q86U42 | GeneFoundry HGNC xref |
| Band / strand | 14q11.2 / plus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 1, immediately after ATG | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `GRRAPV*AAM[A10]GAAGGRGSGP` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr14:23790681-23790712 (31 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr14;start=23790651;end=23790742) GCN[10] = (GCG)6(GCA)3(GCG)1; pure GCG run = 6 | chr14:23790681-23790711 | 10 (normal) |
| hg38 | chr14:23321472-23321503 (31 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr14;start=23321442;end=23321533) GCN[10] = (GCG)6(GCA)3(GCG)1; pure GCG run = 6 | chr14:23321472-23321502 | 10 (normal) |
| t2t | chr14:17522488-17522519 (31 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr14;start=17522458;end=17522549) GCN[10] = (GCG)6(GCA)3(GCG)1; pure GCG run = 6 | chr14:17522488-17522518 | 10 (normal) |

Upstream ATG (Met) directly precedes the tract; downstream GGG GCT GCG (Gly Ala Ala) is outside the tract by convention (GeneReviews GCN[10]).

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | OPMD (OMIM 164300) | seed |
| MONDO | seed MONDO:0958176 (OPMD1); GeneFoundry mondo_resolve_disease 'oculopharyngeal muscular dystrophy' -> MONDO:0008116 | seed; GeneFoundry mondo |
| Orphanet | ORPHA:270 | seed |
| Inheritance / mechanism | AD (~90%) and AR (~10%) / GoF+LoF (aggregation) | seed; NBK1126 |
| STRchive association / evidence | Mendelian / Definitive | seed; criTRia |
| ClinGen | none (gene not in snapshot) | GeneFoundry clingen_get_gene_validity not_found |
| GenCC | Definitive (3 submitters) MONDO:0008116 | GeneFoundry gencc |
| PanelApp | 6 panels, green | GeneFoundry panelapp_resolve_gene |
| HPO | seed list (ptosis, dysphagia, ...) | seed |

## Ranges
Counting convention: GCN codons (any alanine codon) from codon 2; GCN[10] normal. STRipy's pure-GCG count = GCN count - 4.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 10 | 11 | 12-18 |
| GeneReviews NBK1126 diagnosis (GeneFoundry genereviews_get_chapter_section) | GCN[10] | - | GCN[11-18]; 11 only biallelic/compound het |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 10 | - | 11-18 |
| STRipy (pure GCG) | 6 | - | >=7 |
| Brais 1998 PMID 9462747 (GCG count) | (GCG)6 | (GCG)7 recessive | (GCG)8-13 |

**Chosen:** STRchive GCN convention: normal 10, intermediate/recessive 11, pathogenic heterozygous 12-18. Truth labels must use genotype: 11/11 or 11/>=12 = affected.

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif | GCN | GCN (confirm) |
| Reference structure | - | (GCG)6 (GCA)3 GCG |
| Interruptions | - | GCA x3 (synonymous) |

## Assays and callers
| Assay / caller | Applicability | Source |
|---|---|---|
| Sanger / fragment analysis / NGS | >99% detection; NGS coverage can be low (GC-rich) | GeneReviews NBK1126:0004 |
| Flanking PCR + fragment analysis | accurate sizing | seed notes.detection; PMID 27980005 |
| Callers | spanning-read callers | (inferred) |

## Modelling class
| Item | Value |
|---|---|
| Class | interrupted_str |
| Engine features | segment_grammar, protein_consequence, genotype_dependent_label (biallelic 11) |
| Grammar | `{"segments": [{"name": "GCG_body", "kind": "body", "unit": "GCG", "ref_count": 6}, {"name": "GCA3", "kind": "fixed", "seq": "GCAGCAGCA"}, {"name": "GCG_tail", "kind": "fixed", "seq": "GCG"}]}` |
| Notes | Classic pack test: unit-convention conversion (GCG vs GCN) must be explicit in the pack. |

## Gaps
- ClinVar not retrieved (timeout).
- Population (GCN)11 frequency 1-2% (NBK1126 via seed) not cross-checked.

## Unverified
- Fraction of expansions that are GCA-containing vs pure GCG.
- PMID 42157275/42387033 (2026) only seen via seed.
