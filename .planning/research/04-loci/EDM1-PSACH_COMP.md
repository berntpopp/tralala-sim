# EDM1-PSACH_COMP — COMP aspartate (GAC) codon run, PSACH / MED1

Summary:
- (GAC)5 = 5 Asp (p.Asp469-473 alias) in exon 13, minus strand; identical and normal in all builds.
- hg19/hg38 STRchive intervals are 16 bp (+1 bp); T2T is 15 bp. Overlay trims hg19/hg38 to 15 bp (STRipy agrees).
- Non-monotonic phenotype map: (GAC)4 contraction (c.1417_1419del, p.Asp473del, ~30% of PSACH) -> severe PSACH; (GAC)6 -> mild MED; (GAC)7 -> PSACH. GeneReviews table also lists PSACH at 2-4.
- Seed length_model only encodes 6-7 expansion; contraction lives in notes. Overlay adds contraction_pathogenic range 2-4.
- Seed pathogenic motifs ACG (gene) / CGT (ref) are wrong phases; the codon is GAC (gene) / GTC (ref). Overridden.
- Evidence: STRchive Definitive; ClinGen Definitive AD for COMP-related skeletal dysplasia (MONDO:0100593); GenCC PSACH Definitive, MED1 Strong.
- Model: pure STR of GAC with phenotype-by-length lookup (not a threshold); smallest tract in the set (15 bp).

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | COMP / HGNC:2227 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000222271.7 / NM_000095.3 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P49747 | GeneFoundry HGNC xref |
| Band / strand | 19p13.11 / minus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 13 (7th type III Ca-binding repeat); c.1405_1419 region, p.Asp469-473 | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `SDHDGQGDAC[D5]NDGVPDSRDN` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr19:18896844-18896860 (16 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr19;start=18896814;end=18896890) (GAC)5 gene orient; (GTC)5 on + strand | chr19:18896844-18896859 | 5 (normal) |
| hg38 | chr19:18786034-18786050 (16 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr19;start=18786004;end=18786080) (GAC)5 gene orient; (GTC)5 on + strand | chr19:18786034-18786049 | 5 (normal) |
| t2t | chr19:18921630-18921645 (15 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr19;start=18921600;end=18921675) (GAC)5 gene orient; (GTC)5 on + strand | = STRchive | 5 (normal) |

Flanks identical across builds; the T2T STRchive interval differs in length (15 vs 16 bp) only because of the boundary, not the allele.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | PSACH (OMIM 177170); MED1 (OMIM 132400) | seed |
| MONDO / Orphanet | 0008322, 0007561 / 750, 93308 | seed; GenCC |
| Inheritance / mechanism | AD / misfolding, ER retention (LoF/GoF?) | seed; NBK1487 |
| STRchive association / evidence | Mendelian / Definitive | seed |
| ClinGen | Definitive AD MONDO:0100593 | GeneFoundry clingen_get_gene_validity CGGV:assertion_9905abef... |
| GenCC | PSACH Definitive; MED1 Strong | GeneFoundry gencc |
| PanelApp | 9 panels, green | GeneFoundry panelapp_resolve_gene |
| GeneReviews | p.Asp473del in a run of five GAC, ~30% PSACH; p.Asp473dup mild MED | GeneFoundry genereviews_get_passages_batch NBK1487:0035, :0037, :0005 |

## Ranges
Counting convention: GAC (Asp) codons in the run of five; 1 unit = 3 bp.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 5 | - | 6-7 (+ contraction 4 in notes) |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 5 | - | MED 6; PSACH 2-4 or 7 |
| STRipy | 5 | - | EDM1 >=6; PSACH >=7 (no contraction) |
| GeneReviews NBK1487 | 5 | - | 4 (del) PSACH; 6 (dup) MED |
| Délot 1999 PMID 9887340 | 5 | - | 6, 7 expansions |

**Chosen:** normal 5; MED 6; PSACH 7; PSACH contraction 2-4 (4 common).

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Reference motif (ref orient.) | GTC | GTC (confirm) |
| Pathogenic motif gene orient. | ACG | GAC (override) |
| Pathogenic motif ref orient. | CGT | GTC (override) |
| Interruptions | - | none; tract followed by AAT (Asn) GAC (Asp) |

## Assays and callers
| Assay / caller | Applicability | Source |
|---|---|---|
| Sanger / exome | 3-bp indel in 15 bp; standard sequencing calls it as an indel | NBK1487 Table 1 (GeneFoundry passage NBK1487:0003) |
| Callers | small-indel callers suffice; STR callers optional | (inferred) |

## Modelling class
| Item | Value |
|---|---|
| Class | pure_str |
| Engine features | bidirectional_length_model, phenotype_by_length_lookup, protein_consequence |
| Grammar | `{"segments": [{"name": "GAC_run", "kind": "body", "unit": "GAC", "ref_count": 5}]}` |
| Notes | Degenerate one-state STR; variant is effectively a 3-bp indel, so it tests the boundary between STR and small-variant truth. |

## Gaps
- ClinVar not retrieved (timeout).
- HGVS numbering: GeneReviews uses NM_000095.2; MANE is .3 (assumed same CDS).

## Unverified
- (GAC)2-3 alleles: only in GeneReviews table (HGMD-derived).
- Whether c.1405-c.1419 is exactly the GAC run under MANE .3.
