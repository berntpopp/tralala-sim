# FRDA_FXN: FXN GAA (Friedreich ataxia)

**Summary**
- FXN (HGNC:3951), plus strand, intron 1. MANE Select ENST00000484259.3 / NM_000144.5.
- The STRchive intervals are exact in all builds. hg19/hg38 are (GAA)6 and T2T is (GAA)9; all are normal.
- The tract sits directly 3' of a poly-A run of at least 16 bp, the tail of an upstream Alu. This is a homopolymer flank.
- Inheritance is AR. About 96% of patients have biallelic expansions; about 4% have an expansion plus an SNV or deletion. The engine needs a biallelic genotype preset.
- Pathogenic minimum conflicts: STRchive 56, STRipy 66, GeneReviews 2024 66. GeneReviews calls 44-65 "borderline". I kept the seed value of 56 and added a borderline label.
- Interruptions are GAAGGA (composite GAA-GGA alleles), GAAGAG and GAAGAAAA. They are linked to late onset (LOFA/VLOFA). Composite alleles drop out of PCR unless 7-deaza-dGTP is used.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:3951, frataxin, 9q21.11 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000484259.3 / NM_000144.5 | hgnc_get_gene |
| Region / strand | Intron 1, plus | seed |

## Coordinates (0-based half-open)
| Build | STRchive | Sequence | Copies | Normal? |
|---|---|---|---|---|
| hg19 | chr9:71652202-71652220 | A16 \| (GAA)6 \| AATAAAG | 6 | yes |
| hg38 | chr9:69037286-69037304 | same | 6 | yes |
| T2T | chr9:81210834-81210861 | (GAA)9 | 9 | yes |

- Verified via the UCSC API with ±40 bp.
- There are no boundary errors. The AAG rotation could be extended 2 bp into the poly-A, but GAA phasing is the convention.
- STRipy coordinates are the same.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0100340 (FRDA 1). ClinGen and GenCC also use the parent MONDO:0100339 | mondo_resolve_disease OMIM:229300 |
| Orphanet | ORPHA:95 | orphanet_resolve_disease |
| Inheritance | AR | seed; GeneReviews NBK1281:0003 |
| Mechanism | LoF via transcriptional silencing (heterochromatin) | seed |
| ClinGen | Definitive (AR), MONDO:0100339, 2017-12-22 | clingen_get_gene_validity CGGV:assertion_ec3f674b... |
| GenCC | Definitive (MONDO:0100339 and 0100340) | gencc_get_genes_curations |
| HPO | urinary urgency, hearing impairment, visual impairment (106 total) | hpo_get_phenotypes_for_gene |
| PanelApp | 27 panels, max green | panelapp_get_panels_for_genes |
| Key papers | Mosaic sequence variation in GAA tracts by long reads, PMID 40507780; German long-read ataxia cohort, PMID 40898875 | pubtator_search_literature |

## Ranges (units = GAA copies)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 5-33 | 34-55 | 56-1700 |
| STRipy | 5-33 | 34-65 | >=66 |
| GeneReviews NBK1281:0003 (2024) | 5-33 (>80% under 12) | 34-65 (borderline 44-65; one affected person with 56) | 66 to ~1300 (mostly 600-1200) |
| **Chosen** | 5-33 | 34-55, with 56-65 labelled "borderline" | >=56 (seed) |

Reason: tralala imports the catalogue. STRchive appears to use the lowest reported disease allele (inferred).

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | GAA (reference = gene) | seed |
| Interruptions | GAAGGA (composite GAA/GGA blocks), GAAGAG, GAAGAAAA | seed notes.details (PMID 11748752); GeneReviews NBK1281:0058 |
| Detection | Standard testing does not see interruptions; long reads do | GeneReviews NBK1281:0058 |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | Long-range PCR; RP-PCR; long-read. Composite alleles need 7-deaza-dGTP. Proximal deletions are missed by PCR | GeneReviews NBK1281:0058; seed notes.detection |
| Instability | Somatic (DRG and heart differ from blood). Maternal transmission expands or contracts; paternal transmission contracts | GeneReviews NBK1281:0058 |
| Callers | Short read: ExpansionHunter/GangSTR. Long read: TRGT/Straglr/LongTR | inferred |

## Modelling
| Class | Engine features |
|---|---|
| interrupted_str (GAA body with GAAGGA, GAAGAG and GAAGAAAA states; composite blocks) | biallelic genotype preset (two expansions, or expansion + SNV/deletion); somatic mosaicism; germline instability that depends on parent of origin; homopolymer-adjacent flank |

## Gaps
- No frequency or position distribution of interruptions was found.
- No catalogue of proximal deletions was found.
- ClinVar search timed out.

## Unverified
- None beyond the inference behind the chosen range.
