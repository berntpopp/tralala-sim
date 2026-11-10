# FTDALS1_C9orf72: C9orf72 GGGGCC (FTD/ALS)

**Summary**
- C9orf72 (HGNC:28337), minus strand, intron 1 / 5' UTR depending on transcript. MANE Select ENST00000380003.8 / NM_018325.5.
- Pure hexanucleotide STR: (GGGGCC)n in gene orientation, (GGCCCC)n on the reference strand. All three builds are pure. hg19/hg38 have 3 units and T2T-CHM13 has 8. All are normal.
- The STRchive interval is 62 bp (92 bp on T2T). It includes 44 bp of imperfect GC-rich sequence on the reference-left side (gene 3'). The overlay moves the body to the pure tract, which matches STRipy, and keeps the 44 bp as a fixed segment.
- Ranges disagree. STRchive and STRipy: 2-23 normal, 24-30 intermediate, >=31 pathogenic. GeneReviews: 2-24 normal, 25-60 uncertain, 61->4000 pathogenic. I chose the STRchive values and kept 25-60 as a label band.
- Engine needs: very long alleles (~24 kb), somatic mosaicism (blood vs brain), methylation, and extreme-GC coverage bias.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:28337, C9orf72-SMCR8 complex subunit, 9p21.2 | GeneFoundry hgnc_resolve_symbol / hgnc_get_gene |
| MANE | ENST00000380003.8 / NM_018325.5 | hgnc_get_gene mane_select |
| Region / strand | Intron 1 or 5' UTR; gene on minus strand | seed identity.location_in_gene, gene_strand |
| OMIM gene | 614260 | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | Chosen body (pure tract) | Reference sequence | Copies | Normal? |
|---|---|---|---|---|---|
| hg19 | chr9:27573482-27573544 | chr9:27573526-27573544 | 44 bp imperfect + (GGCCCC)3 | 3 | yes |
| hg38 | chr9:27573484-27573546 | chr9:27573528-27573546 | same | 3 | yes |
| T2T | chr9:27584063-27584155 | chr9:27584107-27584155 | 44 bp imperfect + (GGCCCC)8 | 8 | yes |

Verification:
- Sequence comes from the UCSC getData/sequence API (genomes hg19, hg38, hs1), fetched with ±40 bp.
- The STRipy hg38 and hg19 intervals equal the chosen bodies exactly. STRipy coordinates read as 0-based start here.
- The 44-bp segment is `GCCCCGCCCCGGGCCCGCCCCCGGGCCCGCCCCGACCACGCCCC` and is identical in all builds.
- STRchive `ref_copies` 10.8 counts the whole interval.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0007105 (FTD and/or ALS 1). Seed also lists 0004976 | mondo_resolve_disease OMIM:105550 |
| OMIM | 105550 | seed |
| Orphanet | ORPHA:275872 FTD with motor neuron disease | orphanet_resolve_disease |
| Inheritance | AD, age-dependent reduced penetrance | seed; GeneReviews NBK268647:0006 |
| Mechanism | LoF (haploinsufficiency) + RNA foci + RAN-translated DPRs | GeneReviews NBK268647:0041 |
| ClinGen | Definitive (AD), MONDO:0007105, 2021-09-21 | clingen_get_gene_validity CGGV:assertion_afd5a267... |
| GenCC | Definitive (3 submitters); progressive myoclonus epilepsy is Limited | gencc_get_genes_curations |
| HPO (top) | dementia HP:0000726, depression HP:0000716, hallucinations HP:0000738, supranuclear gaze palsy HP:0000605 (24 total) | hpo_get_phenotypes_for_gene |
| PanelApp | C9ORF72 gene not found by gene-panel lookup. It is probably listed as an STR entity, which was not checked | panelapp_get_panels_for_genes |
| Recent papers | ScatTR short-read sizing of long expansions PMID 40841169; MASTR-seq PMID 41850290 | pubtator_search_literature |

## Ranges (units = GGGGCC copies)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive (seed) | 2-23 | 24-30 | 31-4088 |
| STRipy | 1-23 | 24-30 | >=31 |
| GeneReviews NBK268647:0006 | 2-24 | 25-60 "uncertain" (47 cosegregated in one family) | 61->4000 |
| **Chosen** | 2-23 | 24-30 | >=31. 31-60 is flagged "uncertain (GeneReviews)" |

Reason: the catalogue values agree with STRipy. The GeneReviews band is kept as a label because clinical labs use >60.

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | GGGGCC (gene); GGCCCC (reference) | seed; sequence |
| Interruptions | None in any reference build. Interruptions in very long expansions are plausible but undemonstrated | GeneReviews NBK268647:0043 |
| GC content | 100% GC body; GC-rich flanks | GeneReviews NBK268647:0041 |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | Bidirectional RP-PCR (does not size large alleles); Southern blot after PFGE (specialist); long-read sequencing | GeneReviews NBK268647:0043; seed notes.detection |
| Instability | Somatic smears; blood size differs from brain; paternal contractions | GeneReviews NBK268647:0043 |
| Callers | Short read: ExpansionHunter/GangSTR (IRR-based lower bound). Long read: TRGT/Straglr/LongTR | inferred; catalogue membership not checked |

## Modelling
| Class | Engine features |
|---|---|
| pure_str with a fixed GC-rich 3' segment | segment grammar; somatic mosaicism; methylation on expanded alleles; GC coverage bias; alleles up to ~4000 units (~24 kb) |

## Gaps
- The population allele distribution was not retrieved. It is known to be multimodal, with peaks at 2, 5 and 8 units (unverified).
- No methylation model is specified: which CpGs, and what fraction.
- ClinVar repeat records could not be checked: `clinvar_search_variants` timed out on every query.

## Unverified
- Methylation of expanded alleles. This rests on STRchive's reference list (e.g. PMID 23415312), which I did not read here.
- Whether long expansions are pure.
