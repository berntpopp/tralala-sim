# FECD3_TCF4: TCF4 CTG18.1 (Fuchs endothelial corneal dystrophy 3)

**Summary**
- TCF4 (HGNC:11634), minus strand, intron 1. MANE Select ENST00000354452.8 / NM_001083962.2.
- The repeat is CTG (gene) / CAG (reference). hg19/hg38 hold a pure 75-bp periodic tract, 25 units. T2T-CHM13 holds 18 units, including one CAC interruption (gene orientation: GTG). Both are normal.
- The STRchive interval includes 1 extra base at the start. STRipy trims both partial ends and gets 24 units. The overlay shifts the start by +1, giving 25 whole rotated units.
- Ranges: STRchive 10-39 / 40-50 / 51-2600; STRipy 0-39 / 40-49 / >=50. Penetrance is reduced.
- ClinGen curates TCF4 only for Pitt-Hopkins. GenCC rates FECD3 "Strong" (1 submitter).
- GeneReviews: the chapter STRchive cites (NBK535148) is not in the GeneFoundry corpus.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:11634, transcription factor 4, 18q21.2 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000354452.8 / NM_001083962.2 | hgnc_get_gene |
| Region / strand | Intron 1 (relative to the MANE transcript, not checked), minus | seed |

## Coordinates (0-based half-open)
| Build | STRchive | Chosen | Sequence (reference orientation) | Copies | Normal? |
|---|---|---|---|---|---|
| hg19 | chr18:53253384-53253460 | chr18:53253385-53253460 | A + (GCA)25 | 25 | yes |
| hg38 | chr18:55586153-55586229 | chr18:55586154-55586229 | A + (GCA)25 | 25 | yes |
| T2T | chr18:55789233-55789288 | chr18:55789234-55789288 | AG (CAG)7 CAC (CAG)9 CA | 18 | yes |

- Verified via the UCSC API with ±40 bp.
- STRipy hg38 is 55586155-55586227, i.e. 24 whole CAG units, with partial ends trimmed.
- STRchive `ref_copies` 25.3 is the interval length divided by 3.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0013203 | mondo_resolve_disease OMIM:613267 |
| Orphanet | ORPHA:98974 FECD | orphanet_resolve_disease |
| Inheritance | AD, reduced penetrance; about 70% of FECD is expansion-positive | seed notes.details |
| Mechanism | RNA foci sequestering MBNL1; RAN translation | seed |
| ClinGen | No FECD3 curation. Pitt-Hopkins MONDO:0012589 is Definitive | clingen_get_gene_validity |
| GenCC | FECD3 Strong (1 submitter); Fuchs' dystrophy MONDO:0005321 Supportive | gencc_get_genes_curations |
| HPO | Dominated by Pitt-Hopkins (OMIM:610954) terms; FECD3 = OMIM:613267 (AD) | hpo_get_phenotypes_for_gene |
| PanelApp | 19 panels, max green (mostly ID/PTHS) | panelapp_get_panels_for_genes |
| Key papers | LR-PCR + nanopore, PMID 40720054; somatic instability by small-pool PCR, PMID 40767442 | pubtator_search_literature |

## Ranges (units = CTG copies)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 10-39 | 40-50 | 51-2600 |
| STRipy | 0-39 | 40-49 | >=50 |
| GeneReviews | Not retrievable (NBK535148 absent from the GeneFoundry corpus) | | |
| **Chosen** | 10-39 | 40-50 | >=51 (seed; STRipy 50 is a boundary convention) |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | CTG / CAG | seed |
| Interruptions | CAC (reference orientation) in the T2T normal allele | UCSC hs1 sequence |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | STR PCR; RP-PCR; small-pool PCR; LR-PCR + nanopore. Short reads struggle with size and GC content | seed notes.detection; PMID 40720054 |
| Caller caveat | Assembly-based genotypes at low coverage mis-called single expansions as biallelic (PMID 42686677) | seed notes.detection |
| Callers | Short read: ExpansionHunter/GangSTR. Long read: TRGT/Straglr/LongTR | inferred |

## Modelling
| Class | Engine features |
|---|---|
| pure_str, with an optional low-frequency CAC interruption state | reduced-penetrance label; somatic mosaicism (tissue-specific, magnitude unverified) |

## Gaps
- No GeneReviews passage on FECD/TCF4 was found.
- No population distribution was retrieved.
- ClinVar search timed out.

## Unverified
- The magnitude of tissue-specific (corneal) expansion.
- That the MANE intron numbering is "intron 1". I did not check it.
