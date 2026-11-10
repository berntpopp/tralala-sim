# SCA10_ATXN10 (spinocerebellar ataxia type 10)

**Summary**
- ATXN10 (HGNC:10549), + strand, intron 9. The repeat is the pentanucleotide ATTCT. The reference is pure (ATTCT)14 in hg19 and hg38 and (ATTCT)15 on CHM13. All builds are normal, and the seed intervals are exact on all three builds.
- Ranges (GeneReviews = STRchive): normal 10-32; reduced or uncertain penetrance 33-850; full penetrance 800-4500, so the bands overlap at 800-850. STRipy gives normal 10-29.
- Composition matters more than length. Pure (ATTCT)n expansions were non-pathogenic or reduced-penetrance in a Mexican kindred, while mixed (ATTCT)n-(ATTCC)n expansions caused SCA10 with epilepsy (PMID 36092952). ATCCT interruptions are associated with seizures (PMID 24318420).
- Model: **interrupted STR with allele-level motif classes**: pure, ATTCC-mixed, ATCCT-interrupted. Engine needs: allele motif class, block grammar, somatic mosaicism.
- GenCC: Strong (Labcorp), AD. ClinGen: none. Benign ClinVar record VCV000000999 ATTCT[10_32].

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:10549 ATXN10 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000252934.10 / NM_013236.4 | GeneFoundry hgnc_get_gene_cross_references |
| Region / strand | Intron 9, + | seed |
| HGVS (legacy) | c.1430+54822_54826ATTCT(10_32) (GeneReviews); ClinVar uses NM_013236.5 c.1173+54822 | NBK1175:0001; VCV000000999 |

## Coordinates (0-based half-open)
| Build | Seed | UCSC sequence | Result |
|---|---|---|---|
| hg19 | chr22:46191234-46191304 | (ATTCT)14 pure | confirm (= STRipy) |
| hg38 | chr22:45795354-45795424 | (ATTCT)14 pure | confirm (= STRipy) |
| T2T | chr22:46280059-46280134 | (ATTCT)15 pure | confirm |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0011330 / ORPHA:98761 / 603516 | GeneFoundry mondo/orphanet resolve; seed |
| Inheritance / mechanism | AD; transdominant or RNA GoF theorized | seed |
| ClinGen | none | clingen_get_gene_validity (not_found) |
| GenCC | Strong (Labcorp), Supportive (Orphanet), AD | gencc_get_genes_curations |
| HPO | 62 annotations (seed lists 44) | hpo_get_phenotypes_for_gene |
| PanelApp | 15 panels; gene-level max red (STR entities not checked) | panelapp_get_panels_for_genes |

## Ranges (ATTCT units)
| Source | Normal | Intermediate / reduced penetrance | Full penetrance |
|---|---|---|---|
| STRchive | 10-32 | 33-850 | 800-4500 |
| GeneReviews NBK1175:0001-0002 | 10-32 | 33-850 (280, 360-370, 850 reported; 1400 pure at onset 83) | 800-4500 |
| STRipy | 10-29 | 30-799 | ≥800 |
| Morato Torres 2022 (PMID 36092952) | | | 850-4500 |
| **Chosen** | 10-32 | 33-850 | 800-4500 (overlap kept) |

The STRchive page prints the intermediate range as "33 850", which matches the seed.

## Motifs and interruptions
| Class | Structure | Effect | Source |
|---|---|---|---|
| pure expansion | (ATTCT)n | PD or unaffected in one kindred, i.e. reduced or no penetrance | PMID 36092952 |
| ATTCC-mixed | (ATTCT)n-(ATTCC)n | typical SCA10 with epilepsy | PMID 36092952 |
| ATCCT-interrupted | ATCCT/ATCCC blocks | higher seizure prevalence | PMID 24318420 |
| other interruptions | ATTTCT, ATATTCT, ATTCTTCT, ATTGT, CTTTT, ATGCT, … | | seed; PMID 36199580, 19234597 |

## Assays and callers
Flanking PCR, ATTCT RP-PCR (detects but cannot size), Southern blot, long-range PCR (NBK1175:0002). Amplification-free long reads and optical genome mapping resolve composition and mosaicism (PMID 36092952). Callers: ExpansionHunter, TRGT, LongTR (inferred).

## Modelling class
**interrupted_str** with allele-level classes. Each class is a small Markov chain, e.g. ATTCT→ATTCC with one transition into a 3' ATTCC block. Engine needs: allele motif class, block grammar, somatic mosaicism, motif-dependent penetrance labels.

## Gaps
- No population data on block lengths or ordering for ATTCC and ATCCT.
- PanelApp STR entities were not checked.

## Unverified
- The rule that the ATTCC block sits at the 3' end is inferred from the (ATTCT)n-(ATTCC)n notation; I did not read the full text.
- The caller list is generic (inferred).
