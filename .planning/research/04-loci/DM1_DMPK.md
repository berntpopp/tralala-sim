# DM1_DMPK: DMPK CTG (myotonic dystrophy type 1)

**Summary**
- DMPK (HGNC:2933), minus strand, 3' UTR. MANE Select ENST00000291270.9 / NM_004409.5.
- The repeat is (CTG)n in gene orientation, (CAG)n on the reference strand. hg19/hg38 are pure (CAG)20. T2T-CHM13 is pure (CAG)5. Both are normal.
- The STRchive interval carries a trailing 2-bp partial unit. The overlay trims it so the body ends on a whole unit, which matches STRipy.
- All sources agree on the ranges: 5-34 normal, 35-49 premutation, >=50 pathogenic, up to ~4000.
- About 3-11% of expansions carry CCG/CTC/CGG/GGC/CAG interruptions (STRchive). GeneReviews gives 3-8% (CCG, CGG) and links them to later onset and a milder phenotype.
- Engine needs:
  - strong, age-dependent somatic mosaicism (ePAL);
  - maternal congenital germline expansion;
  - an allele-level interruption flag;
  - alleles up to ~12 kb.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:2933, DM1 protein kinase, 19q13.32 | GeneFoundry hgnc_resolve_symbol / hgnc_get_gene |
| MANE | ENST00000291270.9 / NM_004409.5 | hgnc_get_gene |
| Region / strand | 3' UTR, minus | seed. GeneReviews names it c.*224_226CTG on NM_001081563.1 (NBK1165:0045) |
| OMIM gene | 605377 | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | Chosen | Reference sequence | Copies | Normal? |
|---|---|---|---|---|---|
| hg19 | chr19:46273462-46273524 | chr19:46273462-46273522 | (CAG)20 CA | 20 | yes |
| hg38 | chr19:45770204-45770266 | chr19:45770204-45770264 | (CAG)20 CA | 20 | yes |
| T2T | chr19:48597739-48597756 | chr19:48597739-48597754 | (CAG)5 CA | 5 | yes (lowest common normal) |

- Sequence verified via the UCSC API with ±40 bp.
- The flanks are identical across builds: left `...GATCCCCC`, right `TTCCCGGCTACAAGG...`.
- The 2-bp "CA" partial is excluded from the body. The end matches STRipy (45770264 and 46273522).

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0008056 | mondo_resolve_disease OMIM:160900 |
| Orphanet | ORPHA:273 Steinert myotonic dystrophy | orphanet_resolve_disease |
| Inheritance | AD, anticipation; congenital DM1 via maternal transmission | seed locus_tags |
| Mechanism | RNA GoF (CUG RNA sequesters MBNL1, causing mis-splicing) | seed mechanism_detail |
| ClinGen | No DMPK curation in the snapshot (not_found) | clingen_get_gene_validity |
| GenCC | Definitive, MONDO:0008056, 2 submitters | gencc_get_genes_curations |
| HPO | testicular atrophy, hypogonadism, facial hypotonia, macrocephaly (58 total) | hpo_get_phenotypes_for_gene |
| PanelApp | 18 panels, max green | panelapp_get_panels_for_genes |
| Recent papers | Repeat length and ASO activity, PMID 40606545; OGM for large expansions, PMID 40113266 | pubtator_search_literature |

## Ranges (units = CTG copies)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 5-34 | 35-49 | 50-4000 |
| STRipy | 5-34 | 35-49 | >=50 |
| GeneReviews NBK1165:0001 (IDMC 2000) | 5-34 | 35-49 "mutable normal (premutation)" | >50 full penetrance; 50-99 often mild |
| **Chosen** | 5-34 | 35-49 | >=50, max 4000 (all agree) |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Unit | CTG (gene) / CAG (reference) | seed |
| Interruptions | CCG, CTC, CGG, GGC, CAG; GCGGCA also reported | seed notes.details (PMIDs 27991661, 32851192, 39710066) |
| Frequency | 3-11% of expansions (STRchive); 3-8% (GeneReviews) | seed; GeneReviews NBK1165:0013 |
| Position rule | Interruptions cluster toward the 3' end of the CTG tract in gene orientation (unverified) | from memory of the literature; not read |
| Phenotype | Interrupted alleles: later onset or milder disease; proximal weakness like DM2 | GeneReviews NBK1165:0013; seed |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | Flanking PCR (to ~100-150 CTG); RP-PCR; Southern blot; small-pool PCR; long-read | GeneReviews NBK1165:0003; seed notes.detection |
| Somatic | Mitotically unstable, so tissue mosaicism. ePAL = the progenitor allele, which grows over decades | GeneReviews NBK1165:0013 |
| Callers | Short read: ExpansionHunter/GangSTR. Long read: TRGT/Straglr/LongTR | inferred; catalogue membership not checked |

## Modelling
| Class | Engine features |
|---|---|
| interrupted_str: normal alleles pure; a minority of expanded alleles carry interruption states with a 3'-cluster position rule | somatic mosaicism (expansion-biased length distribution parameterised by ePAL and age); germline instability (maternal); allele-level interruption flag; alleles up to ~12 kb |

## Gaps
- Interruption run lengths and positions are not quantified per allele.
- The shape of the somatic length distribution is not parameterised.
- There is no ClinGen DMPK curation.
- ClinVar search timed out.

## Unverified
- The 3'-end clustering of interruptions.
