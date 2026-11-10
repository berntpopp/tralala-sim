# FRAXG_BCLAF3: BCLAF3 5' UTR CCG repeat (FRAXG fragile site)

Summary (<=10 lines):
- **X-linked: confirmed.** BCLAF3 is at Xp22.12 (HGNC:27413), on the minus strand. Gene-orientation CGG (reference CCG) in the 5' UTR. The locus was published in 2026 (PMID 42482100) and is a new fragile site, FRAXG.
- Reference: **17 CCG in hg19/hg38 and 16 in T2T-CHM13**, pure, boundaries exact.
- Ranges: benign 5-23, pathogenic 482-1238 (lower bound = TRGT consensus, upper = largest mosaic size). ONT reads showed mosaic sizes from 280 to 1238. Short-read ExpansionHunter **underestimates expansions about 5-15 fold**.
- Mechanism: hypermethylation of the repeat and CpG island, a shift to heterochromatin, and loss of BCLAF3. **CCA interruptions** (somatic, in expanded alleles) gave partial methylation and reduced rather than absent expression.
- STRchive evidence **Provisional**. There is **no criTRia curation**, and no ClinGen, GenCC, HPO, PanelApp, STRipy or ClinVar entry.
- Class: interrupted STR. Engine needs: sex-dependent copy number, methylation, mosaicism, an interruption state (CCA), and X-inactivation skew as metadata.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | BCLAF3, HGNC:27413, Xp22.12 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_001367774.2 / ENST00000379682.9 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | A2AJT9 / 301159 | same; seed |
| Region / strand | 5' UTR / - | seed |

## Coordinates (0-based half-open)
| Build | STRchive | Reference content | Verification |
|---|---|---|---|
| hg19 | chrX:20009040-20009091 | (CCG)17, exact | UCSC hg19 |
| hg38 | chrX:19990922-19990973 | (CCG)17, exact | UCSC hg38; page https://strchive.org/loci/fraxg_bclaf3/ shows chrX:19990923-19990973 (1-based), matching the seed |
| T2T | chrX:19573823-19573871 | **(CCG)16**, exact | UCSC hs1; flanks identical |

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Neurodevelopmental disorder associated with FRAXG (ID, epilepsy, ASD) in 5 males | seed; PMID 42482100 |
| MONDO / OMIM disease | none | seed |
| Inheritance | XR, provisional: carrier mothers were unaffected but all had skewed X-inactivation against the expansion | seed `notes.details`; PMID 42482100 abstract |
| Mechanism | LoF via hypermethylation and heterochromatinisation; MAP7D2 (~125 kb away) is also downregulated | seed `disease.mechanism_detail` |
| ClinGen / GenCC | none (not_found / unresolved) | GeneFoundry clingen_get_gene_validity, gencc_get_genes_curations |
| criTRia | **none** (seed `critria_curation` null). STRchive `evidence` = Provisional | seed |
| HPO / PanelApp | 0 terms / gene not found | GeneFoundry hpo_get_phenotypes_for_gene, panelapp_get_panels_for_genes |
| ClinVar | only coding SNVs (e.g. NM_001367774.2:c.2036G>A VUS); no repeat record | NCBI esearch `BCLAF3[title]` |
| STRipy / GeneReviews | not in STRipy ("Invalid locus"); no chapter | api.stripy.org/locus/BCLAF3 |
| Key paper | LaFlamme CW et al. Genome Med 2026, PMID 42482100, doi:10.1186/s13073-026-01729-4 | GeneFoundry pubtator_search_literature |

## Ranges (unit = CCG triplet)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 5-23 | - | 482-1238 |
| PMID 42482100 (via seed) | expansions absent in 793 long-read controls | - | mosaic 280-1238 (ONT); 360-1089 in the CCA-interrupted male |
| **Chosen** | 5-23 | 24-481 uncharacterised (inferred) | 482-1238, with a mosaic spread down to about 280 |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Pathogenic motif | CGG (gene) / CCG (reference) | seed |
| Interruption | TGG (gene) / CCA (reference), somatically mosaic, in expanded alleles only. Effect: partial methylation | seed `motifs.interruption_*`, `notes.details` |
| Reference interruptions | none | UCSC (this work) |

## Assays and callers
- Long-read sequencing (ONT, TRGT) sizes expansions and calls methylation.
- ExpansionHunter flags carriers as outliers but undersizes them 5-15x and can miss CCA.
- Methylation arrays and targeted EM-seq detect the DMR (seed `notes.detection`; PMID 39107278).

## Modelling class
**interrupted_str**: a CCG state plus an optional CCA state. The position rule is unknown, so scatter CCA in mosaic expanded alleles (inferred). Engine features: `sex_dependent_copy_number`, `methylation` (CCA reduces it, so methylation is a function of purity), `mosaicism`, X-inactivation skew as a female-sample attribute (metadata only).

## Gaps
- No criTRia score, so the evidence level is STRchive "Provisional" only.
- The distribution of CCA positions within expanded alleles is not described.

## Unverified
- The full text of PMID 42482100 was not read (abstract only). Range values come from the seed.
- The short-stature association (Semantic Scholar CorpusID:89799045) was not opened.
