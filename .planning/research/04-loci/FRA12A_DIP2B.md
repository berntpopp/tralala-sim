# FRA12A_DIP2B: DIP2B 5' UTR CGG repeat (FRA12A fragile site), disputed

Summary (<=10 lines):
- DIP2B (12q13.12, HGNC:29284), plus strand. 5' UTR CGG repeat. Reference = **(CGG)7 in all three builds**, pure. STRchive's interval adds 2 bp of leading `GG` in CGG phase.
- Ranges: benign 6-23, intermediate (unaffected carriers) 139-206, pathogenic 273-306 (PMID 17236128, a single small study). STRipy has the same normal range and >=273.
- **Disputed:** criTRia scores 10.5 points but the manual level is Disputed. 14 carriers of 90-677 repeats had no consistent phenotype, and some unaffected carriers had up to 616 (PMID 42205056). One unaffected person had an unmethylated mosaic 200-1200 expansion (PMID 42686677).
- Methylation splits phenotypes: hypermethylation lowers expression, while unmethylated expansions raise it and may relate to movement disorders (PMID 39854091). **Methylation is an allele attribute and is decoupled from length.**
- GenCC Limited (3 submitters). There is no ClinGen curation. PanelApp max red.
- Class: pure STR. Engine needs: methylation (independent of length), mosaicism.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | DIP2B, HGNC:29284, 12q13.12 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_173602.3 / ENST00000301180.10 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | Q9P265 / 611379 | same; seed |
| Region / strand | 5' UTR / + | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | CGG-phase pure run | Verification |
|---|---|---|---|
| hg19 | chr12:50898784-50898807 (23 bp) | 50898786-50898807, (CGG)7 | UCSC hg19 `GG`+(CGG)7. STRipy hg19 50898786-50898807 |
| hg38 | chr12:50505001-50505024 | 50505003-50505024, (CGG)7 | UCSC hg38; STRipy 50505003-50505024 |
| T2T | chr12:50468095-50468118 | 50468097-50468118, (CGG)7 | UCSC hs1; flanks identical |

The STRchive start is 2 bp early in CGG phase (it is equivalent to (GGC)7+GG). This is phase, not a sequence error. The page (https://strchive.org/loci/fra12a_dip2b/) shows chr12:50505002-50505024 (1-based), which matches the seed.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Intellectual developmental disorder, FRA12A type | seed; GeneFoundry mondo_resolve_disease OMIM:136630 -> MONDO:0007634 |
| Inheritance | AD | seed; HPO HP:0000006 |
| Mechanism | Hypermethylation -> reduced expression; an unmethylated expansion -> increased expression | seed (OMIM 136630, PMID 37248219) |
| ClinGen | none | GeneFoundry clingen_get_gene_validity: not_found |
| GenCC | MONDO:0007634 Limited, 3 submitters, no conflict | GeneFoundry gencc_get_genes_curations |
| criTRia | **Disputed** (manual), total 10.5 (genetic 9.5, experimental 1.0), G. Zinser 2026-05-20 | seed `critria_curation` |
| HPO | ID HP:0001249 (2/8), Seizure HP:0001250, Atypical behaviour HP:0000708 | GeneFoundry hpo_get_phenotypes_for_gene |
| PanelApp | 4 panels, max red | GeneFoundry panelapp_get_panels_for_genes |
| ClinVar | no repeat record; coding/splice SNVs only (e.g. c.4177-2A>G Pathogenic) | NCBI esearch `DIP2B[title]` |
| GeneReviews | none (only the NBK535148 resources table) | GeneFoundry genereviews_search_genereviews |

## Ranges (unit = CGG)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive (PMID 17236128) | 6-23 | 139-206 | 273-306 |
| STRipy | 6-23 | - | >=273 |
| PMID 42205056 | - | - | 90-677 seen, without consistent phenotype |
| **Chosen** | 6-23 | 139-206 | 273-306 for labelled "pathogenic" truth, but mark every expansion `disease_association: disputed` |

## Motifs and interruptions
Pure (CGG)n in every build. No interruptions are reported.

## Assays and callers
Short reads underestimate size. RP-PCR and Southern blot detect expansions; long reads size them (seed). HiFi 5-base sequencing gives methylation (PMID 37248219).

## Modelling class
**pure_str**. Engine features: `methylation` (independent of length: unmethylated large expansions exist), `mosaicism`.

## Gaps
- No length-methylation relationship is defined. Simulated truth must carry methylation as a free attribute.
- The pathogenic range comes from 1 family study only (n = 2 affected).

## Unverified
- PMID 42686677 (the unaffected 200-1200 mosaic carrier) was taken from the seed note, not read.
- The PMID 42205056 abstract was not available via efetch (title only).
