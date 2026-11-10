# FRA2A_AFF3: AFF3 alternative-promoter CGG repeat (FRA2A fragile site)

Summary (<=10 lines):
- AFF3 (2q11.2, HGNC:6473), minus strand. The gene-orientation CGG repeat (reference CCG) sits in a brain-active alternative promoter / intron 3 region. Mosaic expansions of several hundred units are hypermethylated and silence AFF3 on that allele (PMID 24763282). **Methylation is an allele attribute.**
- Reference counts: **8 CCG units in hg19/hg38 and 17 in T2T-CHM13**. Both are normal (benign <=20). T2T carries a 27-bp longer allele.
- STRchive interval = pure repeat plus 1 bp on each side (phase). STRipy's interval is the pure 8-unit run.
- Ranges: benign 3-20 and pathogenic >=300 (STRchive = STRipy). 300 is an assay ceiling, not a biological threshold (seed note).
- criTRia Definitive (12.0 pts). There is no ClinGen curation. GenCC AFF3 entries are for KINSSHIP syndrome (coding variants) and ID, **not this repeat**.
- Class: pure STR. Engine needs: methylation, mosaicism.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | AFF3, HGNC:6473, 2q11.2 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_001386135.1 / ENST00000672756.2 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | P51826 / 601464 | same; seed |
| Region | Intron 3 (STRchive) / Promoter (STRipy) / alternative promoter (PMID 24763282) | seed; api.stripy.org/locus/AFF3. These labels depend on the transcript model |
| Strand | - (gene CGG, reference CCG) | seed |

## Coordinates (0-based half-open)
| Build | STRchive | Pure CCG run | Verification |
|---|---|---|---|
| hg19 | chr2:100721260-100721286 (26 bp) | 100721261-100721285, 8 units | UCSC hg19: `GCCGCC...GCCGC` = (GCC)8+GC |
| hg38 | chr2:100104798-100104824 | 100104799-100104823, 8 units | UCSC hg38. STRipy hg38 `100104799-100104823` |
| T2T | chr2:100563685-100563738 (53 bp) | 100563686-100563737, **17 units** | UCSC hs1; flanks identical to hg38 |

There is a 1-bp boundary difference at both ends (STRchive starts at the G of `GCC` phase). This is phase ambiguity, not an error. The STRchive page (https://strchive.org/loci/fra2a_aff3/) shows chr2:100104799-100104824 (1-based), which matches the seed.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Intellectual disability associated with fragile site FRA2A | seed |
| MONDO / OMIM disease | none in the seed; no repeat-specific MONDO found | seed (empty); GeneFoundry gencc shows only MONDO:0851095 KINSSHIP, MONDO:0001071 ID |
| Inheritance | AD (seed; 3 families) | seed; PMID 24763282 |
| Mechanism | LoF/methylation: promoter hypermethylation, monoallelic AFF3 expression | PMID 24763282 abstract (NCBI efetch) |
| ClinGen | none (gene not in snapshot) | GeneFoundry clingen_get_gene_validity: not_found |
| GenCC | KINSSHIP Strong (3); intellectual disability Moderate (1). Neither is repeat-specific | GeneFoundry gencc_get_genes_curations |
| criTRia | **Definitive**, 12.0 (genetic 8, experimental 4), curator M. Weiner 2025-08-12 | seed `critria_curation` |
| Population | Methylated expansions 1/862 (population, mild cognitive phenotype) | seed (PMID 39313615) |
| HPO | Gene-level terms are KINSSHIP (OMIM:619297), e.g. horseshoe kidney HP:0000085. None are FRA2A-specific | GeneFoundry hpo_get_phenotypes_for_gene |
| PanelApp | 13 panels, max green (gene-level, likely KINSSHIP; inferred) | GeneFoundry panelapp_get_panels_for_genes |
| GeneReviews / ClinVar | none / no repeat record | GeneFoundry genereviews; NCBI esearch `AFF3[gene] AND expansion[title]` = 0 |

## Ranges (unit = CGG/CCG triplet)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 3-20 | - (notes: intermediate alleles are likely premutations) | 300-300 |
| STRipy | 3-20 | - | >=300 |
| PMID 24763282 | polymorphic | - | mosaic, "several hundred" |
| **Chosen** | 3-20 | 21-299 (uncharacterised; inferred) | 300-?; upper bound unverified, simulate as mosaic hundreds |

## Motifs and interruptions
Pure (CCG)n in every build. No interruptions are reported.

## Assays and callers
Standard PCR detects small alleles; RP-PCR and Southern blot detect large ones. Short reads underestimate expansions; long reads size them (seed `notes.detection`). Methylation arrays and long-read data were used in PMID 39313615.

## Modelling class
**pure_str**. Engine features: `methylation`, `mosaicism` (expansions are mosaic).

## Gaps
- No pathogenic upper bound, and no intermediate range defined.
- No MONDO/OMIM disease ID for the repeat-specific phenotype.

## Unverified
- Whether the 1/862 population frequency (PMID 39313615) uses the same 300-unit threshold.
- The PanelApp entries' disease context (not opened).
