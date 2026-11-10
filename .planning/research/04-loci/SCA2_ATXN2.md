# SCA2_ATXN2 (ATXN2) locus research

**Summary**
- ATXN2 (HGNC:10555), - strand, MANE ENST00000673436.1 / NM_001372574.1. Disease Spinocerebellar ataxia type 2 (MONDO:0008458, OMIM 183090), AD (AR for homozygous 31/31).
- Reference tract (gene orientation): hg38 `(CAG)13 CAA (CAG)9`; CHM13 `(CAG)8 CAA (CAG)4 CAA (CAG)8`. Counted copies hg19/hg38/CHM13 = 23/23/22. All normal on every build.
- STRchive boundaries: start +1 on every build (1 bp of the downstream CCG in gene orientation); end exact.
- Count convention: Total triplets (CAG + CAA); CAA also encodes Gln (GeneReviews NBK1275:0034).
- Model class: **interrupted_str**; engine features: protein_consequence, somatic_mosaicism, diploid_genotype_classification.
- Range choice: normal [14, 31]; als_risk_tag [29, 32]; uncertain [32, 32]; reduced_penetrance [33, 34]; full_penetrance [35, 500]; recessive_homozygous [31, 31].
- Main conflicts: benign_max -> 31; intermediate_min -> 32; als_risk -> 29-32.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:10555 ATXN2 | GeneFoundry hgnc_resolve_symbol HGNC:10555 |
| MANE Select | ENST00000673436.1 / NM_001372574.1 | GeneFoundry hgnc_get_gene HGNC:10555 (mane_select) |
| Strand | - | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 1 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr12:112036753-112036823 | chr12:112036754-112036823 | `(CAG)13 CAA (CAG)9` | 23 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr12;start=112036754;end=112036823) |
| hg38 | chr12:111598949-111599019 | chr12:111598950-111599019 | `(CAG)13 CAA (CAG)9` | 23 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr12;start=111598950;end=111599019) |
| t2t | chr12:111575873-111575940 | chr12:111575874-111575940 | `(CAG)8 CAA (CAG)4 CAA (CAG)8` | 22 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr12;start=111575874;end=111575940) |

- Boundary check: start +1 on every build (1 bp of the downstream CCG in gene orientation); end exact. STRipy: identical to chosen tract (hg19, hg38) (https://api.stripy.org/locus/ATXN2).
- Flanks (gene orientation, codon-phased): 5' `...ATG TCG CTG AAG CCC` / 3' `(CCG)2 CCC GCG GCT GCC ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 23.3 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SCA2_ATXN2/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0008458 / 183090 / ORPHA:98756 | GeneFoundry mondo_resolve_disease OMIM:183090; orphanet_resolve_disease ORPHA:98756; seed |
| Inheritance | AD (AR for homozygous 31/31) | seed disease.inheritance; GeneReviews NBK1275 |
| Mechanism | GoF/LoF | seed disease.mechanism |
| ClinGen | Definitive (AD), CGGV:assertion_a5f9701f-a9a7-4689-9aec-27b3cbb06129-2024-02-13T170000.000Z | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0008458, 4 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | contiguous polyQ (CAA = Gln); hg38 Q23, CHM13 Q22 | sequence (inferred); GeneReviews NBK1275 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 14-28 | 29-34 | 35-500 |
| GeneReviews NBK1275:0001/0034 | <=31 (32 uncertain); ALS risk 30-32 | 33-34 reduced penetrance (pathogenic) | >34 full; >200 reported |
| STRipy | 13-31 | 32-34 | >=35 |
| **Chosen** | normal [14, 31] / als_risk_tag [29, 32] / uncertain [32, 32] / reduced_penetrance [33, 34] / full_penetrance [35, 500] / recessive_homozygous [31, 31] | | |

- `length_model.benign_max`: STRchive 28, GeneReviews 31, STRipy 31 -> **31**. two sources agree; STRchive cut appears to follow the ALS-risk lower bound.
- `length_model.intermediate_min`: STRchive 29, GeneReviews 32, STRipy 32 -> **32**. as above.
- `length_model.als_risk`: STRchive notes 29-32, GeneReviews 30-32 -> **29-32**. tag only; wider range is conservative.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CTG'] | seed |
| Seed interruptions (gene) | ['CAA'] | seed |
| Unit alphabet (chosen) | CAG, CAA | UCSC sequence; seed notes |
| Grammar | [{"segment": "body", "states": {"CAG": "self-loop", "CAA": "interruption"}, "rule": "controls: 2 CAA ~66%, 1 CAA ~33%, 3 CAA <1% (3 CAA common among intermediate alleles) (seed notes, PMID 42539086); canonical 2-CAA form (CAG)8 CAA (CAG)4 CAA (CAG)8; expanded alleles are mostly pure or carry fewer CAA"}] | this work |

- hg19/hg38 carry the 1-CAA, 23-triplet structure; CHM13 carries the commonest 2-CAA, 22-triplet structure. Both normal.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | RP-PCR + fragment analysis; Southern blot for >100 repeats (STRchive notes.detection) | GeneReviews NBK1275; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | gene entity on UK/AU panels only at red (STR entities are separate and were not queried) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 145 annotations (incl. ALS13 OMIM:168600 terms) | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Lange 2026 PMID 42396269 (repeat expansions in PD across ancestries); PMID 42539086 (CAA structure frequencies; STRchive ref, not opened) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| interrupted_str | protein_consequence, somatic_mosaicism, diploid_genotype_classification | ref_t2t_canonical: (CAG)8 CAA (CAG)4 CAA (CAG)8 / (CAG)13 CAA (CAG)9; als_risk_interrupted: (CAG)8 CAA (CAG)4 CAA (CAG)8 CAA (CAG)8 / ref_t2t_canonical; recessive_31_31: (CAG)8 CAA (CAG)4 CAA (CAG)17 / (CAG)8 CAA (CAG)4 CAA (CAG)17; reduced_penetrance: (CAG)33 / ref_t2t_canonical; full_pure: (CAG)40 / ref_t2t_canonical |

## Gaps
- Per-ancestry CAA-pattern frequencies (only aggregate in seed notes)
- ClinVar repeat records (tool failed)
- Caller catalogs not checked
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- PMID 42539086 frequencies taken from STRchive notes, paper not opened
- ALS-risk range boundaries differ by study (unverified beyond GeneReviews)
