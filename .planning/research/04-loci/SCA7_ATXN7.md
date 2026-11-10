# SCA7_ATXN7 (ATXN7) locus research

**Summary**
- ATXN7 (HGNC:10560), + strand, MANE ENST00000674280.1 / NM_001377405.1. Disease Spinocerebellar ataxia type 7 (MONDO:0016163, OMIM 164500), AD.
- Reference tract (gene orientation): hg38 `(CAG)10`; CHM13 `(CAG)10`. Counted copies hg19/hg38/CHM13 = 10/10/10. All normal on every build.
- STRchive boundaries: start +1 on every build (last G of upstream CGG).
- Count convention: pure CAG count.
- Model class: **pure_str**; engine features: protein_consequence, somatic_mosaicism, large_expansion_lengths.
- Range choice: normal [4, 27]; mutable_normal [28, 33]; reduced_penetrance [34, 36]; full_penetrance [37, 460].
- Main conflicts: intermediate_max -> 36; benign_min -> 4.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:10560 ATXN7 | GeneFoundry hgnc_resolve_symbol HGNC:10560 |
| MANE Select | ENST00000674280.1 / NM_001377405.1 | GeneFoundry hgnc_get_gene HGNC:10560 (mane_select) |
| Strand | + | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 1, 2, or 3 (depending on isoform) | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr3:63898360-63898391 | chr3:63898361-63898391 | `(CAG)10` | 10 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr3;start=63898361;end=63898391) |
| hg38 | chr3:63912684-63912715 | chr3:63912685-63912715 | `(CAG)10` | 10 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr3;start=63912685;end=63912715) |
| t2t | chr3:63956302-63956333 | chr3:63956303-63956333 | `(CAG)10` | 10 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr3;start=63956303;end=63956333) |

- Boundary check: start +1 on every build (last G of upstream CGG). STRipy: identical to chosen tract (hg19, hg38) (https://api.stripy.org/locus/ATXN7).
- Flanks (gene orientation, codon-phased): 5' `...GCC GCG (GCC)2 CGG` / 3' `(CCG)2 CCT CCG CAG CCC CAG CGG (CAG)2 ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 10.7 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SCA7_ATXN7/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0016163 / 164500 / ORPHA:94147 | GeneFoundry mondo_resolve_disease OMIM:164500; orphanet_resolve_disease ORPHA:94147; seed |
| Inheritance | AD | seed disease.inheritance; GeneReviews NBK1256 |
| Mechanism | GoF | seed disease.mechanism |
| ClinGen | no assertion in GeneFoundry ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0016163, 2 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | polyQ Q10 in hg38 | sequence (inferred); GeneReviews NBK1256 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 4-27 | 28-35 | 37-460 (36 unassigned) |
| GeneReviews NBK1256:0003 | 7-27 | 28-33 mutable normal | 34-36 reduced penetrance; 37-460 full |
| STRipy | 4-35 (overlaps intermediate) | 28-35 | >=36 |
| **Chosen** | normal [4, 27] / mutable_normal [28, 33] / reduced_penetrance [34, 36] / full_penetrance [37, 460] | | |

- `length_model.intermediate_max`: STRchive 35, GeneReviews 36, STRipy 35 -> **36**. close the 36 gap.
- `length_model.benign_min`: STRchive 4, GeneReviews 7, STRipy 4 -> **4**. sampling floor only.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CAG'] | seed |
| Seed interruptions (gene) | - | seed |
| Unit alphabet (chosen) | CAG | UCSC sequence; seed notes |
| Grammar | [{"segment": "body", "states": {"CAG": "self-loop"}}, {"segment": "suffix", "literal": "CCGCCGCCTCCG", "note": "STRchive locus_structure says CCG x4; reference is CCG CCG CCT CCG"}] | this work |

- STRchive ref_copies 10.7 does not equal the observed 10 (31 bp / 3 = 10.3).
- MONDO: STRchive and OMIM:164500 resolve to MONDO:0016163 ("spinocerebellar ataxia 7"); GenCC also has MONDO:0008120 ("spinocerebellar ataxia type 7", Moderate). The duplicate is a MONDO issue.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR fragment / RP-PCR; very large (infantile, up to 460) need Southern or long reads; GeneReviews says sequence panels/ES/GS cannot detect (NBK1256:0003) | GeneReviews NBK1256; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | gene entity on UK/AU panels only at red (STR entities are separate and were not queried) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 54 annotations, e.g. HP:0000529 progressive visual loss | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Pawlik 2026 PMID 42340810 (circRNA carrying the CAG expansion) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| pure_str | protein_consequence, somatic_mosaicism, large_expansion_lengths | ref: (CAG)10 / (CAG)12; mutable_normal: (CAG)30 / (CAG)10; boundary_36: (CAG)36 / (CAG)10; adult: (CAG)45 / (CAG)10; infantile: (CAG)200 / (CAG)10 |

## Gaps
- ClinGen: ATXN7 not in snapshot
- ClinVar (tool failed)
- Size distribution of infantile expansions
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- STRipy normal range 4-35 overlaps its own intermediate 28-35 (taken as published)
