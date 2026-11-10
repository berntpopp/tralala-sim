# SCA1_ATXN1 (ATXN1) locus research

**Summary**
- ATXN1 (HGNC:10548), - strand, MANE ENST00000436367.6 / NM_001128164.2. Disease Spinocerebellar ataxia type 1 (MONDO:0008119, OMIM 164400), AD.
- Reference tract (gene orientation): hg38 `(CAG)12 CAT CAG CAT (CAG)14`; CHM13 `(CAG)13 CAT CAG CAT (CAG)14`. Counted copies hg19/hg38/CHM13 = 29/29/30. All normal on every build.
- STRchive boundaries: start +2, end -2 on every build (STRchive interval adds 2 bp of flank at each end; not codon-aligned).
- Count convention: Total triplets of the tract (CAG + CAT) from first to last CAG; pathogenicity of 36-44 additionally depends on presence of CAT (GeneReviews NBK1184:0002). Clinically the uninterrupted CAG stretch also matters.
- Model class: **interrupted_str**; engine features: purity_dependent_classification, protein_consequence, somatic_mosaicism.
- Range choice: normal [6, 35]; normal_if_cat_interrupted [36, 44]; intermediate_pure [36, 38]; full_penetrance_pure [39, 91].
- Main conflicts: benign_max -> 35.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:10548 ATXN1 | GeneFoundry hgnc_resolve_symbol HGNC:10548 |
| MANE Select | ENST00000436367.6 / NM_001128164.2 | GeneFoundry hgnc_get_gene HGNC:10548 (mane_select) |
| Strand | - | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 8 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr6:16327864-16327955 | chr6:16327866-16327953 | `(CAG)12 CAT CAG CAT (CAG)14` | 29 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr6;start=16327866;end=16327953) |
| hg38 | chr6:16327633-16327724 | chr6:16327635-16327722 | `(CAG)12 CAT CAG CAT (CAG)14` | 29 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr6;start=16327635;end=16327722) |
| t2t | chr6:16200188-16200282 | chr6:16200190-16200280 | `(CAG)13 CAT CAG CAT (CAG)14` | 30 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr6;start=16200190;end=16200280) |

- Boundary check: start +2, end -2 on every build (STRchive interval adds 2 bp of flank at each end; not codon-aligned). STRipy: identical to chosen tract (hg19, hg38) (https://api.stripy.org/locus/ATXN1).
- Flanks (gene orientation, codon-phased): 5' `...GCC AAC ATG GGC AGT CTG AGC CAG ACG CCG GGA CAC AAG GCT GAG` / 3' `CAC CTC AGC AGG GCT CCG GGG ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 30.3 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SCA1_ATXN1/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0008119 / 164400 / ORPHA:98755 | GeneFoundry mondo_resolve_disease OMIM:164400; orphanet_resolve_disease ORPHA:98755; seed |
| Inheritance | AD | seed disease.inheritance; GeneReviews NBK1184 |
| Mechanism | GoF/LoF | seed disease.mechanism |
| ClinGen | no assertion in GeneFoundry ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | Strong for MONDO:0008119, 3 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | polyQ interrupted by His (CAT); hg38 reference = Q12 H Q H Q14 | sequence (inferred); GeneReviews NBK1184 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 6-35 | 36-38 | 39-91 |
| GeneReviews NBK1184:0002 | 6-35 (CAT-interrupted); 36-44 normal only if CAT-interrupted | 36-38 without CAT (mutable normal) | 39-44 pure; 46-70 with CAT reported |
| STRipy | 6-32 | 36-38 | >=39 |
| **Chosen** | normal [6, 35] / normal_if_cat_interrupted [36, 44] / intermediate_pure [36, 38] / full_penetrance_pure [39, 91] / rule 36-44 classify by CAT presence; >=46 with CAT reported pathogenic | | |

- `length_model.benign_max`: STRchive 35, GeneReviews 35 (44 if CAT-interrupted), STRipy 32 -> **35**. STRchive = GeneReviews for pure alleles; STRipy leaves 33-35 unassigned. Purity rule carried in length_model.categories.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CTG'] | seed |
| Seed interruptions (gene) | ['ATC', 'CAA'] | seed |
| Unit alphabet (chosen) | CAG, CAT, CAA | UCSC sequence; seed notes |
| Grammar | [{"segment": "body", "states": {"CAG": "self-loop", "CAT": "interruption"}, "rule": "normal alleles carry 1-3 CAT, usually as CAT-CAG-CAT near the tract middle (hg38: after CAG 12); pathogenic alleles are pure CAG"}] | this work |

- STRchive interruption motifs ATC/GAT are rotations of the observed CAT/ATG, written in a phase that differs from the pathogenic motif CAG/CTG. Overridden.
- CAA interruption is listed by STRchive (PMID 23935513) but is absent from all three references.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR fragment analysis sizes the allele but does not resolve CAT; RP-PCR or Sanger needed (STRchive notes.detection; PMID 34635619). Targeted long reads (PMID 40898875) | GeneReviews NBK1184; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | gene entity on UK/AU panels only at red (STR entities are separate and were not queried) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 91 annotations, e.g. HP:0000514 slow saccades, HP:0000543 optic disc pallor | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Erdmann 2025 PMID 40898875 (targeted long-read ataxia cohort); Menon 2013 PMID 23935513 (interruptions in SCA1; STRchive ref) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| interrupted_str | purity_dependent_classification, protein_consequence, somatic_mosaicism | ref_hg38: (CAG)12 CAT CAG CAT (CAG)14 / (CAG)13 CAT CAG CAT (CAG)14; large_normal_interrupted: (CAG)19 CAT CAG CAT (CAG)19 / ref_hg38; intermediate_pure: (CAG)37 / ref_hg38; pathogenic_pure: (CAG)45 / ref_hg38; pure_vs_interrupted_same_length: (CAG)41 / (CAG)19 CAT CAG CAT (CAG)19 |

## Gaps
- CAT number/position distribution per ancestry (needed for transitions)
- ClinVar repeat records (ClinVar search tool failed)
- Caller catalogs (EH/TRGT) not checked
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- ClinGen has no ATXN1 record in the GeneFoundry snapshot (not_found); not cross-checked on the ClinGen site
- Exon number "Coding Exon 8" vs MANE exon structure not checked
