# SBMA_AR (AR) locus research

**Summary**
- AR (HGNC:644), + strand, MANE ENST00000374690.9 / NM_000044.6. Disease Spinal and bulbar muscular atrophy, Kennedy Disease (MONDO:0010735, OMIM 313200), XR (X-linked).
- Reference tract (gene orientation): hg38 `(CAG)22, then CAA GAG ACT AGC CCC AGG (CAG)6`; CHM13 `(CAG)22, then CAA GAG ACT AGC CCC AGG (CAG)6`. Counted copies hg19/hg38/CHM13 = 22/22/22. All normal on every build.
- STRchive boundaries: start +1; end -36: STRchive runs through CAA + 15 bp of non-repeat + a second (CAG)6 tract (103 bp, ref_copies 34).
- Count convention: Pure CAG count of the main tract starting at codon 58 (GeneReviews NBK1333:0038/0040, HGVS c.172_174CAG(n) on NM_000044.3). Reference = 22.
- Model class: **pure_str**; engine features: sex_dependent_copy_number, segment_grammar, protein_consequence, somatic_mosaicism.
- Range choice: normal [9, 34]; uncertain [35, 35]; reduced_penetrance [36, 37]; pathogenic [38, 68].
- Main conflicts: hg38 -> 67545317-67545383; ref_copies -> 22; pathogenic_min -> 38; benign_min -> 9.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:644 AR | GeneFoundry hgnc_resolve_symbol HGNC:644 |
| MANE Select | ENST00000374690.9 / NM_000044.6 | GeneFoundry hgnc_get_gene HGNC:644 (mane_select) |
| Strand | + | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 1 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chrX:66765158-66765261 | chrX:66765159-66765225 | `(CAG)22, then CAA GAG ACT AGC CCC AGG (CAG)6` | 22 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=66765159;end=66765225) |
| hg38 | chrX:67545316-67545419 | chrX:67545317-67545383 | `(CAG)22, then CAA GAG ACT AGC CCC AGG (CAG)6` | 22 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=67545317;end=67545383) |
| t2t | chrX:65975147-65975250 | chrX:65975148-65975214 | `(CAG)22, then CAA GAG ACT AGC CCC AGG (CAG)6` | 22 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chrX;start=65975148;end=65975214) |

- Boundary check: start +1; end -36: STRchive runs through CAA + 15 bp of non-repeat + a second (CAG)6 tract (103 bp, ref_copies 34). STRipy: hg38 chrX:67545316-67545385 (excludes the downstream (CAG)6) (https://api.stripy.org/locus/AR).
- Flanks (gene orientation, codon-phased): 5' `...GGC GCC AGT TTG (CTG)3` / 3' `CAA GAG ACT AGC CCC AGG (CAG)6 GGT GAG GAT ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 34.0 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SBMA_AR/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0010735 / 313200 / ORPHA:481 | GeneFoundry mondo_resolve_disease OMIM:313200; orphanet_resolve_disease ORPHA:481; seed |
| Inheritance | XR (X-linked) | seed disease.inheritance; GeneReviews NBK1333 |
| Mechanism | GoF | seed disease.mechanism |
| ClinGen | Definitive (XL), CGGV:assertion_a05eab29-c7e9-4b2a-9378-ac384962b69c-2023-08-08T190000.000Z | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0010735, 6 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | polyQ: (CAG)n + CAA -> Q(n+1) (hg38 Q23), then E T S P R Q6 | sequence (inferred); GeneReviews NBK1333 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 9-34 | 36-37 (35 unassigned) | 38-68 |
| GeneReviews NBK1333:0040 | 7-34 (text 5-34); 35 unknown | 36-37 reduced penetrance | 38-68 |
| STRipy | 17-35 | none | >=40 |
| **Chosen** | normal [9, 34] / uncertain [35, 35] / reduced_penetrance [36, 37] / pathogenic [38, 68] / sex_rule males hemizygous (1 haplotype); females 2 haplotypes, usually subclinical | | |

- `coordinates.hg38`: STRchive 67545316-67545419 (103 bp), this work 67545317-67545383 (66 bp), STRipy 67545316-67545385 -> **67545317-67545383**. counted tract only. On the STRchive interval a normal 22-CAG reference reads as about 34 'copies', the benign maximum. Four extra CAG would read as 38, which is pathogenic.
- `motifs.ref_copies`: STRchive 34.0, this work 22 -> **22**. STRchive value = interval length / 3.
- `length_model.pathogenic_min`: STRchive 38, GeneReviews 38, STRipy 40 -> **38**. two sources agree.
- `length_model.benign_min`: STRchive 9, GeneReviews 5 or 7, STRipy 17 -> **9**. sampling floor only.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CAG'] | seed |
| Seed interruptions (gene) | - | seed |
| Unit alphabet (chosen) | CAG, CAA | UCSC sequence; seed notes |
| Grammar | [{"segment": "body", "states": {"CAG": "self-loop", "CAA": "rare interruption (PMID 35245110)"}}, {"segment": "suffix", "literal": "CAAGAGACTAGCCCCAGGCAGCAGCAGCAGCAGCAG", "note": "fixed in all references; polymorphism of the (CAG)6 not checked"}] | this work |

- X-linked: tralala must emit 1 haplotype for 46,XY and 2 for 46,XX, with read depth halved in males. CHM13 is a 46,XX-derived haploid assembly; its chrX is a single haplotype.
- AR is outside the PARs, so no X/Y homologous sequence needs to be modelled.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR fragment analysis or RP-PCR; short-read screens detect (STRchive notes.detection). The CAG repeat is also an X-inactivation marker (HUMARA assay); about 98% of females are heterozygous (GeneReviews NBK1333:0039) | GeneReviews NBK1333; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | green on 6 panels (gene entity; includes AIS) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 130 annotations (mostly AIS) | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Roos 2026 PMID 41513898 (Swedish SBMA cohort); PMID 36797998 (expansions 10x more common than prevalence; STRchive ref) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| pure_str | sex_dependent_copy_number, segment_grammar, protein_consequence, somatic_mosaicism | male_ref: (CAG)22; female_ref: (CAG)22 / (CAG)19; male_uncertain_35: (CAG)35; male_pathogenic: (CAG)44; female_carrier: (CAG)44 / (CAG)21 |

## Gaps
- Polymorphism of the downstream (CAG)6 and CAA
- Population length distribution not retrieved (STRipy cross-check only)
- ClinVar (tool failed)
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- GeneReviews uses NM_000044.3 for HGVS; MANE is NM_000044.6 (c. numbering assumed unchanged)
