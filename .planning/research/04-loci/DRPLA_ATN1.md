# DRPLA_ATN1 (ATN1) locus research

**Summary**
- ATN1 (HGNC:3033), + strand, MANE ENST00000396684.3 / NM_001940.4. Disease Dentatorubral-Pallidoluysian Atrophy (MONDO:0007435, OMIM 125370), AD.
- Reference tract (gene orientation): hg38 `CAG CAA CAG CAA (CAG)15`; CHM13 `CAG CAA CAG CAA (CAG)8`. Counted copies hg19/hg38/CHM13 = 19/19/12. All normal on every build.
- STRchive boundaries: end -2 on every build (STRchive includes CA of the next CAT codon).
- Count convention: Total triplets including the 5' CAG CAA CAG CAA (inferred: polyQ length; fragment assays measure the whole amplicon). STRipy counts the pure tail only (4 fewer).
- Model class: **interrupted_str**; engine features: segment_grammar, protein_consequence, somatic_mosaicism, paternal_expansion_bias.
- Range choice: normal [6, 35]; intermediate_reduced_penetrance [36, 47]; full_penetrance [48, 93].
- Main conflicts: pathogenic_min -> 48; benign_max -> 35.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:3033 ATN1 | GeneFoundry hgnc_resolve_symbol HGNC:3033 |
| MANE Select | ENST00000396684.3 / NM_001940.4 | GeneFoundry hgnc_get_gene HGNC:3033 (mane_select) |
| Strand | + | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 5 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr12:7045879-7045938 | chr12:7045879-7045936 | `CAG CAA CAG CAA (CAG)15` | 19 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr12;start=7045879;end=7045936) |
| hg38 | chr12:6936716-6936775 | chr12:6936716-6936773 | `CAG CAA CAG CAA (CAG)15` | 19 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr12;start=6936716;end=6936773) |
| t2t | chr12:6947903-6947941 | chr12:6947903-6947939 | `CAG CAA CAG CAA (CAG)8` | 12 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr12;start=6947903;end=6947939) |

- Boundary check: end -2 on every build (STRchive includes CA of the next CAT codon). STRipy: hg38 chr12:6936728-6936773: pure (CAG)15 only, drops CAG CAA CAG CAA -> 15 vs 19 (https://api.stripy.org/locus/ATN1).
- Flanks (gene orientation, codon-phased): 5' `...CAT CAC CAT (CAC)2` / 3' `CAT CAC GGA AAC TCT GGG CCC (CCT)3 ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 19.0 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/DRPLA_ATN1/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0007435 / 125370 / ORPHA:101 | GeneFoundry mondo_resolve_disease OMIM:125370; orphanet_resolve_disease ORPHA:101; seed |
| Inheritance | AD | seed disease.inheritance; GeneReviews NBK1491 |
| Mechanism | GoF | seed disease.mechanism |
| ClinGen | Definitive (AD), CGGV:assertion_e89969b5-53ef-4512-a770-59aeb22a0ce4-2026-05-13T160000.000Z | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0007435, 3 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | polyQ Q19 (hg38), Q12 (CHM13); followed by His (CAT CAC) | sequence (inferred); GeneReviews NBK1491 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 6-35 | 36-47 | 48-93 |
| GeneReviews NBK1491:0002 | 6-35 | 35-47 (sic) reduced penetrance | 48-93 |
| STRipy | 7-23 | none | >=49 |
| **Chosen** | normal [6, 35] / intermediate_reduced_penetrance [36, 47] / full_penetrance [48, 93] | | |

- `length_model.pathogenic_min`: STRchive 48, GeneReviews 48, STRipy 49 -> **48**. two sources agree.
- `length_model.benign_max`: STRchive 35, GeneReviews 35, STRipy 23 -> **35**. STRipy 23 leaves 24-48 unclassified.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CAG'] | seed |
| Seed interruptions (gene) | - | seed |
| Unit alphabet (chosen) | CAG, CAA | UCSC sequence; seed notes |
| Grammar | [{"segment": "prefix", "literal": "CAGCAACAGCAA", "note": "present in all three references (inferred as typical)"}, {"segment": "body", "states": {"CAG": "self-loop", "CAA": "rare interruption (PMID 35245110)"}}] | this work |

- CHM13 has 12 triplets versus 19 in hg19/hg38. Both normal.
- GeneReviews prints the intermediate range as 35-47, which overlaps normal at 35. Treated as a typo for 36-47.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR fragment; Southern or RP-PCR for large expansions or apparent homozygotes (STRchive; GeneReviews NBK1491) | GeneReviews NBK1491; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | green on 10 panels (gene entity; includes CHEDDA) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 103 annotations (DRPLA + CHEDDA OMIM:618494) | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Erdmann 2025 PMID 40898875; Ibanez 2024 PMID 39354197 (population frequency of expansions) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| interrupted_str | segment_grammar, protein_consequence, somatic_mosaicism, paternal_expansion_bias | ref: CAGCAACAGCAA (CAG)15 / CAGCAACAGCAA (CAG)8; intermediate: CAGCAACAGCAA (CAG)38 / CAGCAACAGCAA (CAG)11; adult_pathogenic: CAGCAACAGCAA (CAG)56 / CAGCAACAGCAA (CAG)11; juvenile: CAGCAACAGCAA (CAG)76 / CAGCAACAGCAA (CAG)11 |

## Gaps
- Whether the CAG CAA CAG CAA prefix is invariant across alleles
- ClinVar (tool failed)
- Caller catalogs not checked
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- Count convention (with or without 5' CAA-containing prefix) in clinical labs (inferred)
