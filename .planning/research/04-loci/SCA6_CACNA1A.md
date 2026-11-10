# SCA6_CACNA1A (CACNA1A) locus research

**Summary**
- CACNA1A (HGNC:1388), - strand, MANE ENST00000360228.11 / NM_001127222.2. Disease Spinocerebellar ataxia type 6 (MONDO:0008457, OMIM 183086), AD.
- Reference tract (gene orientation): hg38 `(CAG)13`; CHM13 `(CAG)13`. Counted copies hg19/hg38/CHM13 = 13/13/13. All normal on every build.
- STRchive boundaries: end -1 on every build (1 bp of the upstream CCG codon in gene orientation).
- Count convention: pure CAG count.
- Model class: **pure_str**; engine features: protein_consequence, diploid_genotype_classification.
- Range choice: normal [4, 18]; intermediate [19, 20]; pathogenic [21, 33].
- Main conflicts: pathogenic_min -> 21.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:1388 CACNA1A | GeneFoundry hgnc_resolve_symbol HGNC:1388 |
| MANE Select | ENST00000360228.11 / NM_001127222.2 | GeneFoundry hgnc_get_gene HGNC:1388 (mane_select) |
| Strand | - | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding, Last Exon: 47 or 48 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr19:13318672-13318712 | chr19:13318672-13318711 | `(CAG)13` | 13 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr19;start=13318672;end=13318711) |
| hg38 | chr19:13207858-13207898 | chr19:13207858-13207897 | `(CAG)13` | 13 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr19;start=13207858;end=13207897) |
| t2t | chr19:13333136-13333176 | chr19:13333136-13333175 | `(CAG)13` | 13 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr19;start=13333136;end=13333175) |

- Boundary check: end -1 on every build (1 bp of the upstream CCG codon in gene orientation). STRipy: identical to chosen tract (hg19, hg38) (https://api.stripy.org/locus/CACNA1A).
- Flanks (gene orientation, codon-phased): 5' `...GCC (GGC)2 TCG GGG CCC CCG` / 3' `GCG GTG GCC AGG CCG ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 13.3 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SCA6_CACNA1A/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0008457 / 183086 / ORPHA:98758 | GeneFoundry mondo_resolve_disease OMIM:183086; orphanet_resolve_disease ORPHA:98758; seed |
| Inheritance | AD | seed disease.inheritance; GeneReviews NBK1140 |
| Mechanism | GoF/LoF | seed disease.mechanism |
| ClinGen | no assertion in GeneFoundry ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | Strong for MONDO:0008457, 4 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | polyQ Q13 in hg38 (C-terminal tail of Cav2.1) | sequence (inferred); GeneReviews NBK1140 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 4-18 | 19-20 | 21-33 |
| GeneReviews NBK1140:0002 | <=18 | 19 (questionable/mutable) | 20-33 full penetrance |
| STRipy | 4-18 | 19-20 | >=21 |
| **Chosen** | normal [4, 18] / intermediate [19, 20] / pathogenic [21, 33] / rule 21-22: onset modulated by other allele; two 19-20 alleles raise risk (PMID 39996131) | | |

- `length_model.pathogenic_min`: STRchive 21, STRipy 21, GeneReviews 2019 20 -> **21**. STRchive and STRipy agree and STRchive cites newer data (PMID 39996131); 20 is boundary-sensitive, include it in benchmarks.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CTG'] | seed |
| Seed interruptions (gene) | - | seed |
| Unit alphabet (chosen) | CAG | UCSC sequence; seed notes |
| Grammar | [{"segment": "body", "states": {"CAG": "self-loop"}}] | this work |

- Small expansions (+7 to +20 triplets): a short-read stress test for length precision rather than detection.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR fragment analysis up to ~100 repeats (GeneReviews NBK1140:0004) | GeneReviews NBK1140; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | green on 26 panels (gene entity; mostly non-STR CACNA1A disorders) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 325 annotations across EA2/FHM1/SCA6 | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | PMID 39996131 (allele interplay; STRchive ref, not opened); Erdmann 2025 PMID 40898875 | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| pure_str | protein_consequence, diploid_genotype_classification | ref: (CAG)13 / (CAG)11; boundary_20: (CAG)20 / (CAG)13; homozygous_19: (CAG)19 / (CAG)19; typical_pathogenic: (CAG)22 / (CAG)13 |

## Gaps
- ClinGen has 0 assertions for CACNA1A-SCA6 in the snapshot
- ClinVar repeat records (tool failed)
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- "Last exon 47 or 48" vs MANE exon numbering not checked
