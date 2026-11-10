# SCA3_ATXN3 (ATXN3) locus research

**Summary**
- ATXN3 (HGNC:7106), - strand, MANE ENST00000644486.2 / NM_004993.6. Disease Spinocerebellar ataxia type 3/Machado-Joseph disease (MONDO:0007182, OMIM 109150), AD.
- Reference tract (gene orientation): hg38 `(CAG)2 CAA AAG CAG CAA (CAG)8`; CHM13 `(CAG)2 CAA AAG CAG CAA (CAG)22`. Counted copies hg19/hg38/CHM13 = 14/14/28. All normal on every build.
- STRchive boundaries: exact on every build.
- Count convention: Total triplets from the first CAG of the fixed (CAG)2 CAA AAG CAG CAA prefix to the last CAG (inferred; matches STRchive ref_copies 14). STRipy coordinates imply a 4-triplet shorter count.
- Model class: **interrupted_str**; engine features: segment_grammar, protein_consequence, somatic_mosaicism.
- Range choice: normal [11, 44]; intermediate_incomplete_penetrance [45, 59]; full_penetrance [60, 87].
- Main conflicts: pathogenic_max -> 87; pathogenic_min -> 60; hg38 -> 92071010-92071052.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:7106 ATXN3 | GeneFoundry hgnc_resolve_symbol HGNC:7106 |
| MANE Select | ENST00000644486.2 / NM_004993.6 | GeneFoundry hgnc_get_gene HGNC:7106 (mane_select) |
| Strand | - | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 10 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr14:92537354-92537396 | chr14:92537354-92537396 | `(CAG)2 CAA AAG CAG CAA (CAG)8` | 14 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr14;start=92537354;end=92537396) |
| hg38 | chr14:92071010-92071052 | chr14:92071010-92071052 | `(CAG)2 CAA AAG CAG CAA (CAG)8` | 14 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr14;start=92071010;end=92071052) |
| t2t | chr14:86300519-86300603 | chr14:86300519-86300603 | `(CAG)2 CAA AAG CAG CAA (CAG)22` | 28 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr14;start=86300519;end=86300603) |

- Boundary check: exact on every build. STRipy: hg38 chr14:92071010-92071040 (30 bp): covers only CAG CAA (CAG)8 at the 3' end (gene orientation), i.e. 10 vs 14 triplets (https://api.stripy.org/locus/ATXN3).
- Flanks (gene orientation, codon-phased): 5' `...TTT GAA TGT TTC AGA` / 3' `GGG GAC CTA TCA GGA CAG ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 14.0 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SCA3_ATXN3/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0007182 / 109150 / ORPHA:98757 | GeneFoundry mondo_resolve_disease OMIM:109150; orphanet_resolve_disease ORPHA:98757; seed |
| Inheritance | AD | seed disease.inheritance; GeneReviews NBK1196 |
| Mechanism | GoF | seed disease.mechanism |
| ClinGen | no assertion in GeneFoundry ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0007182, 3 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | Q Q Q K Q Q Qn (AAG = Lys); hg38 13 Q + 1 K | sequence (inferred); GeneReviews NBK1196 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 11-44 | 45-59 | 60-87 |
| GeneReviews NBK1196:0036 | 12-44 | 45 to ~59 (smallest unstable 45) | ~60-97 |
| STRipy | 12-44 | 45-55 | >=56 |
| **Chosen** | normal [11, 44] / intermediate_incomplete_penetrance [45, 59] / full_penetrance [60, 87] | | |

- `length_model.pathogenic_max`: STRchive 87, GeneReviews table 97 -> **87**. GeneReviews table value not traced to a primary source; kept STRchive. Raise sampling ceiling to 97 if confirmed.
- `length_model.pathogenic_min`: STRchive 60, GeneReviews ~60, STRipy 56 -> **60**. two sources agree.
- `coordinates.hg38`: STRchive 92071010-92071052, STRipy 92071010-92071040 -> **92071010-92071052**. STRipy drops the 5' (CAG)2 CAA AAG prefix (gene orientation).

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CTG'] | seed |
| Seed interruptions (gene) | ['CAA', 'CCT'] | seed |
| Unit alphabet (chosen) | CAG, CAA, AAG | UCSC sequence; seed notes |
| Grammar | [{"segment": "prefix", "literal": "CAGCAGCAAAAGCAGCAA"}, {"segment": "body", "states": {"CAG": "self-loop", "CAA": "rare interruption (PMID 35245110)"}}] | this work |

- CHM13 carries 28 triplets (normal, longer than hg38 14).
- The codon directly 3' of the tract is GGG in all builds; the known C987GG/G987GG SNP at this position was not checked (unverified).

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | Conventional PCR; TP-PCR; Southern / long-range PCR; apparent homozygote needs TP-PCR (GeneReviews NBK1196:0035/0036). Long reads (PMID 40890629) | GeneReviews NBK1196; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | gene entity on UK/AU panels only at red (STR entities are separate and were not queried) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 177 annotations, e.g. HP:0000011 neurogenic bladder | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Liu 2025 PMID 40890629 (long-read ATXN3); Erdmann 2025 PMID 40898875 | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| interrupted_str | segment_grammar, protein_consequence, somatic_mosaicism | ref_hg38: prefix (CAG)8 / prefix (CAG)22; intermediate: prefix (CAG)45 / prefix (CAG)8; full_penetrance: prefix (CAG)66 / prefix (CAG)17; caa_in_expansion: prefix (CAG)30 CAA (CAG)35 / prefix (CAG)17 |

## Gaps
- ClinVar repeat records (tool failed)
- Caller catalogs not checked
- Frequency of CAA in expanded alleles
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- GeneReviews table upper bound ~97 vs STRchive 87
- ClinGen: ATXN3 not in GeneFoundry snapshot
- Whether STRipy coordinates are 0- or 1-based (values match my 0-based tracts at 6 of 9 loci)
