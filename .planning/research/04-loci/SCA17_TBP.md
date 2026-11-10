# SCA17_TBP (TBP) locus research

**Summary**
- TBP (HGNC:11588), + strand, MANE ENST00000392092.7 / NM_003194.5. Disease Spinocerebellar ataxia type 17 (MONDO:0011781, OMIM 607136), AD (digenic TBP/STUB1 = SCA17-DI).
- Reference tract (gene orientation): hg38 `(CAG)3 (CAA)3 (CAG)8 CAA CAG CAA (CAG)19 CAA CAG`; CHM13 `(CAG)3 (CAA)3 (CAG)11 CAA CAG CAA (CAG)16 CAA CAG`. Counted copies hg19/hg38/CHM13 = 38/38/38. All normal on every build.
- STRchive boundaries: start +1 (last G of upstream AGG); end +4: STRchive stops 4 bp before the end of the terminal CAA CAG, which GeneReviews counts as part of the allele.
- Count convention: Total CAG + CAA triplets of the whole polyQ-coding tract (GeneReviews NBK1438:0001). Reference = 38 under this rule; STRchive interval gives 37 and STRipy 36.
- Model class: **complex**; engine features: segment_grammar, categorical_literal_segments, protein_consequence, somatic_mosaicism, digenic_modifier_tag.
- Range choice: normal [25, 40]; reduced_penetrance [41, 48]; full_penetrance [49, 66].
- Main conflicts: ref_copies -> 38.

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:11588 TBP | GeneFoundry hgnc_resolve_symbol HGNC:11588 |
| MANE Select | ENST00000392092.7 / NM_003194.5 | GeneFoundry hgnc_get_gene HGNC:11588 (mane_select) |
| Strand | + | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 3 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr6:170870994-170871105 | chr6:170870995-170871109 | `(CAG)3 (CAA)3 (CAG)8 CAA CAG CAA (CAG)19 CAA CAG` | 38 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr6;start=170870995;end=170871109) |
| hg38 | chr6:170561906-170562017 | chr6:170561907-170562021 | `(CAG)3 (CAA)3 (CAG)8 CAA CAG CAA (CAG)19 CAA CAG` | 38 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr6;start=170561907;end=170562021) |
| t2t | chr6:171935458-171935569 | chr6:171935459-171935573 | `(CAG)3 (CAA)3 (CAG)11 CAA CAG CAA (CAG)16 CAA CAG` | 38 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr6;start=171935459;end=171935573) |

- Boundary check: start +1 (last G of upstream AGG); end +4: STRchive stops 4 bp before the end of the terminal CAA CAG, which GeneReviews counts as part of the allele. STRipy: hg38 chr6:170561907-170562015: same start, ends 6 bp early (drops terminal CAA CAG) -> 36 triplets (https://api.stripy.org/locus/TBP).
- Flanks (gene orientation, codon-phased): 5' `...GAA GAG (CAA)2 AGG` / 3' `GCA GTG GCA GCT GCA GCC GTT (CAG)2 ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 37.0 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/SCA17_TBP/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0011781 / 607136 / ORPHA:98759 | GeneFoundry mondo_resolve_disease OMIM:607136; orphanet_resolve_disease ORPHA:98759; seed |
| Inheritance | AD (digenic TBP/STUB1 = SCA17-DI) | seed disease.inheritance; GeneReviews NBK1438 |
| Mechanism | LoF/GoF | seed disease.mechanism |
| ClinGen | no assertion in GeneFoundry ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0011781, 4 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | contiguous polyQ (CAG and CAA both Gln): Q38 on all three builds | sequence (inferred); GeneReviews NBK1438 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 25-40 | 41-48 | 49-66 |
| GeneReviews NBK1438:0001 | 25-40 | 41-48 reduced penetrance | >=49 (max 66) |
| STRipy | 25-40 | 41-48 | >=49 |
| **Chosen** | normal [25, 40] / reduced_penetrance [41, 48] / full_penetrance [49, 66] / rule 41-46 with STUB1 variant = SCA17-DI | | |

- `motifs.ref_copies`: STRchive 37.0, this work, GeneReviews convention 38, STRipy interval 36 -> **38**. only the full CAG/CAA tract matches the clinical counting rule.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CAG'] / ['CAG'] | seed |
| Seed interruptions (gene) | ['CAA'] | seed |
| Unit alphabet (chosen) | CAG, CAA | UCSC sequence; seed notes |
| Grammar | [{"segment": "s1", "literal": "CAGCAGCAG"}, {"segment": "s2", "literal": "CAACAACAA"}, {"segment": "x", "unit": "CAG", "variable": true}, {"segment": "mid", "choice": {"canonical": "CAACAGCAA", "lost": ""}, "note": "present in all stably transmitted alleles; absent in unstable families (GeneReviews NBK1438:0002)"}, {"segment": "y", "unit": "CAG", "variable": true}, {"segment": "tail", "literal": "CAACAG"}] | this work |

- hg38 and CHM13 have the same total (38) but different x/y split (8/19 vs 11/16): a length-only truth set would call them identical, a structure-aware one would not.
- 38 is at the upper end of normal (25-40); a 3-triplet expansion of the reference crosses into reduced penetrance.

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR sizing up to ~66; short reads detect but cannot size >250 bp (STRchive notes.detection) | GeneReviews NBK1438; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | gene entity on UK/AU panels only at red (STR entities are separate and were not queried) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 89 annotations | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | GeneReviews NBK1438 (Zuhlke 2001, Maltecca 2003 on loss of CAA CAG CAA) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| complex | segment_grammar, categorical_literal_segments, protein_consequence, somatic_mosaicism, digenic_modifier_tag | ref: (CAG)3 (CAA)3 (CAG)8 CAACAGCAA (CAG)19 CAACAG / (CAG)3 (CAA)3 (CAG)9 CAACAGCAA (CAG)16 CAACAG; reduced_penetrance_stable: (CAG)3 (CAA)3 (CAG)11 CAACAGCAA (CAG)24 CAACAG / ref; full_interrupted: (CAG)3 (CAA)3 (CAG)10 CAACAGCAA (CAG)36 CAACAG / ref; full_pure_unstable: (CAG)3 (CAA)3 (CAG)46 CAACAG / ref |

## Gaps
- Population distribution of x and y segment lengths
- ClinGen: TBP not in snapshot
- ClinVar (tool failed)
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- TBP STRchive location "Coding Exon 3" vs MANE not checked
