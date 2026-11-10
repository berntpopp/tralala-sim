# HDL2_JPH3 (JPH3) locus research

**Summary**
- JPH3 (HGNC:14203), + strand, MANE ENST00000284262.3 / NM_020655.4. Disease Huntington disease-like 2 (MONDO:0011671, OMIM 606438), AD.
- Reference tract (gene orientation): hg38 `(CTG)14`; CHM13 `(CTG)16`. Counted copies hg19/hg38/CHM13 = 14/14/16. All normal on every build.
- STRchive boundaries: start +5 on every build: STRchive starts at G CTG C, one CTG and a lone C before the pure (CTG)n; end exact.
- Count convention: Pure CTG count on the plus (JPH3 sense) strand. GeneReviews counts CTG (NBK1529:0001). Whether the CTG before the lone C is counted is not stated, so the count could be 15 vs 14 (unverified).
- Model class: **pure_str**; engine features: strand_aware_motif, antisense_transcript_annotation, somatic_mosaicism.
- Range choice: normal [6, 28]; questionable [29, 39]; pathogenic [40, 60].
- Main conflicts: location_in_gene -> exon 2A of alternative transcripts (JPH3-202 ENST00000301008, JPH3-206 ENST00001124505).

## Identity

| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:14203 JPH3 | GeneFoundry hgnc_resolve_symbol HGNC:14203 |
| MANE Select | ENST00000284262.3 / NM_020655.4 | GeneFoundry hgnc_get_gene HGNC:14203 (mane_select) |
| Strand | + | seed identity.gene_strand; consistent with UCSC sequence phase |
| Location | Coding Exon 2 | seed identity.location_in_gene |

## Coordinates (0-based half-open)

| Build | STRchive (seed) | Chosen tract | Reference tract, gene orientation | Copies | Verification |
|---|---|---|---|---|---|
| hg19 | chr16:87637888-87637935 | chr16:87637893-87637935 | `(CTG)14` | 14 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr16;start=87637893;end=87637935) |
| hg38 | chr16:87604282-87604329 | chr16:87604287-87604329 | `(CTG)14` | 14 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr16;start=87604287;end=87604329) |
| t2t | chr16:93675723-93675776 | chr16:93675728-93675776 | `(CTG)16` | 16 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr16;start=93675728;end=93675776) |

- Boundary check: start +5 on every build: STRchive starts at G CTG C, one CTG and a lone C before the pure (CTG)n; end exact. STRipy: identical to chosen tract (hg19, hg38) (https://api.stripy.org/locus/JPH3).
- Flanks (gene orientation, codon-phased): 5' `...GGG CCG GAA GCC AGG GA GCTGC` / 3' `TAA GAT GGT TTC TGT GCA ...`. The 60 bp flanks are identical in hg19, hg38 and CHM13 (UCSC, this work).
- Seed ref_copies 15.6667 (STRchive = interval length / 3).
- STRchive locus page (https://strchive.org/loci/HDL2_JPH3/, v2.28.0) shows the same coordinates and ranges as the seed.

## Disease

| Field | Value | Source |
|---|---|---|
| MONDO / OMIM / Orphanet | MONDO:0011671 / 606438 / ORPHA:98934 | GeneFoundry mondo_resolve_disease OMIM:606438; orphanet_resolve_disease ORPHA:98934; seed |
| Inheritance | AD | seed disease.inheritance; GeneReviews NBK1529 |
| Mechanism | LoF/GoF | seed disease.mechanism |
| ClinGen | no assertion in GeneFoundry ClinGen snapshot | GeneFoundry clingen_get_gene_validity |
| GenCC | Definitive for MONDO:0011671, 3 submitters, no conflict | GeneFoundry gencc_get_gene_curations (release 2026-11-08) |
| criTRia | Definitive | seed critria_curation |
| Protein | Not defined under MANE. Sense: polyA/polyL/UTR depending on exon 2A splice acceptor. Antisense JPH3-AS: CAG = putative polyQ (GeneReviews NBK1529:0041) | sequence (inferred); GeneReviews NBK1529 |

## Ranges by source

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 6-28 | 29-39 | 40-60 |
| GeneReviews NBK1529:0001 | 6-28 | 29-39 questionable | >=40 |
| STRipy | 6-28 | 29-39 | >=40 |
| **Chosen** | normal [6, 28] / questionable [29, 39] / pathogenic [40, 60] | | |

- `identity.location_in_gene`: STRchive Coding Exon 2, Ensembl MANE ENST00000284262 no MANE exon overlaps the repeat (intronic for MANE), GeneReviews exon 2A, absent from primary transcript; may encode polyA/polyL or be 3' UTR -> **exon 2A of alternative transcripts (JPH3-202 ENST00000301008, JPH3-206 ENST00001124505)**. protein consequence cannot be taken from MANE.

## Motifs and interruptions

| Item | Value | Source |
|---|---|---|
| Pathogenic motif (gene / ref) | ['CTG'] / ['CTG'] | seed |
| Seed interruptions (gene) | - | seed |
| Unit alphabet (chosen) | CTG | UCSC sequence; seed notes |
| Grammar | [{"segment": "prefix", "literal": "CTGC", "note": "one CTG plus a single C 5' of the tract, in all builds"}, {"segment": "body", "states": {"CTG": "self-loop"}}] | this work |

- Orientation: JPH3 is on the plus strand and the motif is CTG on both the reference and the gene sense strand. The disease-relevant CAG is on the antisense transcript JPH3-AS. A pack that reports a "CAG repeat" for HDL2 must state that the CAG is antisense.
- In the CTG phase, TAA follows the tract immediately (inferred; whether this is a stop codon depends on the exon 2A reading frame).

## Assays and callers

| Item | Value | Source |
|---|---|---|
| Assays | PCR-based assays; ATXN-panel style fragment sizing (GeneReviews NBK1529:0001, detail truncated) | GeneReviews NBK1529; seed notes.detection |
| Callers | not checked | gap |
| PanelApp | max amber (AU Mendeliome, ID, paroxysmal dyskinesia); UK red | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 39 annotations, e.g. HP:0000716 depression, HP:0000708 atypical behavior | GeneFoundry hpo_get_phenotypes_for_gene; seed disease.hpo_terms |
| Recent literature | Bocoum 2024 PMID 38617831 (HDL2 in Mali); PMID 40187026 (African founder; STRchive ref) | GeneFoundry pubtator_search_literature |
| ClinVar | not retrieved: clinvar_search_variants returned internal errors and get_variant timed out | GeneFoundry |

## Modelling class

| Class | Engine features | Variant catalog (synthetic) |
|---|---|---|
| pure_str | strand_aware_motif, antisense_transcript_annotation, somatic_mosaicism | ref: CTGC (CTG)14 / CTGC (CTG)16; questionable: CTGC (CTG)34 / CTGC (CTG)14; pathogenic: CTGC (CTG)50 / CTGC (CTG)14 |

## Gaps
- JPH3-AS transcript coordinates
- ClinGen: JPH3 not in snapshot
- ClinVar (tool failed)
- ExpansionHunter/TRGT/LongTR catalog definitions for this locus were not checked

## Unverified
- Clinical counting rule for the CTG before the lone C
- Population distribution (African ancestry enrichment)
