# SCA27B_FGF14 (GAA-FGF14-related ataxia, SCA27B)

**Summary**
- FGF14 (HGNC:3671), minus strand, intron 1 (the intron number depends on transcript). The repeat is (GAA)n on the + strand (TTC on the gene strand).
- GRCh38 has GAAGAAAGA-AA(GAA)50-TAG. CHM13 has **pure (GAA)81** and lacks both the 5' impurity and the 3' TAG. Both alleles are normal, but the CHM13 one is 31 units longer.
- The seed hg19/hg38 start includes a 2-bp partial unit. I trimmed it, which matches STRipy.
- Thresholds disagree:
  - GeneReviews: normal 6-249, reduced penetrance 250-300, pathogenic >300, GAA-pure only.
  - STRchive: 8-179 / 180-319 / 320-937.
  - STRipy: 1-179 / 180-249 / ≥250.
  - Mohren 2024: pure GAA is enriched in patients from 180-200 repeats.
- I chose GeneReviews and kept 180-249 as a "risk zone" tag.
- Motif replacement matters. (GAAGGA)n hexamer expansions are benign. GCA and other interruptions reduce pathogenicity. Somatic mosaic interruptions exist (mDRILS). Pathogenicity should be scored on the longest pure GAA tract.
- Model: **motif_replacement**, with classes pure GAA, GAAGGA and interrupted.
- GenCC has **no SCA27B assertion**, only SCA27/27A. ClinGen: none. I found no ClinVar GAA-repeat record.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:3671 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000376143.5 / NM_004115.4 | hgnc_get_gene_cross_references |
| Region / strand | Intron 1 (seed); minus | seed |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr13:102813924-102814076 | AA(GAA)50; 5' GAAGAAAGA, 3' TAG | override start → 102813926 (= STRipy) |
| hg38 | chr13:102161574-102161726 | AA(GAA)50 | override start → 102161576 (= STRipy) |
| T2T | chr13:101377549-101377792 | (GAA)81 pure | confirm |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0859340 "SCA27B, late-onset" / ORPHA:675216 / 620174 | GeneFoundry mondo/orphanet; seed |
| Inheritance / mechanism | AD with reduced penetrance; LoF (reduced transcript) | seed; NBK599589:0000 |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | SCA27 / SCA27A Strong; AR cerebellar ataxia Limited; none for SCA27B | gencc_get_genes_curations |
| HPO | 48 annotations (seed 9) | hpo_get_phenotypes_for_gene |
| PanelApp | 13 panels, max green | panelapp_get_panels_for_genes |

## Ranges (GAA units)
| Source | Normal | Intermediate | Pathogenic | Convention |
|---|---|---|---|---|
| STRchive | 8-179 | 180-319 | 320-937 | total |
| GeneReviews NBK599589:0001 | 6-249 | 250-300 (likely pathogenic, reduced penetrance) | >300 | GAA-pure required |
| STRipy | 1-179 | 180-249 | ≥250 | |
| Mohren 2024 (PMID 39227614) | | uninterrupted 180-200 already enriched | | pure tract |
| Laß 2025 (PMID 40379261) | pure tract <200 vs >200 clusters | | | longest pure GAA |
| Erdmann 2025 (PubTator 40898875) | | | pure >180 RU used | |
| **Chosen** | 6-249 | 250-300; risk_zone 180-249 | ≥301 | longest pure GAA |

## Motifs and interruptions
| Class | Structure | Effect | Source |
|---|---|---|---|
| pathogenic | pure (GAA)n | penetrance rises with size | NBK599589:0001 |
| benign hexamer | (GAAGGA)n (= AAGGAG) | same frequency in cases and controls | PMID 39227614 |
| interrupted | GCA, GAG, GAAGAAAGAA, GAAAAGAAGAAGGAAGAAGGAA, GAAAAGAAGAAGGAA, GCAGAAGAAGAAGAA | lowers the pure length; somatic mosaic interruptions (mDRILS) | PMID 40379261 |

The seed lists the benign motif as the 3-mer "AGG". The real benign unit is a 6-mer (GAAGGA), so I recorded this as a conflict.

## Assays and callers
Long-range PCR, bidirectional RP-PCR and long reads. Optical mapping detects only expansions above 200 (seed). Short reads cannot size beyond about 50 triplets (NBK599589:0001). Callers: ExpansionHunter (screen), TRGT, LongTR (inferred).

## Modelling class
**motif_replacement**: an allele-level class chosen first, then a within-class chain. Engine needs: allele motif class, purity-based labels (longest pure run), somatic mosaic interruptions, flank haplotype variants (the hg38 5' GAAGAAAGA is absent on CHM13).

## Gaps
- No ClinVar repeat record found.
- The transcript for "intron 1" (FGF14-1b vs MANE) was not resolved.
- The distribution of interruption positions is unknown.

## Unverified
- The Mohren and Laß numbers come from abstracts only.
- The maternal-expansion tag is from the seed and was not checked.
