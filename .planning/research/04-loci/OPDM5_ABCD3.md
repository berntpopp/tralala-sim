# OPDM5_ABCD3: ABCD3 5' UTR CCG repeat (OPDM5)

**Summary**
- A heterozygous CCG expansion in ABCD3 (+ strand, so gene and reference orientation are both CCG) causes OPDM5, mainly in individuals of European ancestry (PMID:39068203). Pathogenic range 118–694.
- All builds hold 23 bp `(GCC)7GC` = 7.67 units, matching seed ref_copies 7.7: pure, normal, unique (BLAT).
- **Seed MONDO is the generic OPDM parent (0025193).** The specific term is MONDO:0980937 / OMIM 621446 (GeneFoundry mondo xref, confirmed by HPO). The overlay overrides it.
- STRipy lists OMIM 164310 (OPDM1) for ABCD3, which is a STRipy error.
- ClinGen and GenCC curate ABCD3 only for bile acid synthesis defect 5 (AR); OPDM5 has no curation.
- Model: pure_str.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:67 ABCD3 (1p21.3) | GeneFoundry `hgnc_resolve_symbol` |
| MANE | ENST00000370214.9 / NM_002858.4 | GeneFoundry hgnc xrefs |
| Region, strand | 5' UTR, + | seed |

## Coordinates (0-based half-open)
| Build | Interval | Sequence | Units | Check |
|---|---|---|---|---|
| hg19 | chr1:94883977-94884000 | (GCC)7GC | 7.67 | Exact |
| hg38 | chr1:94418421-94418444 | (GCC)7GC | 7.67 | Exact; [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=94418421;end=94418444) |
| CHM13 | chr1:94266544-94266567 | (GCC)7GC | 7.67 | Exact |

STRipy and PanelApp end 2 bp earlier (94418442), leaving out the partial unit `GC`.

## Disease
| Item | Value | Source |
|---|---|---|
| OPDM5 | MONDO:0980937, OMIM 621446, AD | GeneFoundry `mondo_get_disease` |
| Other ABCD3 disease | CBAS5 MONDO:0014564, ClinGen Limited AR; GenCC Moderate | GeneFoundry `clingen_get_gene_validity`, `gencc_get_genes_curations` |
| HPO | ptosis 24/24, ophthalmoplegia 14/20 (OMIM 621446) | GeneFoundry hpo |
| PanelApp | AU ABCD3_OPDM_GCC green, normal 50, pathogenic 118 | GeneFoundry panelapp |
| ClinVar | VCV004540400 "(CCG)n repeat expansion, 5' UTR" Pathogenic (OMIM) | NCBI eutils |
| Mechanism | overexpression of transcripts | seed, PMID:39068203 |

## Ranges (CCG units)
| Source | Benign | Pathogenic |
|---|---|---|
| STRchive | 3–44 | 118–694 |
| STRipy | 3–44 | ≥118 |
| PanelApp AU | ≤50 | ≥118 |
| **Chosen** | **3–44** | **118–694** (from the primary paper) |

## Motifs and interruptions
No interruptions are reported. The unit is CCG on both strands' convention (gene is +).

## Assays and callers
| Kind | Tools | Source |
|---|---|---|
| Assays | RP-PCR, long-read | PMID:39068203 |
| Short-read | ExpansionHunter underestimates | PMID:39068203 |
| Long-read | TRGT, Straglr | (inferred) |

GC context: flanks 68/71 %.

## Tralala modelling
- Class: pure_str (one self-transitioning CCG state, plus suffix `GC`).
- Features: GC-bias coverage.

## Gaps
- The intermediate range is undefined.
- No OPDM5 validity curation.

## Unverified
- Whether the tract is strictly 5' UTR or sits at the exon 1/intron 1 boundary. The 5' flank contains a donor-like `AAG|GTA` (inferred only).
