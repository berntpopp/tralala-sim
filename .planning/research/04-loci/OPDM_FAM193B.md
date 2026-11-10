# OPDM_FAM193B: FAM193B 5' UTR CGG repeat (provisional OPDM)

**Summary**
- A provisional OPDM locus: CGG (gene) / CCG (+ reference) in the FAM193B 5' UTR (− strand). It rests on two affected siblings (194 and 198 repeats) and an unaffected parent (158). A 675-repeat unaffected carrier was hypermethylated and silenced.
- hg19/hg38: 42 bp of pure CCG = 14.00 units, exact.
- CHM13: 44 bp `CGCCGC`+`GC`+13 pure units. **CHM13 carries a 2 bp insertion/interruption at the + strand 5' edge**, so it is not a pure reference.
- No ClinGen, GenCC, HPO, OMIM disease or ClinVar repeat record exists, and the gene is not in STRipy. PanelApp AU rates it red.
- Seed `identity.year` 2026 cites a 2025 bioRxiv preprint (PMID:39868092). The earliest report is RExPRT, Genome Biol 2024 (PMID:38297326). The overlay overrides the year to 2024.
- Model: pure_str, with methylation as a penetrance modifier.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:25524 FAM193B (5q35.3) | GeneFoundry `hgnc_resolve_symbol` |
| MANE | ENST00000514747.6 / NM_001190946.3 | GeneFoundry hgnc xrefs |
| Region, strand | 5' UTR, − | seed |

## Coordinates (0-based half-open)
| Build | Interval | Sequence (+) | Units | Check |
|---|---|---|---|---|
| hg19 | chr5:176981490-176981532 | C(GCC)13GC | 14.00 | Exact, pure |
| hg38 | chr5:177554489-177554531 | same | 14.00 | Exact; [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr5;start=177554489;end=177554531) |
| CHM13 | chr5:178096748-178096792 | CGCCGC**GC**CGCC…(13 pure) | 14.67 | Interrupted prefix; normal |

## Disease
| Item | Value | Source |
|---|---|---|
| Disease | OPDM (generic) MONDO:0025193, ORPHA:98897 | seed; GeneFoundry `mondo_resolve_disease` |
| ClinGen / GenCC | none | GeneFoundry clingen not_found; gencc unresolved |
| HPO | no gene annotation | GeneFoundry `hpo_get_phenotypes_for_gene` (0) |
| PanelApp | AU FAM193B_OPDM_CGG red, normal 50, pathogenic 194 | GeneFoundry panelapp |
| ClinVar | none | NCBI eutils (0) |
| Papers | PMID:38297326 (RExPRT), 39868092 (1,027 HiFi genomes), 42326780 (methylation) | GeneFoundry `pubtator_search_literature` |

## Ranges (CGG units)
| Source | Benign | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 0–50 | 158 | 194–198 |
| PanelApp AU | ≤50 | – | ≥194 |
| **Chosen** | **0–50** | **158** (unaffected carrier) | **194–198** (n=2) |

## Assays and callers
- Long-read HiFi profiling (TRGT/LPS, PMID:39868092).
- Long-read methylation (PMID:42326780).

GC context: flanks 77/56 %.

## Tralala modelling
- Class: pure_str.
- Features: methylation, GC-bias coverage.
- The CHM13 reference needs a fixed interrupted prefix.

## Gaps
- A single family; no type number.
- Not in STRipy, OMIM or HPO.

## Unverified
- The benign upper bound of 50.
- The 675-repeat carrier paper (PMID:42326780) was not read.
