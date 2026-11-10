# OPML1_NUTM2B-AS1: NUTM2B-AS1 lncRNA CGG repeat (OPML1)

**Summary**
- A heterozygous CGG expansion in exon 1 of the lncRNA NUTM2B-AS1 (+; antisense LOC642361) causes oculopharyngeal myopathy with leukoencephalopathy 1. Pathogenic alleles run from 161 to about 700 repeats (STRchive, STRipy).
- References: hg19/hg38 21 bp `(GGC)7`; CHM13 30 bp `(GGC)10`. All pure, normal and exact.
- **Segmental-duplication paralogs.** The ±60 bp window matches chr2:127.89 Mb (AMMECR1L region, 139/141) and NUTM2A-AS1 chr10:87.34 Mb (135/141, interrupted tract). The same applies on CHM13. Short-read mappability is therefore a concern, as at NOTCH2NLC, though milder.
- **Range conflict:** PanelApp AU and ClinVar VCV000692219 give pathogenic ≥35 (OMIM-derived open bound) against 161 in STRchive and STRipy. The overlay chooses 161.
- No MANE transcript (lncRNA), no ClinGen and no GenCC record.
- Model: pure_str with paralog-aware background.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:51204 NUTM2B-AS1 (10q22.3), lncRNA | GeneFoundry `hgnc_resolve_symbol` |
| Transcript | no MANE; RefSeq NR_120613 (HGNC); ClinVar uses NR_120611.1 | GeneFoundry `hgnc_get_gene_cross_references`; ClinVar |
| Region, strand | exon 1 of lncRNA, + | seed |

## Coordinates (0-based half-open)
| Build | Interval | Sequence | Units | Check |
|---|---|---|---|---|
| hg19 | chr10:81586139-81586160 | (GGC)7 | 7 | Exact |
| hg38 | chr10:79826383-79826404 | (GGC)7 | 7 | Exact; [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr10;start=79826383;end=79826404) |
| CHM13 | chr10:80695718-80695748 | (GGC)10 | 10 | Exact |

STRipy's hg38 start (79826377) adds 6 bp of imperfect `GCGGCG` upstream.

### Paralogs (BLAT, ±60 bp)
| Copy | hg38 | Match | Tract |
|---|---|---|---|
| chr2 (AMMECR1L / LOC107985944) | chr2:127885935 | 139/141 | GGC×7-like |
| NUTM2A-AS1 | chr10:87342367 | 135/141 | GGCGGAGGC(GGC)3 |

## Disease
| Item | Value | Source |
|---|---|---|
| OPML1 | MONDO:0032843, OMIM 618637, AD | GeneFoundry `mondo_resolve_disease` |
| ClinGen / GenCC | none | GeneFoundry not_found / unresolved |
| HPO | ptosis 6/6, ophthalmoplegia 3/4 | GeneFoundry hpo |
| PanelApp | AU NUTM2B-AS1_OPDM_CCG green, normal 16, pathogenic 35 | GeneFoundry panelapp |
| ClinVar | VCV000692219 NR_120611.1:n.192CCG[(35_?)] | NCBI eutils |
| Orphanet | no match for OPML label | GeneFoundry `orphanet_resolve_disease` not_found |

## Ranges (CGG units)
| Source | Benign | Pathogenic |
|---|---|---|
| STRchive | 3–16 | 161–700 |
| STRipy | 3–16 | ≥161 |
| PanelApp AU / ClinVar | ≤16 | ≥35 |
| **Chosen** | **3–16** | **161–700** (17–160 uncharacterised; see PMID:38159879) |

## Assays and callers
| Kind | Tools | Source |
|---|---|---|
| Assays | RP-PCR, long-read | PMID:39308795, 38159879 |
| Callers | ExpansionHunter (STRipy), with paralog risk; TRGT/Straglr | STRipy; BLAT; (inferred) |

GC context: flanks 78/65 %.

## Tralala modelling
- Class: pure_str.
- Features: paralog-aware background, GC-bias coverage.

## Gaps
- Few families.
- The intermediate range is undefined.
- No data on interruptions in expanded alleles.

## Unverified
- The origin of the "35" threshold.
- Paralog structure beyond the 141 bp window.
