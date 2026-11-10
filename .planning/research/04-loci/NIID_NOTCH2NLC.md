# NIID_NOTCH2NLC: NOTCH2NLC 5' UTR GGC repeat (NIID, OPDM3, ETM6)

**Summary**
- A heterozygous GGC expansion in the NOTCH2NLC 5' UTR (+ strand) causes NIID, OPDM3 and ETM6 and may contribute to AD/PD. Ranges: benign 7–37, intermediate 38–65, pathogenic 66–517 (STRchive; ClinVar agrees).
- hg38 reference: 40 bp `(GGC)9(GGA)2(GGC)2G`. CHM13: 43 bp `(GGC)10(GGA)2(GGC)2G`. Both are normal and the STRchive boundaries are exact.
- **The hg19 interval is a paralog proxy.** chr1:145209323-145209354 holds `(GGC)7(GGA)2GGC`, with the NOTCH2NLA/B-type downstream signature (`GATACCC`), and UCSC RefSeq labels it NOTCH2NLA. The hg38 NOTCH2NLC ±60 bp context matches 160/160 only on the hg19 fix patch `chr1_jh636052_fix`. STRipy and PanelApp use the same hg19 position.
- **Paralogs:** NOTCH2NLA, NOTCH2NLB, NOTCH2NLR and NOTCH2 all carry a GGC/GGA tract. The 60 bp left flank is identical in every copy. Over ±1 kb they share 96.8–98.0 % identity (BLAT), so short reads near the tract map ambiguously.
- **Interruptions:** STRchive's CGG-frame "AGG" is the same thing as the literature's GGA (GGC frame), and "CAG" is the same as AGC. The proposed interruption `ACCGAGAAGATGCCCGCCCTGC` is not an interruption: it is the reference flank immediately 3' of the interval.
- No ClinGen or GenCC record exists, and GeneFoundry finds no GeneReviews chapter. PanelApp AU rates it green (normal 40, pathogenic 60).
- Model: interrupted_str, with a GGC body, GGA/AGC alternative states and a fixed `(GGA)k(GGC)m` suffix. It needs paralog-aware background reads and GC-bias coverage.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:53924 NOTCH2NLC (1q21.2) | GeneFoundry `hgnc_resolve_symbol` HGNC:53924 |
| MANE Select | ENST00000650865.2 / NM_001364013.2 | GeneFoundry `hgnc_get_gene_cross_references` |
| ClinVar transcript | NM_001364012.2 (c.-164GGC) | ClinVar VCV000691867 |
| Ensembl / Entrez / UniProt | ENSG00000286219 / 100996717 / P0DPK4 | GeneFoundry hgnc xrefs |
| Region, strand | 5' UTR, + | seed `identity` |

## Coordinates (0-based half-open)
| Build | Interval | Reference sequence (gene = ref orientation) | Triplets | Check |
|---|---|---|---|---|
| hg19 | chr1:145209323-145209354 | `(GGC)7(GGA)2GGC G`, then ...GATACCC | 10.33 | **Paralog proxy** (NOTCH2NLA-type). Exact NLC context only at chr1_jh636052_fix:6206155-6206315 (BLAT 160/160) (inferred) |
| hg38 | chr1:149390802-149390842 | `(GGC)9(GGA)2(GGC)2G`; CGG frame `AGG(CGG)9(AGG)2CGG CG` | 13.33 | Exact; unique 160/160 hit; UCSC [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=149390802;end=149390842) |
| CHM13 | chr1:148519695-148519738 | `(GGC)10(GGA)2(GGC)2G` | 14.33 | Exact; normal |

PanelApp hg38 149390803-149390829 (1-based) and STRipy hg38 149390802-149390829 cover only the pure GGC run, without the GGA/GGC suffix.

### Paralogs (BLAT, hg38 query ±60 bp, plus ±1 kb identity)
| Copy | Position (hg38) | 160 bp match | ±1 kb identity | Reference tract (gene orientation) |
|---|---|---|---|---|
| NOTCH2NLC | chr1:149390742-149390902 + | 160/160 | 1.000 | (GGC)9(GGA)2(GGC)2 |
| NOTCH2NLR | chr1:120724068-120724230 + (and alt MU273330v1) | 157/160 | 0.968 | (GGC)7(GGA)5GGC |
| NOTCH2 | chr1:120069353-120069506 − | 150/160 | 0.969 | (GGC)6(GGA)3GGC |
| NOTCH2NLA | chr1:146228728-146228881 − | 149/160 | 0.980 | GGCGGCCGC(GGC)4(GGA)2GGC |
| NOTCH2NLB | chr1:148679481-148679625 − | 141/160 | 0.977 | (GGC)4(GGA)2GGC |

On CHM13, NOTCH2NLA and NOTCH2NLB both carry `(GGC)7(GGA)2GGC` (chr1:145345604, chr1:146108664). Two features tell NOTCH2NLC apart: the extra 3' GGC, and `GATG` instead of `GATA` 12 bp downstream. NOTCH2NLR differs from NOTCH2NLC by only 3 mismatches in 160 bp. Sources: UCSC BLAT and the ncbiRefSeq track; family background in Fiddes et al. 2018, PMID:29856954 (unverified detail).

## Disease
| Item | Value | Source |
|---|---|---|
| NIID | MONDO:0011327, OMIM 603472, ORPHA:2289, AD | GeneFoundry `mondo_resolve_disease`, `orphanet_resolve_disease` |
| OPDM3 | OMIM 619473, MONDO:0023671 | GeneFoundry mondo |
| ETM6 | OMIM 618866, MONDO:0030027 | GeneFoundry mondo; GeneFoundry `hpo_get_phenotypes_for_gene` |
| Mechanism | GoF: uN2CpolyG (GGC-frame polyglycine), RNA toxicity; long expansions are hypermethylated and silenced | seed; PMID:31332380, PMID:34774111 |
| ClinGen | none (gene not in snapshot) | GeneFoundry `clingen_search_genes` not_found |
| GenCC | none | GeneFoundry `gencc_get_gene_curations` HGNC:53924 not_found |
| STRchive criTRia | Definitive, 14.0 | seed `critria_curation` |
| HPO (top) | urinary incontinence 22/52 (NIID), tongue weakness, facial weakness | GeneFoundry hpo (118 terms) |
| PanelApp | AU "Repeat Disorders" 3597 v1.16: NOTCH2NLC_NIID_GGC green | GeneFoundry `panelapp_get_panel_genes` |
| GeneReviews | no chapter in GeneFoundry corpus; NBK535148 absent | GeneFoundry `genereviews_search_passages` |
| Key papers | PMID:31178126, 31332380 (discovery); 37371433 (AGC interruptions); 34718964 (review); 34774111 (paternal transmission, contraction, methylation) | seed; GeneFoundry `pubtator_search_literature` |

## Ranges (triplets across the whole GGC/GGA tract; counting convention inferred)
| Source | Benign | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 7–37 | 38–65 | 66–517 |
| STRipy NIID / ETM6 | 7–39 / 4–41 | – | ≥66 / ≥60 |
| PanelApp AU | ≤40 | – | ≥60 |
| ClinVar VCV000691867 | – | – | 66–517 |
| **Chosen** | **7–37** | **38–65** | **66–517** (ETM6 60 kept as phenotype-specific) |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Body | GGC (GGC frame = polyG frame) | UCSC; seed |
| Normal 3' suffix | (GGA)2(GGC)2; control variation (AGG)(CGG)n(AGG)0-3(CGG)0-2 in CGG frame | seed notes; UCSC |
| Expansion interruptions | GGA (≡ AGG in CGG frame), AGC (≡ CAG), GGG | PMID:35245110, PMID:37371433 (112 GGC + 3 AGC + 2 GGA) |
| Phenotype link | GGA-interrupted expansions linked to muscle-weakness-dominant disease; pure GGC to dementia-type disease | attributed to PMID:31178126 / PMID:34718964 (unverified) |
| Rejected | `ACCGAGAAGATGCCCGCCCTGC` = reference 3' flank, not an interruption | UCSC hg38 149390842-149390902 |

## Assays and callers
| Kind | Tools | Source |
|---|---|---|
| Assays | RP-PCR / GC-rich PCR, saliva TP-PCR, Cas9-ONT, PacBio, long-read methylation, skin-biopsy p62 | PMID:31178126, 42411677, 34774111, 35245110 |
| Short-read | ExpansionHunter/STRipy. Unreliable: paralog MAPQ 0 and GC dropout | seed PMID:34034831; BLAT (inferred) |
| Long-read | TRGT, Straglr, NanoRepeat | (inferred) |

**Simulation notes.** The repeat is 100 % GC and the ±500 bp flanks are 68/72 % GC (UCSC). Illumina PCR libraries lose coverage here (PMID:21338519; PMID:22323520). A truthful benchmark should do three things:
1. Simulate reads from the four paralogs, or at least tag reads whose best alignment ties.
2. Use flanks of at least ~1 kb so that NOTCH2NLC-specific SNVs anchor the reads.
3. Treat hg19 as unsupported, or label it explicitly as the paralog proxy.

## Tralala modelling
| Item | Value |
|---|---|
| Class | interrupted_str |
| Grammar | body (GGC)n with GGA/AGC alternative states → suffix (GGA)k(GGC)m, with k 0–3 and m 0–2 |
| Engine features | segment grammar, somatic mosaicism (paternal expansion, contraction), methylation, biallelic expansions, paralog-aware background, GC-bias coverage, protein consequence (uN2CpolyG) |

## Gaps
- No ClinGen, GenCC or GeneReviews curation.
- Frequencies of each interruption class in expanded alleles are not tabulated.
- uN2CpolyG ORF start and frame coordinates are not curated.

## Unverified
- The GGA/pure-GGC phenotype association (PMID:31178126 full text not read).
- Paralog identity details from Fiddes 2018.
- That the hg19 fix-patch position is the true NOTCH2NLC (BLAT inference only).
- Biallelic expansion family (PMID:42001002).
- ClinVar was cross-checked through NCBI eutils, because the GeneFoundry `clinvar_search_variants` call timed out.
