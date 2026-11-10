# SCA4_ZFHX3 (spinocerebellar ataxia type 4)

**Summary**
- ZFHX3 (HGNC:777), minus strand, coding in the last exon. The repeat is GGC, encoding polyglycine.
- The gene-orientation reference is (GGC)4 GGT GGC AGT (GGC)5 GGT (GGC)8, i.e. 21 units in hg19 and hg38. CHM13 has 22 units ((GGC)9 at the 3' end). All are normal.
- The seed end includes a 1-bp partial unit. I trimmed it, which matches STRipy.
- Wallenius 2024 (PMID 38035881) reports that normal alleles carry interruptions and expanded alleles do not. Loss of interruptions plus length drives disease.
- Ranges: STRchive 14-26 / 27-45 / 46-74; STRipy 5-30 / 31-41 / ≥42; ClinVar GGC[42-74]. I chose STRchive and recorded the 42-vs-46 conflict.
- Model: **interrupted STR with an interruption-loss allele class**. It also needs a protein-consequence module (polyGly length).
- GenCC SCA4: Strong (PanelApp AU), Moderate (Ambry). ClinGen: none.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:777 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000268489.10 / NM_006885.4 | hgnc_get_gene_cross_references |
| Region / strand | Coding, last exon; minus | seed |

## Coordinates (0-based half-open)
| Build | Seed | UCSC (+ strand) | Result |
|---|---|---|---|
| hg19 | chr16:72821593-72821657 | (GCC)8ACC(GCC)5ACTGCCACC(GCC)4 + G | override → 72821593-72821656 (= STRipy) |
| hg38 | chr16:72787694-72787758 | same | override → 72787694-72787757 (= STRipy) |
| T2T | chr16:78605502-78605569 | (GCC)9… + G | override → 78605502-78605568 |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0010847 / ORPHA:98765 / 600223 | GeneFoundry; seed |
| Mechanism | polyGly GoF (theorized); p62 inclusions | seed; PMID 38035881 |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | SCA4 Strong / Moderate; also NDD (Definitive, Ambry) | gencc_get_genes_curations |
| HPO | 31 annotations | hpo_get_phenotypes_for_gene |
| PanelApp | 9 panels, max green | panelapp_get_panels_for_genes |
| GeneReviews | NBK1138:0008 overview entry only | genereviews_search_passages |

## Ranges (GGC codons, total including interruptions; inferred convention)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 14-26 | 27-45 | 46-74 |
| STRipy | 5-30 | 31-41 | ≥42 |
| ClinVar VCV002671874 | | | GGC[42-74] |
| Cogan 2025 review (PubTator 40026258) | | | 48-57 observed |
| **Chosen** | 14-26 | 27-45 | 46-74 |

## Motifs
GGC body. Normal alleles carry GGT and AGT interruptions; expanded alleles are pure or near-pure (PMID 38035881). A 2026 ALS study characterises motif composition (PubTator 42736322; not read).

## Assays and callers
Targeted long reads; screening by short-read WGS (PMID 38035881). Callers: TRGT, LongTR, ExpansionHunter (inferred; GC-rich).

## Modelling class
**interrupted_str**. The normal class has fixed interruption positions; the expanded class is a pure GGC self-loop. Engine needs: allele class for interruption loss, a polyGly protein-consequence module, and GC bias.

## Gaps
- No SCA4 GeneReviews chapter.
- Codon frame vs the MANE CDS was not checked.

## Unverified
- The counting convention (total including interruptions) is inferred.
- pathogenic_max 74 comes from the seed only.
