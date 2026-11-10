# SCA12_PPP2R2B (spinocerebellar ataxia type 12)

**Summary**
- PPP2R2B (HGNC:9305), minus strand, 5' UTR / upstream region. The repeat is CAG on the gene strand (CTG on +). The reference is pure (CAG)10 in hg19 and hg38 and (CAG)15 on CHM13; all are normal.
- The seed intervals include 1 bp of partial unit at each end (G…C). I trimmed them to the unit-aligned tract, which matches STRipy hg19 and hg38.
- Ranges: STRchive 6-32 / 40-49 / 51-78 (PMID 37906407). STRipy 6-32 / 33-50 / ≥51. A 2026 Indian-cohort paper says "≥43". I chose STRchive.
- Model: **pure STR**. Interruption content of expanded alleles is unknown.
- GenCC: Strong (Labcorp), AD. ClinGen: none. GeneReviews SCA12 (NBK1202) is retired and not in the GeneFoundry corpus. The seed link NBK535148 is a generic table, not an SCA12 chapter.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:9305 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000394411.9 / NM_181675.4 | hgnc_get_gene_cross_references |
| Region / strand | 5' UTR (seed); intronic on NM_181674.3 (ClinVar c.75-562); minus | seed; ClinVar VCV003056407 |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr5:146258290-146258322 | G(CTG)10C | override → 146258291-146258321 (= STRipy) |
| hg38 | chr5:146878727-146878759 | G(CTG)10C | override → 146878728-146878758 (= STRipy) |
| T2T | chr5:147414733-147414780 | G(CTG)15C | override → 147414734-147414779 |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0011439 / ORPHA:98762 / 604326 | GeneFoundry mondo/orphanet; seed |
| Inheritance / mechanism | AD; polyAla/RAN GoF theorized | seed |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | Strong (Labcorp), Moderate (Ambry), Supportive (Orphanet); plus NDD Moderate (PanelApp AU) | gencc_get_genes_curations |
| HPO | 40 annotations | hpo_get_phenotypes_for_gene |
| PanelApp | 13 panels, max green | panelapp_get_panels_for_genes |
| GeneReviews | NBK1138 overview table only (action tremor, AD, rare) | genereviews_search_passages NBK1138:0008 |

## Ranges (CAG units)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive (PMID 37906407) | 6-32 | 40-49 | 51-78 |
| STRipy | 6-32 | 33-50 | ≥51 |
| PubTator PMID 42551077 (Ahmad 2026) | | | ≥43 |
| ClinVar | AGC[9] VCV003056407, AGC[14] VCV003910485, both Benign | | |
| **Chosen** | 6-32 | 40-49 (33-39 unclassified) | 51-78 |

## Motifs
CAG (gene orientation), pure in all references. No interruption data.

## Assays and callers
Flanking PCR fragment analysis, RP-PCR, Southern blot for large alleles (seed `detection`). Callers: ExpansionHunter, TRGT, LongTR (inferred).

## Modelling class
**pure_str**: one self-transitioning CAG state, reported on the minus strand.

## Gaps
- No accessible GeneReviews chapter.
- The 33-39 band has no label.
- Interruptions in expanded alleles are not studied in my sources.

## Unverified
- The primary ranges in Holmes 1999 (PMID 10581021) were not read.
