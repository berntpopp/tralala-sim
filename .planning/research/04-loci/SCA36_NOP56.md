# SCA36_NOP56 (spinocerebellar ataxia type 36)

**Summary**
- NOP56 (HGNC:15911), + strand, intron 1. The repeat is the GC-rich hexanucleotide GGCCTG, followed immediately by a (CGCCTG)n tract.
- hg38 has (GGCCTG)4 + (CGCCTG)3. CHM13 has (GGCCTG)6 (preceded by an imperfect AGCCTG) + (CGCCTG)2. All are normal (3-14).
- The seed hg19/hg38 start includes an extra G. I trimmed it, which matches STRipy. The CHM13 start includes 5 bp of an imperfect unit, also trimmed.
- The seed ref_copies of 7.2 equals 43 bp / 6, i.e. GGCCTG ×4 + CGCCTG ×3 (inferred). The interval itself holds 4.
- Ranges (STRchive = STRipy): normal 3-14, intermediate 15-649 (significance unknown), pathogenic 650-2500.
- Model: **interrupted STR** with a fixed CGCCTG suffix segment. Interruptions seen in expansions: GGCTG, GGCCCTG, GGCCG, GGCCTTG.
- GenCC: Definitive (Ambry), AD. ClinGen: none. GeneReviews SCA36 (NBK231880) is retired and not in the corpus.

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:15911 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000329276.10 / NM_006392.4 | hgnc_get_gene_cross_references |
| Region / strand | Intron 1, + | seed |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr20:2633378-2633403 | G(GGCCTG)4 \| (CGCCTG)3 | override → 2633379-2633403 (= STRipy) |
| hg38 | chr20:2652732-2652757 | same | override → 2652733-2652757 (= STRipy) |
| T2T | chr20:2683189-2683230 | GCCTG(GGCCTG)6 \| (CGCCTG)2 | override → 2683194-2683230 |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0013594 / ORPHA:276198 / 614153 | GeneFoundry; seed |
| Mechanism | RNA foci sequestering SRSF2; RAN translation | seed |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | Definitive (Ambry), Strong (Labcorp), Supportive (Orphanet) | gencc_get_genes_curations |
| HPO | 53 annotations, e.g. hearing impairment 31/42 | hpo_get_phenotypes_for_gene |
| PanelApp | 8 panels, gene-level max red | panelapp_get_panels_for_genes |
| ClinVar | VCV000031106 NM_006392.4:c.3+71_3GGCCTG[16_?] (title as returned), Pathogenic | E-utilities esummary |

## Ranges (GGCCTG units)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive (PMID 25101480) | 3-14 | 15-649 | 650-2500 |
| STRipy | 3-14 | 15-649 | ≥650 |
| Erdmann 2025 (PubTator 40898875) | | | >650 RU diagnostic |
| **Chosen** | 3-14 | 15-649 | 650-2500 |

## Motifs
GGCCTG body (pathogenic motif CCTGGG is a rotation). Fixed CGCCTG suffix (hg38 3 units, CHM13 2). Interruptions GGCTG, GGCCCTG, GGCCG, GGCCTTG (PMID 37051597).

## Assays and callers
RP-PCR fragment analysis, Southern blot, long reads (seed). The locus is GC-rich and PCR-refractory. Callers: TRGT, LongTR, ExpansionHunter (inferred).

## Modelling class
**interrupted_str**: a GGCCTG body with rare interruption states plus a CGCCTG suffix segment. Engine needs: segment grammar, somatic instability, GC bias in the amplicon model.

## Gaps
- No accessible GeneReviews chapter.
- Interruption frequencies are not quantified.

## Unverified
- Whether published normal counts (3-14) include CGCCTG units.
- The odd ClinVar title "[16_?]".
