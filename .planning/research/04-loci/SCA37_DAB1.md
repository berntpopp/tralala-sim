# SCA37_DAB1 (spinocerebellar ataxia type 37)

**Summary**
- DAB1 (HGNC:2661), minus strand, intron 1. The ATTTT STR sits inside an intronic Alu, where it acts as an enhancer (PMID 41871099). This is an **insertion / motif-replacement locus**.
- The reference is (ATTTT)~15 in hg19 and hg38 ((AAAAT)15AAA on +) and (ATTTT)~7 on CHM13. No build has ATTTC, so all are normal. The seed intervals are kept.
- Interval differences: ClinVar's hg19 interval is 4 bp longer (it includes a truncated TAAA unit), and STRipy ends 3 bp earlier.
- Pathogenic structure: (ATTTT)60-79 (ATTTC)31-75 (ATTTT)58-90 (ClinVar VCV000430691). GeneReviews requires ATTTC 31-75 flanked by ATTTT >31 on both sides. The STRchive note says ≥58.
- A 2026 case had only 10 ATTTT upstream and 97 ATTTC (PMID 41870659), so I apply no hard flank rule.
- Normal alleles: ATTTT 7-400 with no ATTTC (93% have ≤30). Units are counted as ATTTC within the insertion.
- Model: **motif_replacement**. The grammar is prefix ATTTT, optional ATTTC insertion, suffix ATTTT.
- GenCC: Strong (PanelApp AU), AD. ClinGen: none. The seed locus_structure "AAAAT ×7" matches CHM13, not GRCh38 (15).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:2661 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | ENST00000371236.7 / NM_001365792.1 | hgnc_get_gene_cross_references |
| Region / strand | Intron 1 (most isoforms), minus; inside an Alu | seed; PubTator 41871099 |

## Coordinates (0-based half-open)
| Build | Seed | UCSC | Result |
|---|---|---|---|
| hg19 | chr1:57832715-57832793 | (AAAAT)15AAA, then TAAA | confirm; ClinVar g.57832716_57832797 (1-based) is 4 bp longer; STRipy ends at 57832790 |
| hg38 | chr1:57367043-57367121 | same | confirm |
| T2T | chr1:57245935-57245973 | (AAAAT)7AAA | confirm |

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO / Orphanet / OMIM | MONDO:0014410 / ORPHA:363710 / 615945 | GeneFoundry; seed |
| Mechanism | GoF; enhancer hyperactivation (2026) | seed; PubTator 41871099 |
| ClinGen | none | clingen_get_gene_validity |
| GenCC | Strong (PanelApp AU), Supportive (Orphanet), Limited (Labcorp) | gencc_get_genes_curations |
| HPO | 30 annotations | hpo_get_phenotypes_for_gene |
| PanelApp | 9 panels, gene-level max red | panelapp_get_panels_for_genes |

## Ranges (ATTTC units)
| Source | Normal | Pathogenic | Flank rule |
|---|---|---|---|
| STRchive | 0-30 | 31-75 | ≥58 ATTTT each side |
| GeneReviews NBK541729:0003 | ATTTT 7-400, no ATTTC | ATTTC 31-75, uninterrupted, no incomplete penetrance | ATTTT >31 each side |
| STRipy | 0-30 | ≥31 | |
| ClinVar VCV000430691 | | (ATTTT)60-79(ATTTC)31-75(ATTTT)58-90 | |
| Faust 2026 (PubTator 41870659) | | 97 ATTTC | 10 upstream, 141 downstream |
| **Chosen** | 0 | 31-75 | sample flanks from ClinVar ranges; allow a short 5' flank |

## Assays and callers
Long-range PCR with Sanger (NBK541729:0005) and nanopore. Short reads, exome and RP-PCR are unreliable (seed). Callers: TRGT, LongTR (inferred).

## Modelling class
**motif_replacement**. Classes: normal (ATTTT only) and insertion (ATTTT/ATTTC/ATTTT). Engine needs: insertion segment grammar, allele motif class, paternal instability.

## Gaps
- No population frequencies for long ATTTT-only alleles.

## Unverified
- The Faust 2026 counts come from the PubTator highlight only.
