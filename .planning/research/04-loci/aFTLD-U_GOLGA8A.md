# aFTLD-U_GOLGA8A: GOLGA8A intronic CT-rich expansion (aFTLD-U risk)

Summary (<=10 lines):
- GOLGA8A (15q14, HGNC:31972), minus strand, intronic. Published 2026 (PMID 41820575). Long CT-dimer expansions (reference orientation) are a major risk factor for aFTLD-U: present in about 60% of cases, GWAS odds ratio 26.7. The functional effect is unknown.
- The reference is **not the pathogenic motif**: (TTTC)6 + TT in all builds (26 bp), at the 3' (A-rich) tail of an **AluY** (minus strand).
- **Segmental duplication:** the locus lies in a 98.9% identical SD with **GOLGA8B** (hg38 chr15:34525013-34583697). The paralog carries an identical (TTTC)6.5 with identical 20-bp flanks at hg38 chr15:34565656-34565682 (inferred by flank match). Short reads will mismap.
- Alleles vary in motif and length: CT (risk, >190 dimers / >450 bp, >80% CT), CCTT and CCCTCT expansions (seen in unaffected people), CCCCT (one case). The seed ranges are risk thresholds: pathogenic 190-600 CT units.
- Association type **Risk**, STRchive evidence **Provisional**. No criTRia, ClinGen, GenCC, MONDO, HPO, PanelApp, STRipy or ClinVar entry.
- Class: **motif_replacement** (an allele-level motif class with variable length). Engine needs: paralog-aware mappability, somatic mosaicism. No methylation is reported.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | GOLGA8A, HGNC:31972, 15q14 | GeneFoundry hgnc_resolve_symbol |
| MANE Select | NM_181077.5 / ENST00000359187.5 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | A7E2F4 / 616180 | same; seed |
| Region / strand | Intron (abstract); seed `location_in_gene` empty / - | PMID 41820575; seed. The repeat lies within NM_181077.5 tx 34379067-34437808 (UCSC ncbiRefSeqSelect) |

## Coordinates (0-based half-open)
| Build | STRchive | Reference content | Verification |
|---|---|---|---|
| hg19 | chr15:34711626-34711652 | TT + (CTTT)6 = (TTTC)6+TT | UCSC hg19 |
| hg38 | chr15:34419425-34419451 | same | UCSC hg38; page https://strchive.org/loci/aftld-u_golga8a/ shows chr15:34419426-34419451 (1-based) |
| T2T | chr15:32225152-32225178 | same | UCSC hs1 |
| Paralog (GOLGA8B) hg38 | - | identical 26 bp + identical flanks: chr15:34565656-34565682 | UCSC hg38 sequence search within the SD partner (this work) |

The right flank continues as `TTTTTCTGAGACGGAG` (the Alu tail and Alu body). The T-rich tract extends 5 bp beyond STRchive's end, which is a soft boundary.

| Context | Value | Source |
|---|---|---|
| SD hg38 | chr15:34378801-34437851 <-> chr15:34525013-34583697, fracMatch 0.9893; also a 1-kb SD with chr17:1230762 (0.945) | UCSC genomicSuperDups |
| SD hg19 | chr15:34671002-34730052 <-> chr15:34817214-34875898, 0.9893 | UCSC genomicSuperDups |
| SD T2T | chr15:32184534-32243573 <-> chr15:32330706-32389418, 0.988 | UCSC hs1 sedefSegDups |
| Repeat element | AluY, minus strand, hg38 34419424-34419510 | UCSC rmsk |

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | atypical FTLD with ubiquitinated (FET) inclusions | seed; PMID 41820575 |
| MONDO / Orphanet | none found | GeneFoundry mondo_resolve_disease and orphanet_resolve_disease: not_found |
| Inheritance | none (risk locus; sporadic young-onset) | seed `association_type` Risk |
| Mechanism | Unknown | seed |
| ClinGen / GenCC / HPO / PanelApp | none / unresolved / 0 / not found | GeneFoundry |
| criTRia | **none**; STRchive evidence Provisional | seed |
| Key paper | De Coster W et al. Nat Genet 2026;58:726-736, PMID 41820575, doi:10.1038/s41588-026-02537-7 | GeneFoundry pubtator_search_literature |

## Ranges (unit = CT dimer, reference orientation)
| Source | Normal | Pathogenic / risk |
|---|---|---|
| STRchive | - (benign_min/max null) | 190-600 CT units; risk alleles typically >450 bp and >80% CT |
| Reference | (TTTC)6.5, 26 bp, motif TTTC | - |
| **Chosen** | the reference TTTC allele as normal; CCTT and CCCTCT expansions as "benign expanded" | CT >=190 dimers = risk (incomplete penetrance) |

## Motifs and interruptions
| Class | Reference orientation | Gene orientation | Role | Source |
|---|---|---|---|---|
| Reference | TTTC | GAAA | reference | seed; UCSC |
| Risk | CT | AG | pathogenic_repeat | seed |
| Benign | CCTT, CCCTCT | AAGG, AGAGGG | benign expansions | seed |
| Unknown | CCCCT | AGGGG | one case | seed |

## Assays and callers
Long-read genome sequencing (1,715 individuals) found the expansion. The GWAS lead SNP is rs549846383 (PMID 41820575). Short reads are confounded by the GOLGA8B paralog and the Alu tail (inferred).

## Modelling class
**motif_replacement**: the allele chooses a motif class (TTTC ref / CT / CCTT / CCCTCT / CCCCT) and then a length. Mixed-motif alleles ("% CT content") suggest a Markov model over several states (inferred). Engine features: `paralog_mappability` (GOLGA8B), `mosaicism` (seed tag somatic_instability). No methylation.

## Gaps
- Benign length distributions for each motif class are not in the seed.
- The structure inside risk alleles (pure CT or interspersed) is not described in the abstract.

## Unverified
- The paralog repeat coordinates (34565656-34565682) come from my exact flank match, not from a liftover tool.
- Whether GOLGA8B also carries polymorphic expansions (this matters for false positives).
