# CPUM_TYMS: TYMS intron-3 GATGGT hexamer (congenital progressive universal melanosis)

**Summary**
- TYMS (HGNC:12441), minus strand, intron 3. MANE Select ENST00000323274.15 / NM_001071.4.
- **STRchive classifies this locus as "Limited"** (criTRia score 1.5). It rests on one Thai family: monozygotic twins whose parents are heterozygous carriers (PMID 40589716). No change in expression was observed, and it is unclear whether CPUM is a distinct disease.
- No other source corroborates it:
  - ClinGen: none.
  - GenCC: TYMS not found.
  - STRipy: not listed ("Invalid locus").
  - MONDO and Orphanet: no CPUM term; fuzzy matches to familial progressive hyperpigmentation were rejected.
- The reference holds a 741-bp heterogeneous hexamer array (identical in hg19 and hg38; 670 bp in T2T).
  - Its units are GATGGT (83) and GATGGA (36), plus rare GATGGG units and single-nucleotide phase shifts. That is about 123 hexamer-equivalents, within the STRchive benign range of 42-172.
  - In effect it is a two-state Markov STR. Empirical transitions are given in the overlay.
- Pathogenic range 210-259 (units presumably hexamers). Inheritance AR.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:12441, thymidylate synthetase, 18p11.32 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000323274.15 / NM_001071.4 | hgnc_get_gene |
| Region / strand | Intron 3, minus. Reference GATGGT; gene ACCATC | seed |

## Coordinates (0-based half-open)
| Build | STRchive | Length | Hexamer-equivalents | Normal? |
|---|---|---|---|---|
| hg19 | chr18:666891-667632 | 741 bp | 123.5 | yes (benign 42-172) |
| hg38 | chr18:666891-667632 | 741 bp, sequence identical to hg19 | 123.5 | yes |
| T2T | chr18:821235-821905 | 670 bp | 111.7 | yes |

- Verified via the UCSC API with ±40 bp.
- Flanks: left `...AAAGTTCGGGA`, right `TGCCTAACATCAGG...`. The edges align to the array, with no boundary errors.
- Greedy tokenisation of hg38 gives 83 GATGGT, 36 GATGGA, 2 GATGGG, 1 GATG and 11 single nucleotides.

## Disease
| Field | Value | Source |
|---|---|---|
| STRchive evidence | **Limited** | seed; https://strchive.org/loci/CPUM_TYMS/ |
| MONDO / Orphanet / OMIM | None. Fuzzy hits MONDO:0007771 and ORPHA:79146 are a different entity | mondo_resolve_disease; orphanet_resolve_disease |
| Inheritance | AR (both parents carriers) | seed |
| ClinGen / GenCC | none / gene not found | clingen_get_gene_validity; gencc_get_genes_curations |
| HPO | TYMS terms come from ORPHA:1775 / OMIM:620040, not CPUM | hpo_get_phenotypes_for_gene |
| PanelApp | 2 panels, max amber (not CPUM) | panelapp_get_panels_for_genes |
| Key paper | Kanchanasutthiyakorn 2025, PMID 40589716 (the only paper) | pubtator_search_literature |

## Ranges (units assumed = hexamer copies)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 42-172 | none | 210-259 |
| STRipy / GeneReviews | absent | | |
| **Chosen** | 42-172 | none (173-209 unlabelled) | 210-259, labelled "limited evidence" |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Alphabet | GATGGT, GATGGA, GATGGG; rare GATG and 1-nt phase shifts | UCSC hg38/hs1 tokenisation (this work) |
| Transitions (hg38) | GATGGT goes to GATGGT 0.634 or GATGGA 0.341. GATGGA goes to GATGGT 0.778 or GATGGA 0.194 | this work. Single haplotype: `ponytail:` replace with population estimates |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | As in PMID 40589716 (methods not read) | pubtator |
| Callers | The array (~0.7-1.5 kb) is longer than short reads, so only long-read callers (TRGT/Straglr/LongTR/vamos) can size it | inferred |

## Modelling
| Class | Engine features |
|---|---|
| interrupted_str (two-state Markov GATGGT/GATGGA, with phase-shift fragments) | Markov transitions; biallelic preset; "limited evidence" label set |

## Gaps
- No catalogue outside STRchive has this locus.
- The range units are not labelled on the STRchive page, where the values render run-together.
- No population distribution was found.
- ClinVar search timed out.

## Unverified
- The range units, assumed to be hexamer copies.
- How STRchive counts copies. The seed `ref_copies` is null.
