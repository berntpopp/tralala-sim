# DM2_CNBP: CNBP (TG)n(TCTG)n(CCTG)n (myotonic dystrophy type 2)

**Summary**
- CNBP (HGNC:13164), minus strand, intron 1. MANE Select ENST00000422453.7 / NM_003418.5.
- This is a complex multi-tract locus. In gene orientation it reads 5' (TG)n (TCTG)n (CCTG)n [(TCTG')n] 3'.
  - The (TCTG')n block exists only on about 84% of expanded alleles.
  - On the reference strand the tracts appear reversed, as (CAGG)..(CAGA)n(CA)n.
- The STRchive interval covers only the CCTG tract.
  - hg38 and hg19 are exact. In gene orientation they read `(CCTG)8 GCTG CCTG TCTG CCTG TCTG (CCTG)7`, which is 17 CCTG units with 3 interruptions. This allele is normal.
  - The T2T end is 1 bp short. The correct T2T interval is 131917482-131917558, reading `(CCTG)6 GCTG CCTG TCTG (CCTG)9`, which is normal.
- Ranges: STRchive gives 11-26 / 27-74 / 75-11,000. GeneReviews adds an interruption-dependent rule: <=30 uninterrupted or 11-26 interrupted is normal. I chose the STRchive values and evaluate the GeneReviews rule per allele.
- Engine needs:
  - a 4-segment grammar with independent lengths;
  - a conditional (TCTG')n segment;
  - interruptions that depend on length;
  - extreme somatic mosaicism;
  - alleles up to 44 kb.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:13164, CCHC-type zinc finger nucleic acid binding protein, 3q21.3. Previous symbols DM2, ZNF9 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000422453.7 / NM_003418.5 | hgnc_get_gene |
| Region / strand | Intron 1, minus | seed |

## Coordinates (0-based half-open)
| Build | STRchive (CCTG tract) | Chosen | TCTG tract | TG tract | CCTG copies (+interr.) | Normal? |
|---|---|---|---|---|---|---|
| hg19 | chr3:128891419-128891499 | confirm | 128891499-128891539 (10) | 128891539-128891575 (18) | 17 (+3) | yes |
| hg38 | chr3:129172576-129172656 | confirm | 129172656-129172696 (10) | 129172696-129172732 (18) | 17 (+3) | yes |
| T2T | chr3:131917482-131917557 | **131917482-131917558** (+1 bp end) | 131917558-131917586 (7) | 131917586-131917628 (21) | 16 (+2) | yes |

- Sequence verified via UCSC, extended 250 bp to the right of each interval (reference orientation).
  - hg38: `(CAGG)7 CAGA CAGG CAGA CAGG CAGC (CAGG)8 | (CAGA)10 (CA)18`
  - T2T: `(CAGG)9 CAGA CAGG CAGC (CAGG)6 | (CAGA)7 (CA)21`
- STRchive `locus_structure` lists CAGA 10 and CA 19. My count of CA was 18.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0011266 | mondo_resolve_disease OMIM:602668 |
| Orphanet | ORPHA:606 proximal myotonic myopathy | orphanet_resolve_disease |
| Inheritance | AD; age-dependent penetrance approaching 100% | seed; GeneReviews |
| Mechanism | RNA GoF, aberrant splicing, RAN translation | seed |
| ClinGen | No CNBP curation (not_found) | clingen_get_gene_validity |
| GenCC | Definitive, 3 submitters | gencc_get_genes_curations |
| HPO | male hypogonadism, cataract, sensorineural hearing impairment (59 total) | hpo_get_phenotypes_for_gene |
| PanelApp | 8 panels, max **red** (gene entity; any STR entity not checked) | panelapp_get_panels_for_genes |
| Key papers | Updated repeat structure (TCTG'), Wendlandt 2025, PMID 39703464; Cas9-nanopore full-length alleles, Alfano 2022, PMID 36018009 | pubtator_search_literature |

## Ranges (units = CCTG copies; labs often report total bp)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 11-26 | 27-74 | 75-11,000 |
| STRipy | 0-26 | 27-74 | >=75 |
| GeneReviews NBK1466:0003 (2025) | <=30 uninterrupted; 11-26 with GCTC/TCTG interruptions | 27-29 VUS; ~30-54 premutation; ~55-74 VUS | ~75-11,000 |
| **Chosen** | 11-26 | 27-74, with GeneReviews sub-bands as labels | >=75 |

The stability boundary is about 30 uninterrupted CCTG (GeneReviews).

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Tracts | TG, TCTG, CCTG, optional TCTG' | GeneReviews NBK1466:0003; seed locus_structure |
| CCTG interruptions | GCTG, TCTG, GGCT | seed notes.details (PMID 35245110) |
| Position rule | Normal alleles carry 1-3 interruptions in the 5' half of the CCTG tract (gene orientation), as seen in hg38 and T2T. Expanded alleles are uninterrupted | inferred from reference; GeneReviews |
| Unknown motif | ACAG ref / CTGT gene (seed `unknown_motif`) | seed |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | Routine PCR (normal alleles only); Southern blot (~80%); bidirectional RP-PCR (unidirectional misses TCTG' alleles); OGM (size only); long-read | GeneReviews NBK1466:0005 |
| Callers | Short read: ExpansionHunter/GangSTR. Long read: TRGT/Straglr/LongTR. Unit reporting varies (CCTG count vs total bp) | inferred; GeneReviews NBK1466:0003 |

## Modelling
| Class | Engine features |
|---|---|
| complex (4 adjacent tracts) | segment grammar with independent lengths; conditional segment present only on expansions; interruption state conditional on length; extreme somatic mosaicism; alleles up to 11,000 CCTG (~44 kb) |

## Gaps
- No joint TG/TCTG/CCTG length distribution was found.
- No TCTG' length distribution was found.
- There is no ClinGen curation.
- ClinVar search timed out.

## Unverified
- The counting convention. I count CCTG units only, excluding interruptions. STRchive `ref_copies` 20.8 is the interval length divided by 4.
