# XDP_TAF1: TAF1 SVA insertion with hexamer (X-linked dystonia-parkinsonism)

**Summary**
- TAF1 (HGNC:11535), plus strand, Xq13.1. MANE Select ENST00000423759.6 / NM_004606.5.
- The pathogenic allele is a ~2.6 kb SVA retrotransposon inserted antisense in intron 32. Inside it, a hexamer domain, (CCCTCT)n in SVA orientation (= (AGAGGG)n in TAF1 sense), varies from 35 to 52 copies and inversely predicts age at onset (GeneReviews NBK1489:0044).
- **The SVA is absent from hg19, hg38 and T2T-CHM13.** The STRchive interval is a 77-bp GA-rich degenerate microsatellite in intron 32 with only 3 exact AGAGGG units. I verified that it lies in MANE intron 32 (Ensembl). I did not verify whether it is the insertion site. So the reference "repeat" is not the pathogenic tract.
- In tralala this is a composite insertion allele. Allele classes: reference-like, or SVA (fixed and VNTR templates plus a nested hexamer repeat). It needs non-reference template sequence, X-linked hemizygosity and somatic instability (MSH3 modifier).
- There is no benign range: non-carriers have no SVA. The pathogenic range is 35-52 (STRchive = GeneReviews).
- The locus is not in STRipy and has no ClinGen curation. GenCC rates XDP "Strong".

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:11535, TATA-box binding protein associated factor 1. Previous symbol DYT3 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000423759.6 / NM_004606.5 (38 exons) | hgnc_get_gene; Ensembl REST lookup |
| Region / strand | Intron 32. hg38 exon 32 ends at 71424238 and exon 33 starts at 71454170 (1-based). The SVA is antisense to TAF1 | Ensembl REST; seed; GeneReviews |

## Coordinates (0-based half-open)
| Build | STRchive | Reference content | AGAGGG copies | SVA in reference? |
|---|---|---|---|---|
| hg19 | chrX:70672904-70672981 | `G (AGAGGG)2 AGACCG TGGGGA GACGGG AGAGAG AGAGGG AGAGGA (GGGAGA)4 GGAG` | 3 exact (seed ref_copies 4) | no |
| hg38 | chrX:71453054-71453131 | identical | 3 | no |
| T2T | chrX:69887153-69887230 | identical | 3 | no |

- Verified via the UCSC API with ±40 bp.
- STRchive locus page v2.28.0 matches the seed. The page does not say how its coordinates relate to the SVA.
- Overlay: coordinates are confirmed as a reference anchor, and the hexamer is modelled inside the inserted allele.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | MONDO:0010747 | mondo_resolve_disease OMIM:314250 |
| Orphanet | ORPHA:53351 | orphanet_resolve_disease |
| Inheritance | XR; about 99% of patients are male; female carriers are mostly asymptomatic (skewed XCI or homozygosity when affected) | seed; GeneReviews NBK1489:0044 |
| Mechanism | Intron-32 retention and altered splicing; reduced TAF1 | seed mechanism_detail |
| ClinGen | No TAF1 curation (not_found) | clingen_get_gene_validity |
| GenCC | XDP Strong (5 submitters); MRXS33 Definitive (coding variants, not this locus) | gencc_get_genes_curations |
| HPO | Gene-level terms come from MRXS33 (OMIM:300966), not XDP | hpo_get_phenotypes_for_gene |
| PanelApp | 15 panels, max green | panelapp_get_panels_for_genes |
| Key papers | MSH3 modifies somatic hexamer instability, PMID 41443196; hexamer length vs onset, Bragg 2017, PMID 29229810 | pubtator_search_literature; seed |

## Ranges (units = hexamer copies inside the SVA)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | none | none | 35-52 |
| GeneReviews NBK1489:0044 | none | none | 35-52 (CCCTCT)n |
| STRipy | not in STRipy (API "Invalid locus") | | |
| **Chosen** | No SVA = normal | none | Any SVA allele; hexamer 35-52 drives onset |

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Hexamer | CCCTCT (SVA orientation) = AGAGGG (TAF1 sense) | GeneReviews; seed |
| SVA structure | hexamer, Alu-like, VNTR, SINE-R, poly-A (canonical SVA order; not verified for the XDP element) | inferred |

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | PCR for SVA presence and haplotype; hexamer sizing by PCR; long-read across the insertion | GeneReviews NBK1489:0002; inferred |
| Callers | Short read: MEI callers detect the SVA, not the hexamer length. Long read: TRGT or similar only with an SVA-containing contig catalogue | inferred |

## Modelling
| Class | Engine features |
|---|---|
| complex: a composite insertion allele (allele class "SVA" = template segments + nested hexamer repeat) | insertion allele with non-reference template; nested repeat; X-linked copy number (males 1); XCI skew for females; somatic mosaicism |

## Gaps
- The XDP SVA consensus sequence, exact breakpoint and target-site duplication were not retrieved. The PMC article (PMC5754783) was blocked by a captcha.
- There is no benign hexamer distribution, since non-XDP SVAs elsewhere are irrelevant.
- No ClinGen curation; not in STRipy; ClinVar search timed out.

## Unverified
- That the insertion point lies at, or in, the STRchive interval. Only the intron-32 placement was verified.
- The internal segment order of the XDP SVA.
