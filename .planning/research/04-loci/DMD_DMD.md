# DMD_DMD: DMD intron-62 TTC/GAA repeat (refuted Duchenne association)

**Summary**
- DMD (HGNC:2928), minus strand, intron 62. MANE Select ENST00000357033.9 / NM_004006.3.
- **STRchive classifies this locus as "Refuted".** The `evidence` field and the criTRia curation (score 0) both say so, and the locus page agrees.
  - The association rests on one Greek family (PMID 27417533).
  - The proposed pathogenic genotype is found in 4.7% of gnomAD males and 0.09% of females, far above the prevalence of Duchenne muscular dystrophy (seed notes.details).
- The gene-level ClinGen and GenCC "Definitive" ratings for DMD come from coding variants, not this repeat.
- The STRchive intervals are exact. hg19/hg38 are (TTC)16 and T2T is (TTC)22; both fall in the "benign" 16-33 band.
- Model as a pure STR on chrX (hemizygous in males). By default emit no pathogenic labels; this locus is a negative control.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:2928, dystrophin, Xp21.2-p21.1 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000357033.9 / NM_004006.3 | hgnc_get_gene |
| Region / strand | Intron 62, minus. Gene motif AAG/GAA; reference TTC | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | Sequence | Copies | "Normal"? |
|---|---|---|---|---|
| hg19 | chrX:31302674-31302722 | (TTC)16, then T8 | 16 | yes |
| hg38 | chrX:31284557-31284605 | same | 16 | yes |
| T2T | chrX:30882677-30882743 | (TTC)22 | 22 | yes |

Verified via the UCSC API with ±40 bp. STRipy coordinates are the same. There are no boundary errors.

## Disease
| Field | Value | Source |
|---|---|---|
| STRchive evidence | **Refuted** (criTRia total 0) | seed disease.evidence; https://strchive.org/loci/DMD_DMD/ |
| MONDO | MONDO:0010679 | mondo_resolve_disease OMIM:310200 |
| Orphanet | ORPHA:98896 | orphanet_resolve_disease |
| Inheritance | XR | seed |
| ClinGen | Gene-level: Definitive (XL), MONDO:0016106, 2024-11-14. Not the repeat | clingen_get_gene_validity |
| GenCC | Gene-level: DMD Definitive (5 submitters). Not the repeat | gencc_get_genes_curations |
| HPO | hypotonia, mild ID, delayed speech (113 total; gene-level) | hpo_get_phenotypes_for_gene |
| PanelApp | 33 panels, max green (gene-level) | panelapp_get_panels_for_genes |
| Literature | PubTator found no specific refutation paper. STRchive cites PMID 40140942 | pubtator_search_literature; seed |

## Ranges (units = TTC/GAA copies; all from one family)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 16-33 | none | 59-82 (refuted) |
| STRipy | 11-33 | none | >=59 |
| **Chosen** | 16-33 (seed). Labels are flagged "refuted"; do not call >=59 pathogenic by default | | |

## Motifs and interruptions
Unit TTC (reference) / GAA (gene; STRchive writes AAG). The tract is pure in all builds and has a T8 flank.

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | None clinically validated | seed |
| Callers | Short read: ExpansionHunter/GangSTR. Long read: TRGT/Straglr/LongTR. Useful as a chrX benign-polymorphism control | inferred |

## Modelling
| Class | Engine features |
|---|---|
| pure_str | sex-dependent copy number (X-linked); "refuted" label set |

## Gaps
- The gnomAD length distribution was not retrieved.
- STRchive links GeneReviews NBK535148, which is not the DMD chapter (that is NBK1119) and is not in the GeneFoundry corpus.
- ClinVar search timed out.

## Unverified
- The content of PMID 40140942. I saw it only through STRchive's notes.
