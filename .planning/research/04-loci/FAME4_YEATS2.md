# FAME4_YEATS2 locus research

**Summary**
- YEATS2 (HGNC:25489), + strand; MANE ENST00000305135 / NM_018023.5. Location: Intron 1/30 of MANE (hg38 chr3:183697994-183715143).
- Reference tract (39 bp, identical in all 3 builds), gene orientation: `same (plus strand)`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 4 (FAME4); MONDO:0014055; inheritance AD. criTRia Limited (criTRia, 2025-08-18); ClinGen: No ClinGen validity record.
- Grammar: pathogenic: (TTTTA)exp (TTTCA)~1000 (single Thai family, SMRT; PMID:31539032); order assumed by analogy (inferred).
- Range choice: Motif-gated (TTTCA presence). 1000 is a single-family point estimate, used as sampling centre only.
- Model: motif_replacement. Two ordered segments; simplest member of the family.
- Main gaps: Segment order and TTTTA size in the pathogenic allele; Lower pathogenic bound.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | YEATS2 | GeneFoundry hgnc_resolve_symbol (HGNC:25489) |
| OMIM gene | 613373 | seed `identity.omim_gene` |
| MANE Select | ENST00000305135 / NM_018023.5 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | + | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Intron 1/30 of MANE (hg38 chr3:183697994-183715143) | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = confirmed |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr3:183429975-183430014 (39 bp) | 7 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr3;start=183429975;end=183430014) sequence matches; boundaries within one unit | chr3:183429975-183430010 |
| hg38 | chr3:183712187-183712226 (39 bp) | 7 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr3;start=183712187;end=183712226) sequence matches; boundaries within one unit | chr3:183712187-183712222 |
| t2t | chr3:186521667-186521706 (39 bp) | 7 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr3;start=186521667;end=186521706) sequence matches; boundaries within one unit | - |

- Reference orientation: `(TTTTA)7 TTTT`
- Gene orientation: `same (plus strand)`
- Interruptions in reference: none (pure).
- Flanks/boundaries: Right flank `TTGAGACAGAGTCTCACCCTGTCTCCCAGGCTGGAGTGCA` is Alu (reverse); poly(T) runs 2 bp past the interval end (TTTT|TT). Left flank has isolated ATTTT / TATTT copies 6-20 bp upstream. STRipy end is 4 bp shorter (whole units).
- STRchive locus page (strchive.org/loci/FAME4_YEATS2/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 4 (FAME4) | seed `disease.disease` |
| MONDO | MONDO:0014055 | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | 615127 | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | RNA toxicity hypothesised (PMID:31539032) | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Limited (PanelApp Australia) for MONDO:0014055; Supportive (Orphanet) for BAFME | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Limited (criTRia, 2025-08-18) | seed `critria_curation` |
| PanelApp | PanelApp AU Mendeliome / Genetic Epilepsy red | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 20 HPO annotations (OMIM:615127) | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | Thai (PMID:31539032) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 1000-1000 (TTTCA insertion, one family) | PMID:31539032 |
| STRipy | normal 0-0, pathogenic >=1000 | api.stripy.org/locus/YEATS2 |
| Yeetong 2019 | TTTCA absent in 1116 Thai controls; TTTTA expansions in 4 | PMID:31539032 |

STRipy (cross-check only): Nested, motif TTTCA, normal 0-0, pathogenic >=1000.

**Choice:** Motif-gated (TTTCA presence). 1000 is a single-family point estimate, used as sampling centre only.

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference = gene orientation.): `TTTTA`, `TTTCA`.

| Role | Motif | Source |
|---|---|---|
| benign | TTTTA | seed `motifs.*`; PMIDs below |
| pathogenic | TTTCA | seed `motifs.*`; PMIDs below |
| other | - | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: (TTTTA)7
2. benign: (TTTTA)exp without TTTCA in 4/1116 Thai controls (PMID:31539032)
3. pathogenic: (TTTTA)exp (TTTCA)~1000 (single Thai family, SMRT; PMID:31539032); order assumed by analogy (inferred)

Orientation: Plus-strand gene; order TTTTA then TTTCA assumed (abstract does not state order).

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| rp_pcr |  | PMID:31539032 |
| long_range_pcr |  | PMID:31539032 |
| smrt_sequencing |  | PMID:31539032 |
| long_read_adaptive_sampling |  | PMID:41874439 |
| caller: not specified in abstracts | not checked | - |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Two ordered segments; simplest member of the family. |
| Engine features | allele_class_level, ordered_segments, somatic_mosaicism (broad read-length spread, PMID:41874439) |
| Pathogenic rule | `{"segment": "TTTCA", "min_units": null, "min_units_note": "unknown; only ~1000 observed", "requires": "TTTTA segment expanded", "inheritance": "AD"}` |

## Gaps

- Segment order and TTTTA size in the pathogenic allele
- Lower pathogenic bound

## Unverified

- Order TTTTA->TTTCA (inferred by analogy)
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:31539032, PMID:41874439
