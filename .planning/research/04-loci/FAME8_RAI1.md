# FAME8_RAI1 locus research

**Summary**
- RAI1 (HGNC:9834), + strand; MANE ENST00000353383 / NM_030665.4. Location: Intron 4/5 of MANE (hg38 chr17:17803850-17809389).
- Reference tract (102 bp hg19/hg38, 92 bp T2T), gene orientation: `same (plus strand)`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 8 (BAFME8); none specific; parent MONDO:0000160 'epilepsy, familial adult myoclonic' (inferred); inheritance AD. criTRia Limited (criTRia, 2025-08-14); ClinGen: RAI1 ClinGen: Smith-Magenis syndrome Definitive (AD) only; no FAME8 record.
- Grammar: pathogenic: (TTTTA)278-773 (TTTCA)9-334 (8 affected with spanning reads; STRchive details, PMID:37994247).
- Range choice: Motif-gated: TTTCA >=9 (STRchive = STRipy). Seed pathogenic_min 9 / max 334 count TTTCA only; record the convention.
- Model: motif_replacement. Two ordered segments; the TTTTA segment inherits three reference truncated-unit interruptions whose positions differ between hg38 and T2T.
- Main gaps: No MONDO/OMIM disease ID; Control TTTTA length range (truncated in seed text).

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | RAI1 | GeneFoundry hgnc_resolve_symbol (HGNC:9834) |
| OMIM gene | 607642 | seed `identity.omim_gene` |
| MANE Select | ENST00000353383 / NM_030665.4 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | + | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Intron 4/5 of MANE (hg38 chr17:17803850-17809389) | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = confirmed |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr17:17711672-17711774 (102 bp) | 18 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr17;start=17711672;end=17711774) sequence matches; boundaries within one unit | chr17:17711673-17711771 |
| hg38 | chr17:17808358-17808460 (102 bp) | 18 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr17;start=17808358;end=17808460) sequence matches; boundaries within one unit | chr17:17808359-17808457 |
| t2t | chr17:17754961-17755053 (92 bp) | 16 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr17;start=17754961;end=17755053) sequence matches; boundaries within one unit | - |

- Reference orientation: `A (TTTTA)3 TA (TTTTA)2 TTA (TTTTA)5 TTA (TTTTA)8 TTT ; T2T: A (TTTTA)3 TA (TTTTA)2 TTA (TTTTA)6 TTA (TTTTA)5 TTT`
- Gene orientation: `same (plus strand)`
- Interruptions in reference: three truncated units (TA, TTA, TTA); the last TTA sits after block 5 in hg38 but after block 6 in T2T -> builds differ in interruption position, not just length.
- Flanks/boundaries: Left flank `...GTGGTTTATTTTTAA` holds ~2 more TTTTA-like units upstream (boundary soft ~11 bp). Right flank Alu-like `CATCTCAGACAGGGCCTGGCTGTGTTGCCCAGGCAGG` (inferred).
- STRchive locus page (strchive.org/loci/FAME8_RAI1/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 8 (BAFME8) | seed `disease.disease` |
| MONDO | none specific; parent MONDO:0000160 'epilepsy, familial adult myoclonic' (inferred) | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | none in seed or STRipy | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | Unknown; RAI1 leukocyte RNA unchanged; not haploinsufficiency (PMID:37994247) | seed `mechanism_detail`; abstracts |
| ClinGen | RAI1 ClinGen: Smith-Magenis syndrome Definitive (AD) only; no FAME8 record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | SMS Definitive; Potocki-Lupski Moderate; no FAME8 curation | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Limited (criTRia, 2025-08-14) | seed `critria_curation` |
| PanelApp | RAI1 green on many panels for SMS, not FAME8 | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 306 HPO annotations, all SMS/PTLS; none for FAME8 | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | One Malian family, 10 affected (PMID:37994247) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 9-334 (TTTCA units); TTTTA 278-773 | PMID:37994247 |
| STRipy | normal 0-0, pathogenic >=9 | api.stripy.org/locus/RAI1 |
| Abstract | read with only 9 TTTCA; somatic instability | PMID:37994247 |

STRipy (cross-check only): Nested, motif TTTCA, normal 0-0, pathogenic >=9; disease OMIM blank.

**Choice:** Motif-gated: TTTCA >=9 (STRchive = STRipy). Seed pathogenic_min 9 / max 334 count TTTCA only; record the convention.

Conflicts:
- `motifs.interruption_reference_orientation`: STRchive seed = ['GGGGT', 'ATGGG']; STRchive details text = ['GGGGT', 'GGGAT'] -> chose ['GGGGT', 'GGGAT'] (Details text quotes the allele structure; ATGGG may be a rotation/typo (unverified, full text not read).)

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference = gene orientation; TA/TTA are truncated reference units.): `TTTTA`, `TTTCA`, `TA`, `TTA`, `GGGGT`, `GGGAT`.

| Role | Motif | Source |
|---|---|---|
| benign | TTTTA (seed benign field ATTTT is a rotation) | seed `motifs.*`; PMIDs below |
| pathogenic | TTTCA | seed `motifs.*`; PMIDs below |
| other | GGGGT, GGGAT (seed: GGGGT, ATGGG) insertions in one allele | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: interrupted (TTTTA)18 as above
2. pathogenic: (TTTTA)278-773 (TTTCA)9-334 (8 affected with spanning reads; STRchive details, PMID:37994247)
3. pathogenic variant: (TTTTA)exp (GGGGT)ins (GGGAT)ins (TTTCA)ins (one individual)
4. controls: no TTTCA in 200 Malians

Orientation: Plus-strand gene; TTTCA block 3'.

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| pacbio_hifi_wgs |  | PMID:37994247 |
| rp_pcr_TTTTA_TTTCA |  | PMID:37994247 |
| caller: tandem-genotypes (LAST) |  | PMID:37994247 |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Two ordered segments; the TTTTA segment inherits three reference truncated-unit interruptions whose positions differ between hg38 and T2T. |
| Engine features | allele_class_level, ordered_segments, reference_interruptions_by_position, rare insertion segments (GGGGT/GGGAT), somatic_mosaicism, build_specific_reference_structure |
| Pathogenic rule | `{"segment": "TTTCA", "min_units": 9, "requires": "TTTTA expanded (278-773)", "inheritance": "AD"}` |

## Gaps

- No MONDO/OMIM disease ID
- Control TTTTA length range (truncated in seed text)
- Sizes of GGGGT/GGGAT insertions

## Unverified

- GGGAT vs ATGGG
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:37994247, PMID:41874439
