# FAME3_MARCHF6 locus research

**Summary**
- MARCHF6 (HGNC:30550), + strand; MANE ENST00000274140 / NM_005885.4. Location: Intron 1/25 of MANE (hg38 chr5:10353918-10377797).
- Reference tract (68 bp, identical in all 3 builds), gene orientation: `same (plus strand)`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 3 (FAME3); MONDO:0013322; inheritance AD. criTRia Definitive (criTRia, 2025-08-12); ClinGen: No ClinGen validity record.
- Grammar: pathogenic canonical: (TTTTA)exp (TTTCA)exp, total 650-1035 units, 3.3-14 kb, highly somatically unstable, micro-rearrangements in 20% of cells for largest (PMID:31664039).
- Range choice: Motif-gated: pathogenic iff TTTCA >=5 on an expanded TTTTA background (PMID:40200849). STRchive's 650 total-unit floor is overridden to 393 because alleles with 393-465 total units segregate with disease.
- Model: motif_replacement. Three motif states (TTTTA, TTTCA, TTGTA). Canonical and small-insertion forms are two ordered segments; the PME and 'hidden' forms need a multi-state Markov body.
- Main gaps: Segment order of TTGTA relative to TTTCA in the PME allele; Distribution of TTTCA blocks in 'hidden' alleles.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | MARCHF6 | GeneFoundry hgnc_resolve_symbol (HGNC:30550) |
| OMIM gene | 613297 | seed `identity.omim_gene` |
| MANE Select | ENST00000274140 / NM_005885.4 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | + | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Intron 1/25 of MANE (hg38 chr5:10353918-10377797) | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = confirmed |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr5:10356455-10356523 (68 bp) | 12 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr5;start=10356455;end=10356523) sequence matches; boundaries within one unit | chr5:10356459-10356519 |
| hg38 | chr5:10356343-10356411 (68 bp) | 12 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr5;start=10356343;end=10356411) sequence matches; boundaries within one unit | chr5:10356347-10356407 |
| t2t | chr5:10295525-10295593 (68 bp) | 12 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr5;start=10295525;end=10295593) sequence matches; boundaries within one unit | - |

- Reference orientation: `TTTA (TTTTA)12 TTTT  [= (TTTAT)13 TTT]`
- Gene orientation: `same (plus strand)`
- Interruptions in reference: none (pure).
- Flanks/boundaries: Left flank `...GTTCTGTTTTTTA` adds ~1 more TTTTA-like unit 1-7 bp outside the interval (boundary soft by <=7 bp). Right flank `CCGAGATGGAGTCTTGCCCTGTTGCCCAGGCTGAAGTGCA` is Alu (reverse) - poly(T) Alu-tail derivative (inferred).
- STRchive locus page (strchive.org/loci/FAME3_MARCHF6/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 3 (FAME3) | seed `disease.disease` |
| MONDO | MONDO:0013322 | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | 613608 | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | Unknown | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Supportive (Orphanet) for BAFME MONDO:0019448 only | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Definitive (criTRia, 2025-08-12) | seed `critria_curation` |
| PanelApp | Not found in PanelApp under MARCHF6 or MARCH6 (panelapp_get_panels_for_genes) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 22 HPO annotations (OMIM:613608) | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | European (PMID:31664039) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 650-1035 total units | PMID:31664039; PMID:40788430 |
| STRipy | normal 0-0, pathogenic >=668 | api.stripy.org/locus/MARCHF6 |
| STRchive/GeneReviews resource | controls 9-20 TTTTA, no TTTCA | NBK535148 (via seed) |
| Small-insertion families | TTTTA 388-454 + TTTCA 5-11 => total 393-465, pathogenic | PMID:40200849 |
| Commercial LRS | TTTTA 661 + TTTCA 12; normal allele 15 | PMID:40788430 |

STRipy (cross-check only): Nested, motif TTTCA, normal 0-0, pathogenic >=668.

**Choice:** Motif-gated: pathogenic iff TTTCA >=5 on an expanded TTTTA background (PMID:40200849). STRchive's 650 total-unit floor is overridden to 393 because alleles with 393-465 total units segregate with disease.

Conflicts:
- `length_model.pathogenic_min`: STRchive = 650; STRipy = 668; PMID:40200849 = 393 -> chose 393 (Newest family data; a total-size threshold is anyway secondary to TTTCA presence.)

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference = gene orientation.): `TTTTA`, `TTTCA`, `TTGTA`.

| Role | Motif | Source |
|---|---|---|
| benign | TTTTA | seed `motifs.*`; PMIDs below |
| pathogenic | TTTCA | seed `motifs.*`; PMIDs below |
| other | TTGTA (PMID:41268177) | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: (TTTTA)12 (controls 9-20, STRchive details citing GeneReviews resource NBK535148)
2. pathogenic canonical: (TTTTA)exp (TTTCA)exp, total 650-1035 units, 3.3-14 kb, highly somatically unstable, micro-rearrangements in 20% of cells for largest (PMID:31664039)
3. pathogenic small-insertion: (TTTTA)388-454 (TTTCA)5-11 at the 3' terminus; meiotically stable; myoclonus without epilepsy (PMID:40200849)
4. pathogenic: (TTTTA)661 (TTTCA)12, mosaic (PMID:40788430)
5. pathogenic complex: TTTTA and TTGTA expansions flanking a TTTCA expansion (PME family) (PMID:41268177)
6. pathogenic hidden: TTTCA blocks embedded within a TTTTA expansion (PMID:41268177)

Orientation: Plus-strand gene: segment order is the same in reference orientation (TTTTA block 5', TTTCA block 3').

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| rp_pcr | detects TTTCA but misses complex/hidden configurations | PMID:41268177 |
| long_range_pcr_plus_nanopore |  | PMID:40200849 |
| molecular_combing |  | PMID:31664039 |
| pacbio_hifi_wgs |  | PMID:40788430 |
| caller: TRGT (+ TRGT-instability) |  | PMID:40788430 |
| caller: mixSTR | built for complex FAME3 alleles | PMID:41268177 |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Three motif states (TTTTA, TTTCA, TTGTA). Canonical and small-insertion forms are two ordered segments; the PME and 'hidden' forms need a multi-state Markov body. |
| Engine features | allele_class_level, ordered_segments, multi_state_segment (embedded TTTCA, TTGTA), somatic_mosaicism (high), micro_rearrangement (not v1) |
| Pathogenic rule | `{"segment": "TTTCA", "min_units": 5, "requires": "TTTTA segment expanded (>=388 observed)", "inheritance": "AD", "phenotype_note": "5-11 TTTCA -> myoclonus without epilepsy"}` |

## Gaps

- Segment order of TTGTA relative to TTTCA in the PME allele
- Distribution of TTTCA blocks in 'hidden' alleles
- Benign TTTTA expansion frequency

## Unverified

- GeneReviews '9-20' normal range (taken from seed; NBK535148 not in GeneFoundry corpus)
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:31664039, PMID:40200849, PMID:40788430, PMID:41268177
