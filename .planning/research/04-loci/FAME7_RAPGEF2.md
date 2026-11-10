# FAME7_RAPGEF2 locus research

**Summary**
- RAPGEF2 (HGNC:16854), + strand; MANE ENST00000691494 / NM_001394067.2. Location: Intron 20/29 of MANE NM_001394067.2 (hg38 chr4:159341948-159342978); intron 14/23 of ENST00000264431.
- Reference tract (92 bp hg19/hg38, 102 bp T2T (2 units longer)), gene orientation: `same (plus strand)`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 7 (FAME7); MONDO:0054847; inheritance AD. criTRia Limited (criTRia, 2025-08-14); ClinGen: No ClinGen validity record.
- Grammar: pathogenic: (TTTTA)exp (TTTCA)exp (TTTTA)n (STRchive details; PMID:29507423; PMID:30351492).
- Range choice: Motif-gated; TTTCA 60-2200 as sampling range (STRchive = STRipy).
- Model: motif_replacement. Three ordered segments; the 5' TTTTA segment carries a fixed-position TATTA interruption from the reference.
- Main gaps: Segment sizes in pathogenic alleles; Position of TTTTTA interruption.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | RAPGEF2 | GeneFoundry hgnc_resolve_symbol (HGNC:16854) |
| OMIM gene | 609530 | seed `identity.omim_gene` |
| MANE Select | ENST00000691494 / NM_001394067.2 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | + | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Intron 20/29 of MANE NM_001394067.2 (hg38 chr4:159341948-159342978); intron 14/23 of ENST00000264431 | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = overridden: STRchive 'Intron 14' numbers the older ENST00000264431 transcript; MANE Select numbering is intron 20. |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr4:160263678-160263770 (92 bp) | 17 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr4;start=160263678;end=160263770) sequence matches; boundaries within one unit | chr4:160263678-160263768 |
| hg38 | chr4:159342526-159342618 (92 bp) | 17 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr4;start=159342526;end=159342618) sequence matches; boundaries within one unit | chr4:159342526-159342616 |
| t2t | chr4:162693303-162693405 (102 bp) | 19 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr4;start=162693303;end=162693405) sequence matches; boundaries within one unit | - |

- Reference orientation: `(TTTTA)5 TATTA (TTTTA)12 TT ; T2T: (TTTTA)6 TATTA (TTTTA)13 TT`
- Gene orientation: `same (plus strand)`
- Interruptions in reference: one TATTA unit after unit 5 (hg38) / unit 6 (T2T); matches STRchive 'Interruptions seen: TATTA'.
- Flanks/boundaries: Flanks unique (no Alu signature in 40 bp).
- STRchive locus page (strchive.org/loci/FAME7_RAPGEF2/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 7 (FAME7) | seed `disease.disease` |
| MONDO | MONDO:0054847 | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | 618075 | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | RNA toxicity hypothesised (PMID:29507423) | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Limited (Labcorp) for MONDO:0054847 (plus ALS Limited, Ambry - unrelated) | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Limited (criTRia, 2025-08-14) | seed `critria_curation` |
| PanelApp | Green on AU Mendeliome / ID panels for a different (NDD) phenotype; FAME7 entity not distinguished (inferred) | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 12 HPO annotations (OMIM:618075) | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | Japanese and Chinese families (PMID:29507423; PMID:30351492) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 60-2200 | PMID:29507423; PMID:30351492 |
| STRipy | normal 0-0, pathogenic >=60 | api.stripy.org/locus/RAPGEF2 |

STRipy (cross-check only): Nested, motif TTTCA, normal 0-0, pathogenic >=60.

**Choice:** Motif-gated; TTTCA 60-2200 as sampling range (STRchive = STRipy).

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference = gene orientation; TTTTTA is a 6-mer interruption (variable unit length).): `TTTTA`, `TTTCA`, `TATTA`, `TTTTTA`.

| Role | Motif | Source |
|---|---|---|
| benign | TTTTA | seed `motifs.*`; PMIDs below |
| pathogenic | TTTCA | seed `motifs.*`; PMIDs below |
| other | TATTA (reference interruption), TTTTTA (PMID:35245110 via STRchive) | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: (TTTTA)5 TATTA (TTTTA)12
2. pathogenic: (TTTTA)exp (TTTCA)exp (TTTTA)n (STRchive details; PMID:29507423; PMID:30351492)
3. Chinese family: TTTCA expanded, TTTTA expansion NOT detected by RP-PCR (PMID:30351492) -> TTTCA inserted into a near-reference TTTTA tract (inferred)

Orientation: Plus-strand gene. Reference interruption TATTA must be carried into simulated alleles at its position from the 5' end.

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| rp_pcr |  | PMID:30351492 |
| long_read |  | PMID:35245110 |
| long_read_cas9_panel |  | PMID:41219789 |
| caller: not specified | not checked | - |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Three ordered segments; the 5' TTTTA segment carries a fixed-position TATTA interruption from the reference. |
| Engine features | allele_class_level, ordered_segments (3), fixed_position_interruption (TATTA), variable_unit_length interruption (TTTTTA), build_specific_reference_length (T2T 19 vs hg38 17) |
| Pathogenic rule | `{"segment": "TTTCA", "min_units": 60, "requires": "TTTTA expansion not required (PMID:30351492)", "inheritance": "AD"}` |

## Gaps

- Segment sizes in pathogenic alleles
- Position of TTTTTA interruption

## Unverified

- TTTTTA interruption (STRchive citing PMID:35245110; not read)
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:29507423, PMID:30351492, PMID:35245110
