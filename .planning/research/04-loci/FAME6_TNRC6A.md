# FAME6_TNRC6A locus research

**Summary**
- TNRC6A (HGNC:11969), + strand; MANE ENST00000395799 / NM_014494.4. Location: Upstream of MANE Select (MANE starts chr16:24729651, ~116 kb 3'); inside intron 1/2 of non-coding ENST00000566108 (hg38 chr16:24610485-24640883).
- Reference tract (94 bp in hg19/hg38, 64 bp in T2T (6 units shorter)), gene orientation: `same (plus strand)`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 6 (FAME6); MONDO:0054846; inheritance AD. criTRia Limited (criTRia, 2025-08-14); ClinGen: No ClinGen validity record.
- Grammar: pathogenic: (TTTTA)22 (TTTCA)exp~1100 (TTTTA)exp - THREE segments, TTTCA flanked on both sides (STRchive details, PMID:29507423).
- Range choice: Motif-gated (TTTCA presence); 1100 single-family point estimate as sampling centre.
- Model: motif_replacement. Three ordered segments, each a self-transitioning state; fits prefix/body/suffix grammar directly.
- Main gaps: Suffix TTTTA size; Lower pathogenic bound.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | TNRC6A | GeneFoundry hgnc_resolve_symbol (HGNC:11969) |
| OMIM gene | 610739 | seed `identity.omim_gene` |
| MANE Select | ENST00000395799 / NM_014494.4 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | + | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Upstream of MANE Select (MANE starts chr16:24729651, ~116 kb 3'); inside intron 1/2 of non-coding ENST00000566108 (hg38 chr16:24610485-24640883) | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = overridden: STRchive 'Intron 1/23' does not hold for MANE NM_014494.4; only an Ensembl non-coding transcript spans the repeat (2026-11-10). A long 5' isoform with 24 exons may exist in RefSeq (unverified). |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr16:24624759-24624853 (94 bp) | 18 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr16;start=24624759;end=24624853) sequence matches; boundaries within one unit | chr16:24624760-24624850 |
| hg38 | chr16:24613438-24613532 (94 bp) | 18 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr16;start=24613438;end=24613532) sequence matches; boundaries within one unit | chr16:24613439-24613529 |
| t2t | chr16:24890366-24890430 (64 bp) | 12 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr16;start=24890366;end=24890430) sequence matches; boundaries within one unit | - |

- Reference orientation: `A (TTTTA)18 TTT  [= (ATTTT)18 ATTT]; T2T: A (TTTTA)12 TTT`
- Gene orientation: `same (plus strand)`
- Interruptions in reference: none (pure).
- Flanks/boundaries: Right flank `ACTTATTTATTTAGAGATAGAGTCTTGCTCTGTCGCCCAG` is Alu (reverse); (inferred) Alu-tail derivative. Seed locus_structure count 10 matches neither build (18 hg38, 12 T2T).
- STRchive locus page (strchive.org/loci/FAME6_TNRC6A/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 6 (FAME6) | seed `disease.disease` |
| MONDO | MONDO:0054846 | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | 618074 | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | RNA toxicity hypothesised (PMID:29507423) | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Limited (Labcorp, PanelApp Australia) for MONDO:0054846 | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Limited (criTRia, 2025-08-14) | seed `critria_curation` |
| PanelApp | PanelApp AU Mendeliome / Genetic Epilepsy red | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 11 HPO annotations (OMIM:618074) | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | Japanese, one family (PMID:29507423) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 1100-1100 (TTTCA, one family) | PMID:29507423 |
| STRipy | normal 0-0, pathogenic >=1100 | api.stripy.org/locus/TNRC6A |
| Ishiura 2018 | benign TTTTA 40-120 in controls | PMID:29507423 via STRchive details |

STRipy (cross-check only): Nested, motif TTTCA, normal 0-0, pathogenic >=1100.

**Choice:** Motif-gated (TTTCA presence); 1100 single-family point estimate as sampling centre.

Conflicts:
- `motifs.locus_structure`: STRchive locus_structure = TTTTA x10; STRchive ref_copies = 18.8; UCSC hg38 = 18; UCSC hs1 = 12 -> chose 18 (Sequence-verified hg38 count; T2T differs (12).)

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference = gene orientation.): `TTTTA`, `TTTCA`.

| Role | Motif | Source |
|---|---|---|
| benign | TTTTA | seed `motifs.*`; PMIDs below |
| pathogenic | TTTCA | seed `motifs.*`; PMIDs below |
| other | - | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: (TTTTA)18 hg38 / 12 T2T
2. benign: (TTTTA)40-120 in 9 healthy subjects, possibly longer in 2 (STRchive details, PMID:29507423)
3. pathogenic: (TTTTA)22 (TTTCA)exp~1100 (TTTTA)exp - THREE segments, TTTCA flanked on both sides (STRchive details, PMID:29507423)

Orientation: Plus-strand gene. Note the 3-segment form with a TTTTA prefix of only 22 units: the TTTCA insertion sits near the 5' end of the tract, not at the 3' end as in FAME3.

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| rp_pcr |  | PMID:29507423 |
| nanopore_wgs |  | PMID:29507423 |
| long_read_cas9_panel |  | PMID:41219789 |
| caller: not specified | not checked | - |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Three ordered segments, each a self-transitioning state; fits prefix/body/suffix grammar directly. |
| Engine features | allele_class_level, ordered_segments (3: prefix TTTTA, TTTCA, suffix TTTTA), build_specific_reference_length (T2T 12 vs hg38 18) |
| Pathogenic rule | `{"segment": "TTTCA", "min_units": null, "min_units_note": "unknown; ~1100 observed", "requires": "TTTTA expanded on 3' side", "inheritance": "AD"}` |

## Gaps

- Suffix TTTTA size
- Lower pathogenic bound
- Transcript context (which isoform has 24 exons)

## Unverified

- STRchive 'Intron 1/23' transcript
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:29507423, PMID:41219789
