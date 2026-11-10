# EPM_CSNK1E locus research

**Summary**
- CSNK1E (HGNC:2453), - strand; MANE ENST00000396832 / NM_152221.3. Location: Exon 1/11 of MANE (5' UTR; CDS starts at chr22:38314157 on minus strand, ~3.1 kb downstream); intron 1 of ENST00000359867 / ENST00000922680.
- Reference tract (93 bp, identical in all 3 builds), gene orientation: `(GGC)9 [42 bp spacer] (GGC)8  (gene orientation, CGG-class)`. Reference allele normal in all builds.
- Disease: Progressive myoclonic epilepsy / developmental and epileptic encephalopathy; MONDO:0020074 (progressive myoclonus epilepsy, generic); inheritance AD, incomplete penetrance. criTRia Limited (criTRia, 2025-03-09); ClinGen: No ClinGen validity record.
- Grammar: pathogenic: one tract expanded to (CGG)745-980 (unknown which); hypermethylated.
- Range choice: Keep STRchive bands but flag: 980 is from an unaffected carrier, so 745-980 is 'expanded, incomplete penetrance', not a penetrant pathogenic range. Benign max 48 has no cited control dataset (unverified).
- Model: complex. Pure CGG expansion of one of two adjacent CCG tracts; classed complex only because the STRchive interval holds two tracts and the expanding one is unknown. Once known, it is a pure STR plus a methylation flag.
- Main gaps: Which of the two CCG tracts expands; Population benign distribution (basis for 48).

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | CSNK1E | GeneFoundry hgnc_resolve_symbol (HGNC:2453) |
| OMIM gene | 600863 | seed `identity.omim_gene` |
| MANE Select | ENST00000396832 / NM_152221.3 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | - | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Exon 1/11 of MANE (5' UTR; CDS starts at chr22:38314157 on minus strand, ~3.1 kb downstream); intron 1 of ENST00000359867 / ENST00000922680 | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = confirmed |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr22:38713287-38713380 (93 bp) | 8+9 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr22;start=38713287;end=38713380) sequence matches; boundaries within one unit | - |
| hg38 | chr22:38317282-38317375 (93 bp) | 8+9 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr22;start=38317282;end=38317375) sequence matches; boundaries within one unit | - |
| t2t | chr22:38781587-38781680 (93 bp) | 8+9 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr22;start=38781587;end=38781680) sequence matches; boundaries within one unit | - |

- Reference orientation: `(GCC)8 GCGCTCCGCTCGGCCCCGGCCGGGCTCTGGCTCTGGGCTCTC(42 bp spacer) (GCC)9`
- Gene orientation: `(GGC)9 [42 bp spacer] (GGC)8  (gene orientation, CGG-class)`
- Interruptions in reference: interval spans TWO CCG tracts separated by a 42-bp GC-rich non-repeat spacer.
- Flanks/boundaries: Count is phase dependent (GCC phase 8/9; CCG phase 7/8 + partials). Which tract expands is not stated in the abstracts (gap).
- STRchive locus page (strchive.org/loci/EPM_CSNK1E/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Progressive myoclonic epilepsy / developmental and epileptic encephalopathy | seed `disease.disease` |
| MONDO | MONDO:0020074 (progressive myoclonus epilepsy, generic) | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | none | seed `disease.omim` |
| Orphanet | - | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD, incomplete penetrance | seed; GenCC MOI |
| Mechanism | Unknown; expanded allele hypermethylated (PMID:40751262; PMID:39107278) | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Limited (Ambry) for genetic DEE MONDO:0100062 | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Limited (criTRia, 2025-03-09) | seed `critria_curation` |
| PanelApp | PanelApp AU Mendeliome / Genetic Epilepsy red | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 0 HPO annotations for CSNK1E | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | One Azerbaijani family; 2 DEE patients (+1 match) from methylation screen | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | benign 0-48, intermediate 49-131, pathogenic 745-980 | PMID:40751262 |
| Abstract | proband 745 (affected), sister 980 (UNAFFECTED), mother 131, father wild-type (8) | PMID:40751262 |
| STRipy | absent | api.stripy.org |

STRipy (cross-check only): Not in STRipy (api returns 'Invalid locus').

**Choice:** Keep STRchive bands but flag: 980 is from an unaffected carrier, so 745-980 is 'expanded, incomplete penetrance', not a penetrant pathogenic range. Benign max 48 has no cited control dataset (unverified).

Conflicts:
- `length_model.pathogenic_max`: STRchive = 980; PMID:40751262 = 980 = unaffected sister -> chose 980 (Kept as observed expansion maximum; penetrance flag added.)
- `identity.location_in_gene`: STRchive / abstract = Exon 1; PMID:40751262 Fig 1B legend = intron 1 -> chose Exon 1 (MANE 5' UTR) (Depends on transcript; MANE has it in exon 1.)

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference orientation; gene orientation CGG.): `CCG`.

| Role | Motif | Source |
|---|---|---|
| benign | CCG | seed `motifs.*`; PMIDs below |
| pathogenic | CCG (gene CGG) | seed `motifs.*`; PMIDs below |
| other | - | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: (CGG)9 spacer (CGG)8
2. pathogenic: one tract expanded to (CGG)745-980 (unknown which); hypermethylated
3. intermediate: (CGG)131 (unaffected mother)

Orientation: Minus-strand gene.

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| methylation_array_outlier |  | PMID:39107278 |
| ont_wgs_with_5mC |  | PMID:40751262 |
| exome | does not detect | STRchive notes.detection |
| caller: Modbamtools (methylation) |  | PMID:40751262 |
| caller: repeat caller not named in abstract | gap | - |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | complex |
| Rationale | Pure CGG expansion of one of two adjacent CCG tracts; classed complex only because the STRchive interval holds two tracts and the expanding one is unknown. Once known, it is a pure STR plus a methylation flag. |
| Engine features | methylation (expanded allele hypermethylated), incomplete_penetrance, two_tract_interval (choose expanding tract), high_gc (simulator bias) |
| Pathogenic rule | `{"segment": "CGG", "min_units": 745, "penetrance": "incomplete", "inheritance": "AD"}` |

## Gaps

- Which of the two CCG tracts expands
- Population benign distribution (basis for 48)
- Interruptions in expanded allele

## Unverified

- benign_max 48 / intermediate 49-131 basis
- DEE allele sizes from PMID:39107278
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:40751262, PMID:39107278
