# FAME2_STARD7 locus research

**Summary**
- STARD7 (HGNC:18063), - strand; MANE ENST00000337288 / NM_020151.4. Location: Intron 1/7 of MANE (hg38 chr2:96195550-96208144).
- Reference tract (58 bp, identical in all 3 builds), gene orientation: `TTTA (TTTTA)10 TTTT  [= (ATTTT)11 in the ATTTT phase used by Corbett 2019]`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 2 (FAME2); MONDO:0011930; inheritance AD. criTRia Strong (criTRia, 2025-08-14); ClinGen: No ClinGen validity record.
- Grammar: pathogenic: forward (+) strand (AAATG)n [N] (AAAAT)n inferred from unidirectional RP-PCR priming (PMID:31664034) => gene orientation (ATTTT)exp [N] (ATTTC)exp; ATTTC 274-558, ATTTT 340-390 in 2 probands (STRchive details).
- Range choice: Motif-gated: pathogenic iff ATTTC present. 274-558 (n=2) is used only as a sampling envelope for the ATTTC segment; ATTTT segment 340-390. No validated lower bound exists.
- Model: motif_replacement. Two ordered segments plus an unknown linker. Fits the segment grammar without a multi-state body, but sequence of [N] is unknown (gap).
- Main gaps: Long-read structure of FAME2 alleles (only RP-PCR inference); Linker [N] sequence.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | STARD7 | GeneFoundry hgnc_resolve_symbol (HGNC:18063) |
| OMIM gene | 616712 | seed `identity.omim_gene` |
| MANE Select | ENST00000337288 / NM_020151.4 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | - | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Intron 1/7 of MANE (hg38 chr2:96195550-96208144) | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = confirmed |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr2:96862804-96862862 (58 bp) | 11 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr2;start=96862804;end=96862862) sequence matches; boundaries within one unit | chr2:96862804-96862859 |
| hg38 | chr2:96197066-96197124 (58 bp) | 11 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr2;start=96197066;end=96197124) sequence matches; boundaries within one unit | chr2:96197066-96197121 |
| t2t | chr2:96703674-96703732 (58 bp) | 11 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr2;start=96703674;end=96703732) sequence matches; boundaries within one unit | - |

- Reference orientation: `(AAAAT)11 AAA`
- Gene orientation: `TTTA (TTTTA)10 TTTT  [= (ATTTT)11 in the ATTTT phase used by Corbett 2019]`
- Interruptions in reference: none (pure).
- Flanks/boundaries: Left flank (ref) is an Alu 3' end (`...GCACTCTAGCCTGGGCAACAAGAGCGAAACTCCGTCTC`), so the repeat is an Alu poly(A)-tail derivative (inferred). Count is phase dependent: 11 units in AAAAT phase, 10 full TTTTA in gene orientation.
- STRchive locus page (strchive.org/loci/FAME2_STARD7/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 2 (FAME2) | seed `disease.disease` |
| MONDO | MONDO:0011930 | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | 607876 | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | Unknown; no AUUUU/AUUUC RNA accumulation and normal STARD7 expression in fibroblasts (PMID:31664034) | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Limited (PanelApp Australia) for MONDO:0011930 | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Strong (criTRia, 2025-08-14) | seed `critria_curation` |
| PanelApp | PanelApp UK Early onset or syndromic epilepsy amber; AU Mendeliome/Genetic Epilepsy red | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 17 HPO annotations (OMIM:607876) | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | European ancestry; 22 pedigrees worldwide (PMID:31664034) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 274-558 (ATTTC units, 2 probands); expanded ATTTT 340-390 | PMID:31664034 |
| STRipy | normal 0-0, pathogenic >=274 | api.stripy.org/locus/STARD7 |
| Corbett 2019 | ATTTC absent from 69 control WGS and 28 control DNAs; 158/158 affected positive | PMID:31664034 |

STRipy (cross-check only): Nested, motif ATTTC (plus strand AAATG), normal 0-0, pathogenic >=274.

**Choice:** Motif-gated: pathogenic iff ATTTC present. 274-558 (n=2) is used only as a sampling envelope for the ATTTC segment; ATTTT segment 340-390. No validated lower bound exists.

Conflicts:
- `motifs.pathogenic_motif_reference_orientation`: STRchive pathogenic_motif_reference_orientation = TGAAA; STRchive locus_structure = AAATG; STRipy MotifPlusStrand = AAATG -> chose AAATG (Same cyclic motif; AAATG is the rotation in phase with the reference AAAAT tract and with Corbett 2019's forward-strand notation.)
- `disease.mondo`: STRchive = MONDO:0011930; MONDO definition text = 'caused by a mutation in the ADRA2B gene' -> chose MONDO:0011930 (ID is correct for FAME2; the MONDO definition is outdated (ADRA2B was the earlier candidate). Flag upstream.)

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference orientation, AAAAT phase (gene ATTTT / ATTTC).): `AAAAT`, `AAATG`.

| Role | Motif | Source |
|---|---|---|
| benign | AAAAT (gene ATTTT) | seed `motifs.*`; PMIDs below |
| pathogenic | AAATG (gene ATTTC); seed pathogenic_motif_reference_orientation TGAAA and locus_structure AAATG are rotations of the same class | seed `motifs.*`; PMIDs below |
| other | - | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref: (ATTTT)~11 pure
2. benign: (ATTTT)n variable length, no ATTTC (PMID:31664034)
3. pathogenic: forward (+) strand (AAATG)n [N] (AAAAT)n inferred from unidirectional RP-PCR priming (PMID:31664034) => gene orientation (ATTTT)exp [N] (ATTTC)exp; ATTTC 274-558, ATTTT 340-390 in 2 probands (STRchive details)

Orientation: Minus-strand gene: in reference orientation the pathogenic AAATG block is 5' (lower coordinate), the endogenous AAAAT block 3'. [N] = unknown linker (PMID:31664034).

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| rp_pcr_5prime_ATTTC |  | PMID:31664034 |
| rp_pcr_3prime_ATTTT |  | PMID:31664034 |
| short_read_wgs | ['ExpansionHunter', 'exSTRa'] | PMID:31664034 |
| long_read_cas9_panel |  | PMID:41219789 |
| caller: ExpansionHunter |  | PMID:31664034 |
| caller: exSTRa |  | PMID:31664034 |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Two ordered segments plus an unknown linker. Fits the segment grammar without a multi-state body, but sequence of [N] is unknown (gap). |
| Engine features | allele_class_level, ordered_segments, linker_segment (unknown [N]), strand_aware_segment_order, somatic_instability |
| Pathogenic rule | `{"segment": "ATTTC", "min_units": 274, "min_units_confidence": "n=2 probands; any ATTTC presence absent from controls", "requires": "ATTTT segment expanded", "inheritance": "AD"}` |

## Gaps

- Long-read structure of FAME2 alleles (only RP-PCR inference)
- Linker [N] sequence
- Benign ATTTT length distribution

## Unverified

- STRchive 274-558 numbers are in the full text of PMID:31664034 (only abstract/partial full text read)
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked

## References

PMID:31664034, PMID:41219789
