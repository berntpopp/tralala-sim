# FAME1_SAMD12 locus research

**Summary**
- SAMD12 (HGNC:31750), - strand; MANE ENST00000314727 / NM_207506.3. Location: Intron 4/4 of ENST00000409003 / ENST00000524796 (long isoforms; hg38 intron chr8:118197733-118379559). Outside the MANE Select transcript, which ends at chr8:118377984 (repeat ~11 kb 3' of MANE end).
- Reference tract (106 bp, identical in all 3 builds), gene orientation: `(TTTTA)7 TTA (TTTTA)13 TTT`. Reference allele normal in all builds.
- Disease: Familial adult myoclonic epilepsy 1 (FAME1/BAFME1/FCMTE1); MONDO:0010985; inheritance AD. criTRia Definitive (criTRia v0, 2025-08-14); ClinGen: No ClinGen validity record for SAMD12.
- Grammar: pathogenic canonical: (TTTTA)exp (TTTCA)exp  [5'->3' gene orientation; TTTTA block first]  e.g. (TTTTA)446(TTTCA)149 PMID:32973343; mean TTTTA 498+-196, TTTCA 356+-110, total 848+-152 PMID:39569876.
- Range choice: Pathogenicity is motif-gated, not length-gated: an allele is pathogenic iff it contains TTTCA units (>=10 total, STRipy; smallest reported 10, PMID:36740228) on an expanded TTTTA background. STRchive 105-3680 is kept as the typical total-size envelope for sampling. Unit convention: STRchive counts total units (TTTTA+TTTCA); STRipy counts TTTCA only.
- Model: motif_replacement. Classified motif_replacement (allele-level class: TTTCA-containing vs TTTTA-only), but the pathogenic class itself is a composite two-motif segment grammar. The canonical form fits 'ordered segments' (RFC1 Maori-style); the European (TTTTA)n(TTTCA)3(TTTTA)7(TTTCA)7 form needs a 2-state Markov segment with TTTTA<->TTTCA transitions, not two fixed segments.
- Main gaps: Benign TTTTA-only expansion size distribution at SAMD12 (no numbers in abstracts); Exact sequence of the 'second configuration' (PMID:29507423, PMID:33791773).

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | SAMD12 | GeneFoundry hgnc_resolve_symbol (HGNC:31750) |
| OMIM gene | 618073 | seed `identity.omim_gene` |
| MANE Select | ENST00000314727 / NM_207506.3 | Ensembl REST lookup mane=1, 2026-11-10 |
| Strand | - | Ensembl REST; seed `identity.gene_strand` (confirmed) |
| Location | Intron 4/4 of ENST00000409003 / ENST00000524796 (long isoforms; hg38 intron chr8:118197733-118379559). Outside the MANE Select transcript, which ends at chr8:118377984 (repeat ~11 kb 3' of MANE end) | Ensembl REST (repeat tested against all transcripts); seed `location_in_gene` = overridden: STRchive 'Intron 4/4' is correct only for non-MANE long isoforms; MANE Select NM_207506.3 does not contain the repeat. |

## 2. Coordinates (0-based half-open)

| Build | Seed interval | Ref units | Verification | STRipy |
|---|---|---|---|---|
| hg19 | chr8:119379051-119379157 (106 bp) | 20 | [UCSC hg19](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr8;start=119379051;end=119379157) sequence matches; boundaries within one unit | chr8:119379054-119379152 |
| hg38 | chr8:118366812-118366918 (106 bp) | 20 | [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr8;start=118366812;end=118366918) sequence matches; boundaries within one unit | chr8:118366815-118366913 |
| t2t | chr8:119495247-119495353 (106 bp) | 20 | [UCSC hs1](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr8;start=119495247;end=119495353) sequence matches; boundaries within one unit | - |

- Reference orientation: `AAA (TAAAA)13 TAA (TAAAA)7`
- Gene orientation: `(TTTTA)7 TTA (TTTTA)13 TTT`
- Interruptions in reference: one truncated unit TTA (gene orientation; = 2-bp deletion of TTTTA) after unit 7 of 20.
- Flanks/boundaries: Left flank (ref) is the 3' end of an Alu (`...GCACTCCAGCCTGGGCAACAAGAGTGAAACTCTGTCTC`) - the repeat is an Alu poly(A)-tail derivative (inferred). Right flank (ref) `ATGAACAAAATGAAAAGGG` contains a single TGAAA (=TTTCA in gene orientation) 2 bp outside the interval (inferred: possible seed of insertion; not in literature checked)
- STRchive locus page (strchive.org/loci/FAME1_SAMD12/) fetched 2026-11-10: coordinates, ranges and motifs match the seed.

## 3. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Familial adult myoclonic epilepsy 1 (FAME1/BAFME1/FCMTE1) | seed `disease.disease` |
| MONDO | MONDO:0010985 | GeneFoundry mondo_resolve_disease / mondo_search_diseases |
| OMIM | 601068 | seed `disease.omim` |
| Orphanet | ORPHA:86814 (FAME, group) | GeneFoundry orphanet_resolve_disease (86814 = Familial adult myoclonic epilepsy) |
| Inheritance | AD | seed; GenCC MOI |
| Mechanism | RNA gain of function proposed (UUUCA RNA foci; PMID:29507423) | seed `mechanism_detail`; abstracts |
| ClinGen | No ClinGen validity record for SAMD12 | GeneFoundry clingen_get_gene_validity (snapshot 2026-10-19) |
| GenCC | Strong (Labcorp) / Limited (PanelApp Australia) for MONDO:0010985; Supportive (Orphanet) for BAFME MONDO:0019448 | GeneFoundry gencc_get_genes_curations (release 2026-11-08) |
| criTRia | Definitive (criTRia v0, 2025-08-14) | seed `critria_curation` |
| PanelApp | PanelApp AU Genetic Epilepsy green; UK Early onset or syndromic epilepsy amber; AU Mendeliome red | GeneFoundry panelapp_get_panels_for_genes |
| HPO | 20 HPO annotations (OMIM:601068/ORPHA:86814): e.g. HP:0001336 Myoclonus, HP:0001337 Tremor, HP:0001312 Giant SEP (74/82), HP:0001340 Enhanced C-reflex (61/71), HP:0001249 ID (occasional) | GeneFoundry hpo_get_phenotypes_for_gene (HPO 2026-09-01) |
| Population | East Asian founder haplotype (~12,000 y; Japanese, Chinese, Thai), one European family, Indian families (PMID:32973343; PMID:36740228; PMID:33501421) | cited PMIDs |
| GeneReviews | No FAME/EPM chapter in the GeneFoundry GeneReviews corpus; NBK535148 (seed link) is a resource table not ingested | genereviews_search_passages |
| ClinVar | not checked: clinvar_search_variants timed out / internal error | GeneFoundry clinvar |

## 4. Ranges by source

| Source | Values | Citation |
|---|---|---|
| STRchive | pathogenic 105-3680 units (seed); `details` text says 105-3860 | OMIM 601068; PMID:29507423; PMID:29939203 |
| STRipy | normal 0-0, pathogenic >=10 (TTTCA units) | api.stripy.org/locus/SAMD12 |
| Cen 2018 | TTTCA insertion >105 repeats (RP-PCR) in all affected | PMID:29939203 |
| Mizuguchi 2021 | TTTCA as short as 14 contributes to disease | PMID:33791773 |
| European family 2023 | (TTTCA)3+7 = 10 TTTCA units, shortest reported | PMID:36740228 |
| Long-read cohort 2025 | total 848+-152; TTTTA 498+-196; TTTCA 356+-110 (n=73) | PMID:39569876 |
| GeneReviews | no FAME chapter in GeneFoundry corpus (NBK535148 is a resource table, not ingested) | genereviews_search_passages |

STRipy (cross-check only): Nested, motif TTTCA (plus strand TGAAA), normal 0-0, pathogenic >=10 (counts TTTCA units).

**Choice:** Pathogenicity is motif-gated, not length-gated: an allele is pathogenic iff it contains TTTCA units (>=10 total, STRipy; smallest reported 10, PMID:36740228) on an expanded TTTTA background. STRchive 105-3680 is kept as the typical total-size envelope for sampling. Unit convention: STRchive counts total units (TTTTA+TTTCA); STRipy counts TTTCA only.

Conflicts:
- `length_model.pathogenic_min`: STRchive = 105; STRipy = 10; PMID:36740228 = 10; PMID:33791773 = 14 -> chose 10 (Long-read data show pathogenic alleles with 10-14 TTTCA; 105 is an early RP-PCR lower bound. Rule is expressed on the TTTCA segment (length_model.pathogenic_rule).)
- `length_model.pathogenic_max`: STRchive pathogenic_max = 3680; STRchive details text = 3860 -> chose 3680 (Structured field kept; text value likely a transposition typo (inferred); OMIM 601068 not accessed to arbitrate.)

## 5. Motifs, interruptions and allele grammar

Unit alphabet (reference orientation (rc of gene-orientation TTTTA / TTTCA / TTA / TTTGA), seed phase TAAAA/TGAAA): `TAAAA`, `TGAAA`, `TAA`, `TCAAA`.

| Role | Motif | Source |
|---|---|---|
| benign | TAAAA (gene TTTTA) | seed `motifs.*`; PMIDs below |
| pathogenic | TGAAA (gene TTTCA) | seed `motifs.*`; PMIDs below |
| other | TTTGA interruptions in expanded alleles (gene orientation; PMID:41219789) | seed `motifs.*`; PMIDs below |

Allele classes (gene orientation, 5'->3'):

1. ref / benign short: (TTTTA)~20 with optional TTA truncated unit (reference allele)
2. benign expanded: (TTTTA)exp, no TTTCA (polymorphic; PMID:38467733)
3. pathogenic canonical: (TTTTA)exp (TTTCA)exp  [5'->3' gene orientation; TTTTA block first]  e.g. (TTTTA)446(TTTCA)149 PMID:32973343; mean TTTTA 498+-196, TTTCA 356+-110, total 848+-152 PMID:39569876
4. pathogenic mosaic-block: (TTTTA)~879 (TTTCA)3 (TTTTA)7 (TTTCA)7 (European family, PMID:36740228) -> TTTCA can be split into short blocks interleaved with TTTTA
5. pathogenic with TTTGA interruptions inside mixed TTTTA/TTTCA (PMID:41219789)
6. a second (non-canonical) configuration exists (PMID:29507423 'two repeat configurations'; PMID:33791773 'novel repeat configuration'); exact sequence not in abstracts (gap)

Orientation: Gene is on the minus strand: in reference (+) orientation the order flips to (TGAAA)m(TAAAA)n, i.e. the pathogenic block sits at the LOWER coordinate end of the tract.

## 6. Assays and callers

| Method / tool | Note | Source |
|---|---|---|
| rp_pcr | presence; misses short/split TTTCA (PMID:36740228) | PMID:29939203; PMID:36740228 |
| long_range_pcr | size | PMID:32973343 |
| southern_blot | size | PMID:33791773 |
| long_read_cas9_enrichment | full sequence, configuration | PMID:33791773; PMID:41219789 |
| long_read_wgs | full sequence | PMID:32973343; PMID:39569876 |
| short_read_wgs | detects expansion, cannot size | PMID:36740228 |
| caller: tandem-genotypes |  | PMID:41219789 |
| caller: ExpansionHunter / TRGT catalog entries | not checked | - |

## 7. Modelling class

| Field | Value |
|---|---|
| Class | motif_replacement |
| Rationale | Classified motif_replacement (allele-level class: TTTCA-containing vs TTTTA-only), but the pathogenic class itself is a composite two-motif segment grammar. The canonical form fits 'ordered segments' (RFC1 Maori-style); the European (TTTTA)n(TTTCA)3(TTTTA)7(TTTCA)7 form needs a 2-state Markov segment with TTTTA<->TTTCA transitions, not two fixed segments. |
| Engine features | allele_class_level, ordered_segments, multi_state_segment (TTTCA blocks interleaved with TTTTA), strand_aware_segment_order, somatic_mosaicism (TTTCA more variable), motif_specific_instability, maternal_expansion_bias (transmission, not v1) |
| Pathogenic rule | `{"segment": "TTTCA", "min_units": 10, "requires": "TTTTA segment expanded", "inheritance": "AD"}` |

## Gaps

- Benign TTTTA-only expansion size distribution at SAMD12 (no numbers in abstracts)
- Exact sequence of the 'second configuration' (PMID:29507423, PMID:33791773)
- Position/frequency of TTTGA interruptions
- Per-segment somatic variance (PMID:41874439 qualitative only)

## Unverified

- OMIM 601068 range 105-3680/3860 (OMIM not accessed)
- ClinVar repeat variants: GeneFoundry clinvar_search_variants timed out / internal error (3 attempts, 2026-11-10); not checked
- Catalog entries in ExpansionHunter/TRGT not checked

## References

PMID:29507423, PMID:29939203, PMID:32973343, PMID:33791773, PMID:36740228, PMID:37592133, PMID:38467733, PMID:39569876, PMID:41219789, PMID:41874439
