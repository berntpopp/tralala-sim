# FRAXE_AFF2: AFF2 5' UTR CCG repeat (FRAXE intellectual disability)

Summary (<=10 lines):
- X-linked (Xq28, HGNC:3776). CCG repeat in the AFF2 5' UTR on the plus strand. Disease comes from a full expansion (>200) that drives CpG hypermethylation and silences AFF2. **Methylation is an allele attribute the pack needs.**
- The STRchive interval (149 bp, hg38 0-based 148500604-148500753) is the whole GC-rich interrupted block. `ref_copies` 50.3 is that block divided by 3. It is **not** the counted repeat.
- The counted (polymorphic) tract is the pure (GCC)n core: **15 copies in hg19/hg38 and 16 in T2T-CHM13**, all normal. STRipy's interval is exactly this core (hg38 0-based 148500638-148500683).
- Ranges in core units: benign 4-39 (STRchive) / 6-25 (STRipy), intermediate (premutation) 40-200, pathogenic >200 (STRchive) / >=200 (STRipy). Chosen: 4-39 / 40-200 / 201-2000.
- Class: **interrupted STR with a segment grammar**: fixed interrupted prefix, then (GCC)n, then a fixed interrupted suffix. Engine needs: sex-dependent copy number, methylation, somatic mosaicism.
- ClinGen Definitive (XL) for non-syndromic XLID (MONDO:0019181). GenCC Definitive for FRAXE ID (MONDO:0010659).

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | AFF2, HGNC:3776, Xq28 | GeneFoundry hgnc_resolve_symbol (HGNC:3776) |
| MANE Select | NM_002025.4 / ENST00000370460.7 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | P51816 / 300806 | same; seed `identity.omim_gene` |
| Region | 5' UTR | seed `identity.location_in_gene`; STRipy "5' UTR" |
| Strand | + (gene and reference orientation are both CCG) | seed `identity.gene_strand` |

## Coordinates (0-based half-open)
| Build | STRchive interval | Pure (GCC)n core (recommended counted tract) | Verification |
|---|---|---|---|
| hg19 | chrX:147582124-147582273 (149 bp) | chrX:147582158-147582203, 15 units | UCSC hg19 sequence. The STRipy hg19 interval equals the core |
| hg38 | chrX:148500604-148500753 (149 bp) | chrX:148500638-148500683, 15 units | UCSC hg38. STRipy `chrX:148500638-148500683` |
| T2T (hs1) | chrX:146765190-146765342 (152 bp) | chrX:146765224-146765272, **16 units** | UCSC hs1. One extra GCC in the core; flanks identical |

Reference block, triplet-parsed in hg38: `GCC GCG (GCC)5 TGT GCA GCC GCT | (GCC)15 | GCT (GCC)2 CCG GCT GCC GCG CCG (CGC)2 TGC CTC TGC CCC GGC CGC CCC (CGC)3 TGC (CGC)2 CG`. The prefix is 34 bp and the suffix 70 bp; both are identical in all builds. The STRchive locus page (https://strchive.org/loci/fraxe_aff2/) shows chrX:148500605-148500753 (1-based), which matches the seed.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | FRAXE intellectual disability | seed; GeneFoundry mondo_resolve_disease OMIM:309548 -> MONDO:0010659 |
| OMIM / Orphanet | 309548 / ORPHA:100973 | seed; GeneFoundry orphanet_resolve_disease |
| Inheritance | XR (X-linked) | seed; ClinGen moi XL |
| Mechanism | LoF via hypermethylation and transcriptional silencing (PMID 8334699, 16205714) | seed `disease.mechanism_detail` |
| ClinGen | Definitive, XL, non-syndromic XLID MONDO:0019181, ID/Autism GCEP, 2025-08-11 (CGGV:assertion_ab4216e3...) | GeneFoundry clingen_get_gene_validity |
| GenCC | FRAXE ID MONDO:0010659 Definitive (4 submitters); XLID Definitive (1) | GeneFoundry gencc_get_genes_curations |
| criTRia | Definitive, 14.5 pts (ClinGen source) | seed `critria_curation` |
| HPO (top) | Microcephaly HP:0000252, Macrocephaly HP:0000256, Epicanthus HP:0000286, Prominent nasal bridge HP:0000426 (41 total) | GeneFoundry hpo_get_phenotypes_for_gene |
| PanelApp | 7 panels, max green | GeneFoundry panelapp_get_panels_for_genes |
| GeneReviews | No AFF2 chapter. Only the NBK535148 resources table cited by STRchive | GeneFoundry genereviews_search_genereviews (0 hits) |
| ClinVar | No repeat-expansion record found (634 AFF2 records, all SNV/indel in the sample) | GeneFoundry clinvar_search_variants; NCBI esearch `AFF2[gene] AND repeat[title]` = 0 |

## Ranges (unit = GCC triplet in the core tract)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive (seed) | 4-39 | 40-200 (premutation, PMID 23914978) | 201-2000 |
| STRipy (api.stripy.org/locus/AFF2) | 6-25 | - | >=200 |
| **Chosen** | 4-39 | 40-200 | 201-2000 |

Reason: STRchive is broader and gives the premutation zone the simulator needs. The 200 vs 201 boundary is a ">200" vs ">=200" wording difference; STRchive's ">200" is kept. Counting convention: core (GCC)n units only, excluding the interrupted prefix and suffix (inferred from STRipy's interval and the literature ranges; 50.3 cannot be a "normal" count).

## Motifs and interruptions
| Item | Value | Source |
|---|---|---|
| Pathogenic motif | CCG (gene = reference orientation) | seed |
| Reference interruptions | none inside the core; the prefix and suffix are interrupted (TGT, GCA, GCT, CTC, TGC...) | UCSC sequence (this work) |
| Non-canonical motifs in alleles | CGG/CCT/GTG/CAG/CTG reported | seed `notes.details` (PMID 35245110, 34111553) |

## Assays and callers
RP-PCR sizes alleles to about 80 repeats. Southern blot sizes full mutations and reads methylation with NotI (PMID 34282157). Long-read targeted sequencing has been used (PMID 35245110). Truth needs repeat length plus a methylation flag.

## Modelling class
**interrupted_str** (segment grammar: fixed prefix 34 bp, variable (GCC)n, fixed suffix 70 bp). Engine features: `sex_dependent_copy_number` (hemizygous males), `methylation` (allele attribute: full mutation = methylated), `mosaicism` (seed tags somatic_instability, maternal_expansion), `segment_grammar`.

## Gaps
- No allele-sequence data on whether expanded alleles keep pure GCC runs.
- The methylation threshold in repeat units is not stated numerically (only "full mutation >200").

## Unverified
- STRipy normal 6-25 traces to Knight 1993 (inferred, not opened).
- Whether STRchive's 4-39 counts the core or the whole block. I inferred the core.
