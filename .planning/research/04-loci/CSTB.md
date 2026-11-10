# CSTB dodecamer VNTR (EPM1 / Unverricht-Lundborg disease)

Summary (<=10 lines):
- 12-bp GC-rich minisatellite. Gene orientation CCCCGCCCCGCG, reference orientation CGCGGGGCGGGG. It sits in the CSTB promoter/5' region on the minus strand of chr21q22.3.
- Reference (hg19, hg38, T2T-CHM13) = **3 pure copies**. Normal is 2-3, a premutation zone of 12-17 is unstable and clinically uncharacterised, and pathogenic is >=30 (typically about 30-80, STRchive max 125). Repeat sizes 4-11 and 18-29 have not been observed (GeneReviews NBK1142).
- Autosomal recessive loss of function: biallelic expansion, or expansion in trans with a CSTB SNV/indel. Expansion lowers CSTB mRNA to 5-10% of normal.
- Repeat model = **one self-transitioning state**, a pure-STR-like VNTR. There are no reported internal interruptions (unverified: no allele-sequence study found). Length is strongly bimodal with an empty gap. The length model must be a mixture, not a geometric distribution.
- STRchive region (0-based 43776442-43776479) includes 1 extra flanking G. Corrected pure-repeat span, hg38 0-based: [43776443, 43776479).
- T2T-CHM13 differs from hg38 by a SNV 1 bp outside the repeat (A in hg38, G in CHM13). The pack flank must allow it.
- Expansions (>=360 bp of ~80% GC) cannot be sized by short reads. They need long-read sequencing, Southern blot or expansion-specific PCR.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene | CSTB (cystatin B) | GeneFoundry hgnc_resolve_symbol |
| HGNC | HGNC:2482 | GeneFoundry HGNC |
| MANE Select | NM_000100.4 / ENST00000291568.7 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P04080 | GeneFoundry HGNC |
| OMIM gene | 601145 | HGNC, STRchive |
| Strand | minus | STRchive `gene_strand`; consistent with sequence orientation |
| Region | 5' UTR (STRchive) / "Promoter" (STRipy) / "~70 nt upstream of the transcription start site nearest the 5' end" (Lalioti 1997, PMID 9126745) | Sources disagree. The labels depend on which transcript model is used. HGVS in GeneReviews (c.-190_-179, relative to NM_000100.4) puts it upstream of the CDS |
| STRchive ID | EPM1_CSTB, evidence "Definitive" | STRchive |

## Coordinates
| Build | STRchive (0-based half-open) | STRipy (1-based) | **Recommended pure 3x12 span (0-based half-open)** | Verified |
|---|---|---|---|---|
| hg19 | chr21:45196323-45196360 | chr21:45196324-45196360 | chr21:45196324-45196360 | yes, UCSC sequence |
| hg38 | chr21:43776442-43776479 | chr21:43776443-43776479 | chr21:43776443-43776479 | yes |
| T2T-CHM13v2.0 | chr21:42132054-42132091 | chr21:42132055-42132091 | chr21:42132055-42132091 | yes (UCSC hs1) |

Reference sequence of the recommended span (plus strand, identical in all three builds):
`CGCGGGGCGGGG CGCGGGGCGGGG CGCGGGGCGGGG`. Its reverse complement in gene orientation is `CCCCGCCCCGCG` x3.
The STRchive/STRipy interval adds the base before the span (plus-strand `G`). Phasing is ambiguous: `GCGCGGGGCGGG` x3 + `G` is an equally valid parse. That is why tools disagree by 1 bp.

Flanks (plus strand, 50 bp):
- left (hg19 = hg38 = CHM13): `TTGGCTTCGGAGTCCCCTGCGGGGTCGCGGTGGCCCCGCAAGAAGGGACG`
- right hg19/hg38: `AACCTGGCCACCACTCGCCGCAGGCTGGGTCTCCGCGCCCAGCGCTGGTG`
- right CHM13: `AGCCTGGCCACCACTCGCCGCAGGCTGGGTCTCCGCGCCCAGCGCTGGTG` (SNV at hg38 chr21:43776480, 1-based, A>G. rsID unverified).

## Repeat structure
- Unit alphabet: one unit, U = CCCCGCCCCGCG (gene orientation). GeneReviews writes it CCC-CGC-CCC-GCG (NBK1142, Tables 8-9).
- Interruptions / unit variants: none reported in GeneReviews, STRchive (`interruption_*` empty) or STRipy. Whether expanded alleles carry internal variants is unknown (unverified). Their sequence has not been resolved in the sources I accessed.
- Conserved prefix/suffix: none in the repeat sense. The flanks are GC-rich promoter (Sp1-type elements). Lalioti 1999 (PMID 10441345) showed that the expansion changes the spacing of promoter elements, which is part of the mechanism.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Unverricht-Lundborg disease, progressive myoclonus epilepsy type 1 (EPM1) | STRchive, GeneReviews NBK1142 |
| OMIM / MONDO | OMIM 254800 / MONDO:0009698 | STRchive; GeneFoundry mondo_resolve_disease |
| Validity | ClinGen Definitive (AR), Epilepsy GCEP, 2020-06-16; GenCC strongest Definitive (4 submitters) | GeneFoundry clingen/gencc |
| Inheritance | AR. Most disease alleles are expansions. Lalioti 1997 found point mutations in only 14% of 58 alleles, so expansions are about 86% (inferred). The remaining alleles are SNVs/indels in trans | PMID 9126745 |
| Mechanism | LoF. CSTB mRNA reduced to 5-10% (Joensuu 2007, PMID 17003839) | GeneReviews NBK1142:0029 |
| Onset | 6-16 y (Kälviäinen 2008, PMID 18325013); typical 6-15 (GeneReviews) | STRchive |
| Length-onset | STRchive tags `length_affects_onset`, `length_affects_severity`. Lalioti 1998 (PMID 9529356) found **no** correlation between expansion size and onset | Sources disagree; this matters only for phenotype simulation, not the sequence |
| Instability | No substantial somatic instability. Germline transmissions show both expansions and contractions, with no anticipation. Premutations of 12-17 are markedly unstable on transmission | GeneReviews NBK1142:0030; PMID 9126745 |
| Prevalence | Finland 2-4/100,000 (1 in 20,000 in Lalioti 1997); high in Tunisia, Algeria, Morocco | STRchive / GeneReviews |

## Ranges (unit = 12-mer copies)
| Source | Normal | Premutation / uncertain | Pathogenic | Notes |
|---|---|---|---|---|
| GeneReviews NBK1142 (2020) | 2-3 | 12-17 (uncertain significance) | >=30 (full penetrance) | 4-11 and 18-29 not observed |
| STRchive | 2-3 | null (12-17 in free text) | 30-125 | |
| STRipy | 2-3 | - | >=30 | |
| Lalioti 1997 (PMID 9126745) | 2 or 3 | 12-17 premutation | >60 | |
| Lafrenière 1997 (PMID 9054946) | 3 | - | ~50-75 (600-900 bp inserts) | as summarised by STRipy |
| Lalioti 1998 (PMID 9529356) | - | - | ~30-75 | |
| STRipy population table (all superpopulations, n=5003 alleles; dataset presumably 1000 Genomes, unverified) | 2: 2412, 3: 2577, 4: 7, 5: 3 | - | 24: 1, 25: 1, 26: 1, 27: 1 | The 24-27 calls are probably short-read-capped estimates of carriers' expanded alleles (inferred) |

Ancestry: the 2:3 ratio varies (EAS 72% 2-copy, EUR 32% 2-copy, from the STRipy table). Expansions are enriched in Finnish and North African founder populations.
**Choice:** normal {2,3} with the STRipy ancestry-specific frequencies. Rare normal {4,5}. Premutation 12-17. Pathogenic 30-125, mode about 40-75. Unobserved gaps get zero probability.

## Variant catalog
| Variant | Type | Position rule | Class | Source |
|---|---|---|---|---|
| (CCCCGCCCCGCG)n, n >= 30 | expansion | whole body | pathogenic (in trans with another pathogenic allele) | GeneReviews |
| n = 12-17 | expansion | whole body | uncertain / premutation | GeneReviews |
| CSTB SNV/indels in trans (e.g. splice and nonsense). The exact common variants are not verified here (Joensuu 2008 lists them) | SNV/indel outside the repeat | CDS/splice | pathogenic | GeneReviews; PMID 17003839 |
| c.-48_-36del13 (VCV000671988), c.-36_-24del13 (VCV000208407) | small deletions in the 5' UTR near the repeat | flank | (likely) benign | ClinVar via GeneFoundry |

HGVS: GeneReviews writes `NM_000100.4:c.-179_-190CCCCGCCCCGCG[n]`, with the coordinates inverted. My sequence-based estimate from the ClinVar c.-48 anchor puts the tract at about c.-210_-175 (unverified; check with VariantValidator before using HGVS in the pack).

## Assays and callers
- Clinical: conventional PCR only for normal alleles; an apparent homozygote needs reflex testing. Expansion PCR (Joensuu 2007) or Southern blot (Lalioti 1997). Exact sizing is "not necessary clinically" (GeneReviews Table 9 note 4).
- Short reads: ExpansionHunter. The STRchive catalog defines `(CGCGGGGCGGGG)*` at chr21:43776442-43776479 (`data/catalogs/STRchive-disease-loci.hg38.expansionhunter.json`), and STRipy has a catalogue creator. Expanded alleles (>=360 bp) exceed the read length, so EH calls them from in-repeat reads (IRR). Extreme GC causes coverage dropout (inferred, typical of 80%-GC targets).
- Long reads: TRGT (STRchive TRGT BED, `MOTIFS=CGCGGGGCGGGG`), straglr, LongTR, ATaRVa, strkit catalogs in STRchive `data/catalogs/`.
- Simulator relevance: amplicon length bias is large (normal allele out-competes the expansion: GeneReviews Table 9 note 1). This is a direct use case for tralala's length-dependent amplicon bias.

## Calibration data
- Exists: population length distributions (STRipy per superpopulation; gnomAD STR page https://gnomad.broadinstitute.org/short-tandem-repeat/CSTB, not inspected); expansion size ranges from about 4 cohort papers.
- Missing: any sequence-resolved expanded allele (interruption content unknown); per-allele size distributions for expansions (only ranges published); mutation-rate data for premutation-to-expansion transitions.

## Draft locus pack
```yaml
id: CSTB_EPM1
identity:
  gene: CSTB
  hgnc: HGNC:2482
  mane_select: NM_000100.4   # ENST00000291568.7
  strand: "-"
  disease: {name: "Unverricht-Lundborg disease (EPM1)", omim: "254800", mondo: "MONDO:0009698", inheritance: AR}
coordinate_convention: bed_0based_half_open
coordinates:
  hg19:   {chrom: chr21, start: 45196324, end: 45196360}
  hg38:   {chrom: chr21, start: 43776443, end: 43776479}
  chm13:  {chrom: chr21, start: 42132055, end: 42132091}
orientation: gene          # units below written in gene orientation; engine reverse-complements to plus strand
flanks:                    # plus strand
  left:  TTGGCTTCGGAGTCCCCTGCGGGGTCGCGGTGGCCCCGCAAGAAGGGACG
  right: AACCTGGCCACCACTCGCCGCAGGCTGGGTCTCCGCGCCCAGCGCTGGTG   # chm13: 2nd base G
unit_alphabet:
  U: CCCCGCCCCGCG
structure:
  prefix: []
  body: {states: [U]}
  suffix: []
transitions:               # pure single-state chain
  U: {U: 1.0}
count_convention: "number of 12-mer copies"
length_model:
  type: mixture
  components:
    - {label: normal, weight_by_ancestry: {EUR: 1.0}, dist: categorical, values: {2: 0.32, 3: 0.68}}   # STRipy EUR 318/681 (rare 4: 3/1003 omitted)
    - {label: normal_rare, dist: categorical, values: {4: 0.7, 5: 0.3}}
    - {label: premutation, dist: uniform_int, min: 12, max: 17}
    - {label: pathogenic, dist: truncated_normal, mean: 55, sd: 15, min: 30, max: 125}   # ponytail: shape inferred from ranges only
  forbidden: [[6, 11], [18, 29]]
  thresholds: {normal_max: 3, uncertain: [12, 17], pathogenic_min: 30}
variants:
  - {id: expansion, kind: length, rule: "n>=30", class: pathogenic, zygosity_rule: "biallelic or in trans with CSTB LoF"}
  - {id: premutation, kind: length, rule: "12<=n<=17", class: uncertain}
  - {id: chm13_flank_snv, kind: snv, build: hg38, pos_1based: 43776480, ref: A, alt: G, class: benign_reference_difference}
assay:
  pcr_normal: {max_detectable_units: "~17 (inferred)", allele_dropout_of_expansion: true}
  expansion_pcr: {ref: "PMID:17003839"}
  southern: {ref: "PMID:9126745"}
protein_consequence: none   # non-coding; expression effect only (5-10% mRNA)
provenance:
  identity: "GeneFoundry HGNC (HGNC:2482, MANE); STRchive commit 84a798a3"
  disease: "STRchive; GeneFoundry MONDO; ClinGen CGGV 2926506c (Definitive AR)"
  coordinates: "STRchive start+1 (pure span), verified by UCSC getData hg19/hg38/hs1 on 2026-11-10"
  flanks: "UCSC getData 2026-11-10"
  unit_alphabet: "GeneReviews NBK1142 Tables 8-10; STRchive pathogenic_motif_gene_orientation"
  transitions: "(inferred) no interruptions reported anywhere"
  length_model.normal: "STRipy population table (stripy.org/database/CSTB)"
  length_model.premutation: "PMID:9126745; GeneReviews NBK1142"
  length_model.pathogenic: "PMID:9529356 (30-75), STRchive max 125; shape (inferred)"
  length_model.forbidden: "GeneReviews NBK1142:0001"
  variants: "GeneReviews NBK1142; UCSC hg38 vs hs1 comparison"
  assay: "GeneReviews NBK1142 Tables 7-9"
```

## Gaps
- No sequence-resolved expanded alleles found, so internal interruptions are unknown. The single-state model is an assumption.
- HGVS c. coordinates of the tract are not verified (GeneReviews numbering is inverted; my estimate is about c.-210_-175).
- The source dataset behind STRipy's population table is not confirmed (likely 1000 Genomes). The 24-27 allele calls are unexplained.
- rsID of the CHM13 flank SNV is not looked up.
- The common CSTB point variants found in trans were not enumerated from a primary source.
- The pathogenic size distribution shape is inferred from ranges; no per-allele data.
- gnomAD STR page not inspected (GeneFoundry gnomAD has no STR endpoint that I found).

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/EPM1_CSTB.overlay.json](overlays/EPM1_CSTB.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
