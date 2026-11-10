# HTT (Huntington disease) locus research

**Summary**
- HTT (HGNC:4851), plus strand, coding exon 1 of MANE Select ENST00000355072 / NM_001388492.1. The CAG tract starts at codon 18 (Q18).
- Canonical structure: `(CAG)n CAA CAG CCG CCA (CCG)m CCT CCT`, which encodes polyQ (n+2) followed by polyP. The reference alleles differ by build: hg19/hg38 have n=19 CAG; T2T-CHM13 has n=28, which is in the intermediate range (27-35). All three builds were verified by sequence. m=7 in all three.
- Interruption variants are cis-modifiers. They do not change length.
  - CAG LOI: CAA→CAG.
  - CCG LOI: CCA→CCG.
  - CAG-CCG LOI: both changes.
  - DOI: duplicated CAA-CAG, which delays onset.
  LOI makes onset about 9.5-12.5 years earlier and is enriched in symptomatic 36-39 carriers (32.2% vs 1.02% of all HD). Fragment assays under-count pure CAG by 2 when LOI is present.
- Disease: HD, MONDO:0007739, OMIM 143100, AD, ClinGen Definitive. Ranges (all sources agree): ≤26 normal, 27-35 intermediate, 36-39 reduced penetrance, ≥40 full penetrance, >60 juvenile onset. Expansion is mostly paternal.
- Formalism impact: (1) an ordered-segment grammar with *categorical literal segments* (the interruption block and the CCA/CCG block); (2) truth must store three length definitions: pure CAG, polyQ, and assay-reported; (3) protein consequence (polyQ/polyP length) is real here.
- Callers: ExpansionHunter and TRGT both hard-code `CAACAG` between the CAG and CCG tracts, so LOI and DOI alleles are a natural benchmark failure mode (inferred, untested).
- Main gaps: LOI/DOI and CCG allele frequencies per ancestry in the general population; the joint CAG×CCG×LOI haplotype distribution; primer coordinates.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | HTT, huntingtin, 4p16.3 | GeneFoundry hgnc_resolve_symbol |
| HGNC | HGNC:4851 | GeneFoundry HGNC |
| OMIM gene | 613004 | STRchive; STRipy |
| MANE Select | ENST00000355072 / NM_001388492.1 | Ensembl REST (mane=1), 2026-11-10. Older literature uses other RefSeq IDs; not checked |
| Strand | plus | Ensembl; STRchive |
| Location | Coding exon 1. hg38 exon 1 = chr4:3074681-3075088 (1-based). CDS starts at 3074826. The 17 codons before the CAG tract are `ATG GCG ACC CTG GAA AAG CTG ATG AAG GCC TTC GAG TCC CTC AAG TCC TTC` (MATLEKLMKAFESLKSF), so the first CAG is codon 18 | Ensembl MANE; translation of the verified left flank (this work) |

## 2. Coordinates (0-based half-open)

| Source | hg19 | hg38 | T2T-CHM13 (hs1) | Content |
|---|---|---|---|---|
| STRchive | chr4:3076603-3076660 | chr4:3074876-3074933 | chr4:3073603-3073687 | CAG tract only |
| STRipy | chr4:3076603-3076660 | chr4:3074876-3074933 | chr4:3073603-3073687 | CAG tract only |
| ExpansionHunter | 4:3076603-3076660 + 4:3076666-3076693 | chr4:3074876-3074933 + chr4:3074939-3074966 | none | `(CAG)*CAACAG(CCG)*`. The second region `CCGCCA(CCG)7` = 27 bp |
| TRGT | none | chr4:3074876-3074966 | none | `(CAG)nCAACAG(CCG)n` |
| **Chosen body** | chr4:3076603-3076693 | chr4:3074876-3074966 | chr4:3073603-3073720 | CAG tract through the end of (CCG)7. The CHM13 end was derived (+33 bp past the CAG tract) and verified by sequence |

Verified body sequences (UCSC getData/sequence):
- hg19 = hg38: `(CAG)19 CAA CAG CCG CCA (CCG)7`
- CHM13: `(CAG)28 CAA CAG CCG CCA (CCG)7`

Flanks are identical across the builds:
- left 80: `GGGACTGCCGTGCCGGGCGGGAGACCGCCATGGCGACCCTGGAAAAGCTGATGAAGGCCTTCGAGTCCCTCAAGTCCTTC`
- right 80: `CCTCCTCAGCTTCCTCAGCCGCCGCCGCAGGCACAGCCGCTGCTGCCTCAGCCGCAGCCGCCCCCGCCGCCGCCCCCGCC`

The right flank holds further CCG/CAG-like codons (`CAG CCG CCG CCG CAG`), which make the 3' anchor partly repetitive (inferred). STRchive `ref_copies` = 21.3 for hg38. That equals polyQ = 19 CAG + CAA + CAG; I take this to mean STRchive counts glutamine codons, not pure CAG (inferred).

## 3. Repeat structure and interruption variants

| Element | Canonical | Variants | Source |
|---|---|---|---|
| CAG tract | (CAG)n | length; somatic and germline expansion | GeneReviews NBK1305 |
| Interruption block | `CAA CAG` | **CAG LOI**: `CAG CAG` (penultimate CAA lost). **DOI**: `CAA CAG CAA CAG` | Wright 2019 PMID 31104771; GeneReviews NBK1305:0016/0017 |
| Pro block | `CCG CCA` | **CCG LOI**: `CCG CCG` | Dawson 2024 PMID 39140258; GeneReviews |
| Combined | none | **CAG-CCG LOI**: both lost, giving pure (CAG)n+2 and (CCG)m+2. This is the most common LOI | GeneReviews NBK1305:0016 |
| CCG tract | (CCG)7 | Normal chromosomes (n=205): 7 = 67%, 9 = 2%, 10 = 30%, 11 = 0.5%, 12 = 0.5%. HD chromosomes (n=113): 7 = 93%, 10 = 7% | Andrew 1994 PMID 8162053 |
| Downstream | `CCT CCT CAG CTT CCT CAG CCG CCG CCG CAG ...` | none | sequence (this work) |

Frequencies:
- Canonical `(CAG)n-CAA-CAG` is found on >95% of alleles; pure `(CAG)n` on about 1% (GeneReviews NBK1305:0019; Ciosi 2019 PMID 31607598; GeM-HD 2019 PMID 31398342; Wright 2019).
- LOI in 1.02% of symptomatic HD and 32.2% of symptomatic 36-39 carriers (Findlay Black 2020 PMID 32741964).
- Enrichment by CAG length: 66.7% at 37, 45% at 38, 20% at 39 (Dawson 2024, via GeneReviews).
- Variant frequencies are ancestry-specific (Dawson 2024 abstract). No numbers were retrieved.

All interruption variants are synonymous at the codon level (CAA/CAG = Gln, CCA/CCG = Pro). Effects run through the length of the uninterrupted CAG tract and its somatic instability, not through the protein (Wright 2019). DOI adds 2 codons, so polyQ goes up by 2 (inferred from the sequence).

## 4. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Huntington disease | GeneFoundry MONDO |
| MONDO / OMIM | MONDO:0007739 / 143100 | GeneFoundry mondo_resolve_disease (OMIM:143100) |
| ClinGen | "ClinGen Gene-Disease Validity: HTT — MONDO:0007739 — Definitive (AD), curated by General Gene Curation Expert Panel, classified 2021-11-08T19:39:55.489Z. https://search.clinicalgenome.org/kb/gene-validity/CGGV:assertion_617c18ee-9476-4bc0-b403-20bc55150c7c-2021-11-08T193955.489Z" | ClinGen via GeneFoundry |
| Inheritance | AD. Homozygotes transmit to all offspring | GeneReviews NBK1305:0047 |
| Mechanism | Mainly gain of function of the polyQ protein. Somatic CAG expansion drives timing. Trans modifiers in DNA repair (FAN1, MSH3, MLH1, PMS1, PMS2, LIG1) | STRchive; GeneReviews NBK1305:0017; GeM-HD 2019 |
| Onset | Typical 35-44, range 1-85. >60 CAG associated with onset before 20 | STRchive citing GeneReviews |
| Penetrance | 36-39: reduced, and asymptomatic carriers are common. ≥40: complete within a normal lifespan. LOI raises penetrance in 36-39 | GeneReviews NBK1305:0019 |
| LOI effect | Onset 20.4 y earlier than expected from diagnosed CAG, or 9.5 y after correcting the 2-CAG under-count (Findlay Black 2020). CAG-CCG LOI and CCG LOI about 12.5 y earlier, with faster TMS progression (Dawson 2024). DOI: later onset (Wright 2019) | PMIDs 32741964, 39140258, 31104771 |
| Germline instability | Expansion mostly paternal; >7-CAG jumps almost only paternal. Contraction more often maternal. Intermediate alleles expand mainly through the paternal line | GeneReviews NBK1305:0046/0047/0058 |
| Somatic instability | Expanded alleles are somatically unstable | GeneReviews NBK1305:0058 |

## 5. Ranges and population data

| Category | GeneReviews (2026-02-12) | STRipy | STRchive | Chosen |
|---|---|---|---|---|
| Normal | ≤26 | 9-26 | 6-26 | ≤26 (simulation floor 6) |
| Intermediate | 27-35 | 27-35 | 27-35 | 27-35 |
| Reduced penetrance | 36-39 | (≥36 pathogenic; 36-39 in the text) | 36-39 (text) | 36-39 |
| Full penetrance | ≥40 | ≥40 (text) | pathogenic 36-250 | ≥40, max 250 |
| Juvenile | >60 | none | >60 | >60 tag |

The sources agree. They differ only in the normal-range floor (6 / 9), which matters only for the sampling floor.

Unit of the count: clinical CAG count = the number of CAG codons before the penultimate CAA, as the assay infers it from canonical structure (GeneReviews NBK1305:0058).

Population lengths (STRipy, 1000 Genomes-derived; percentages computed from STRipy counts):

| Ancestry | Alleles | Mode | 27-35 | ≥36 |
|---|---|---|---|---|
| AFR | 1,289 | 15 | 2.1% | 0.2% |
| AMR | 682 | 17 | 3.1% | 0.3% |
| EAS | 988 | 17 | 0.7% | 0% |
| EUR | 990 | 17 | 2.9% | 0.1% |
| SAS | 961 | 17 | 1.4% | 0% |
| All | 4,909 | 17 | 2.0% | 0.1% |

- GeneReviews (via STRchive): as many as 1 in 400 people carry 36-38 reduced-penetrance alleles. HD prevalence is 9.71-17/100,000 in Europeans vs 0.1-2/100,000 in Africans.
- Ancestry caveat: CCG and LOI frequencies come from cohorts of mainly European ancestry (Andrew 1994, Canadian; Findlay Black 2020). Dawson 2024 reports ancestry differences without numbers in the abstract.

## 6. Variant types and rules

1. CAG length class: normal / intermediate / reduced penetrance / full penetrance / juvenile. The class is based on the *assay-reported* CAG count; the biology depends on pure CAG.
2. Interruption-block class: canonical / CAG LOI / DOI. The Pro-block class is canonical / CCG LOI. The two combine; CAG-CCG LOI = CAG LOI + CCG LOI.
3. CCG tract length: 7 / 9 / 10 / 11 / 12. It affects the accuracy of sizing assays whose amplicons span it (Andrew 1994).
4. Assay mapping:
   - reported_CAG = pure_CAG for canonical alleles.
   - reported_CAG = pure_CAG − 2 for CAG LOI alleles (GeneReviews NBK1305:0058).
   - For amplicons that span the CCG tract, a CCG10 allele adds 3 codons of length. Whether that is mis-assigned to CAG depends on the assay (Andrew 1994; detail not retrieved).
5. Somatic expansion: a length-dependent upward drift per tissue. For simulation this is a mixture or distribution of lengths per sample.
6. Germline: paternal expansion bias (pedigree mode, later).

## 7. Assays and callers

| Assay | Notes | Source |
|---|---|---|
| Conventional PCR + CE | Sizes up to about 115 CAG. An apparent homozygote does not exclude an expansion | GeneReviews NBK1305:0060 |
| Triplet-primed PCR | Detects expansions, does not size them | GeneReviews; Jama 2013 (not checked) |
| Southern blot / long-range PCR | Very large expansions | GeneReviews |
| LOI-detection PCR | Rapid LOI screen | Findlay Black 2020 PMID 32741964 |
| Amplicon sequencing / long reads | Resolve LOI/DOI and CCG | Ciosi 2019; Stevanovski 2022 PMID 35245110; STRchive (PMID 41512049, not checked) |

Primer sequences: not retrieved (gap).

| Caller | HTT model | Benchmark risk |
|---|---|---|
| ExpansionHunter | `(CAG)*CAACAG(CCG)*`, two variants: HTT and HTT_CCG | The literal `CAACAG` is hard-coded, so LOI/DOI alleles are mis-modelled. How the CCG count handles `CCGCCA` is unclear (the EH region includes it) (inferred) |
| TRGT | `(CAG)nCAACAG(CCG)n` over 3074876-3074966 | same literal (inferred) |
| LongTR / STRling / GangSTR | generic single-motif | does not separate LOI |
| Sources | EH `variant_catalog/hg38`; TRGT `pathogenic_repeats.hg38.bed`; PMIDs 31134279, 38168995, 38965568, 36517892, 31194863 | |

## 8. Calibration data for the Markov model

Available:
- CAG length distribution per ancestry (STRipy counts).
- CCG allele frequencies on normal and HD chromosomes (Andrew 1994).
- Canonical vs pure frequency (>95% / ~1%).
- LOI frequency in symptomatic HD and by CAG length in the 36-39 range (Findlay Black 2020; Dawson 2024).
- Paternal expansion bias (qualitative).

Missing:
- LOI/DOI/CCG-LOI frequencies per ancestry in the *general population*.
- Joint haplotype distribution (CAG length × CCG length × interruption class). CCG7 is enriched on HD chromosomes, so the parts are not independent.
- Somatic expansion rates per tissue (literature exists; not retrieved).
- Primer positions, needed for an assay module that reproduces the 2-CAG under-count and the CCG-induced bias.

## 9. How HTT exercises the tralala formalism

- Pure STR: the CAG tract is a one-state self-loop with a length model.
- Interruptions as alternative states: unlike FMR1, the interruptions are *fixed literal blocks at a fixed position* (directly after the CAG tract). The natural encoding is an ordered-segment grammar in which some segments are categorical literal choices:
  `CAG{n} · {CAACAG | CAGCAG | CAACAGCAACAG} · {CCGCCA | CCGCCG} · CCG{m}`.
  A first-order chain could emit this only through position-dependent states. Segments are the clean construct, the same one RFC1 and FMR1 need.
- Motif replacement: not used.
- Multiple length definitions: the truth manifest must store pure_CAG, polyQ (= CAG+CAA codons before the first CCG) and assay_reported_CAG separately. Benchmarks that score callers against "CAG count" must state which one.
- Build-dependent baseline: hg38 reference = 19 CAG (normal); CHM13 = 28 CAG (intermediate). A simulator that writes "reference allele" as a negative control produces an intermediate allele on CHM13.
- Protein consequence: polyQ and polyP lengths are derivable from the sequence. This is the first locus pack where `protein_consequence` is non-empty.
- Somatic mosaicism: the same mixture construct as FMR1.

## 10. Draft locus pack (YAML)

```yaml
id: HTT_HD
identity:
  gene: HTT
  hgnc_id: "HGNC:4851"
  mane_select: {ensembl: ENST00000355072, refseq: NM_001388492.1}
  gene_strand: "+"
  region: coding_exon_1
  first_repeat_codon: 18
  diseases:
    - {name: Huntington disease, mondo: "MONDO:0007739", omim: "143100", inheritance: AD}
coordinates:                     # 0-based half-open; body = CAG tract .. end of (CCG)m
  hg19: {chrom: chr4, start: 3076603, end: 3076693, ref: {cag: 19, interruption: canonical, pro_block: canonical, ccg: 7}}
  hg38: {chrom: chr4, start: 3074876, end: 3074966, ref: {cag: 19, interruption: canonical, pro_block: canonical, ccg: 7}}
  chm13v2: {chrom: chr4, start: 3073603, end: 3073720, ref: {cag: 28, interruption: canonical, pro_block: canonical, ccg: 7}}
flanks:
  left:  GGGACTGCCGTGCCGGGCGGGAGACCGCCATGGCGACCCTGGAAAAGCTGATGAAGGCCTTCGAGTCCCTCAAGTCCTTC
  right: CCTCCTCAGCTTCCTCAGCCGCCGCCGCAGGCACAGCCGCTGCTGCCTCAGCCGCAGCCGCCCCCGCCGCCGCCCCCGCC
  identical_across_builds: true
unit_alphabet: [CAG, CAA, CCG, CCA]
structure:
  prefix: flanks.left
  body:
    - {segment: cag_tract, unit: CAG, length: length_model.cag}
    - {segment: interruption_block, choice: {canonical: CAACAG, cag_loi: CAGCAG, doi: CAACAGCAACAG}, prior: priors.interruption}
    - {segment: pro_block, choice: {canonical: CCGCCA, ccg_loi: CCGCCG}, prior: priors.pro_block}
    - {segment: ccg_tract, unit: CCG, length: length_model.ccg}
  suffix: flanks.right
length_model:
  cag:
    population:                 # STRipy counts, 1000 Genomes-derived
      ALL: {dist: empirical_counts, source: STRipy HTT, mode: 17}
      AFR: {mode: 15}
      AMR: {mode: 17}
      EAS: {mode: 17}
      EUR: {mode: 17}
      SAS: {mode: 17}
    floor: 6
    max: 250
    categories:
      normal: [6, 26]
      intermediate: [27, 35]
      reduced_penetrance: [36, 39]
      full_penetrance: [40, 250]
      juvenile_tag: [61, 250]
  ccg:
    general_population: {7: 0.67, 9: 0.02, 10: 0.30, 11: 0.005, 12: 0.005}
    hd_chromosomes: {7: 0.93, 10: 0.07}
priors:
  interruption: {canonical: 0.95, cag_loi: null, doi: null}        # >95% canonical; rest unknown
  pro_block: {canonical: null, ccg_loi: null}
  pure_cag_any_loi_total: 0.01
  conditional_on_symptomatic_36_39: {any_loi: 0.322}
  joint_haplotype: null                                             # gap: CAG x CCG x LOI
variants:
  - {id: normal_hg38_like, alleles: [{cag: 19}, {cag: 17}]}
  - {id: intermediate, alleles: [{cag: 30}, {cag: 17}]}
  - {id: reduced_penetrance_canonical, alleles: [{cag: 38}, {cag: 17}]}
  - {id: reduced_penetrance_cag_ccg_loi, alleles: [{cag: 38, interruption: cag_loi, pro_block: ccg_loi}, {cag: 17}]}
  - {id: full_penetrance, alleles: [{cag: 44}, {cag: 18}]}
  - {id: full_penetrance_doi, alleles: [{cag: 44, interruption: doi}, {cag: 18}]}
  - {id: juvenile, alleles: [{cag: 75}, {cag: 17}]}
  - {id: ccg10_near_cutoff, alleles: [{cag: 35, ccg: 10}, {cag: 17}]}
  - {id: somatic_mosaic, mixture: [{allele: {cag: 45}, fraction: 0.7}, {allele: {cag: 50}, fraction: 0.2}, {allele: {cag: 60}, fraction: 0.1}]}
assay:
  fragment_pcr:
    max_sizable_cag: 115
    reported_cag: "pure_cag - (2 if interruption == cag_loi else 0)"
    ccg_bias: placeholder        # depends on primer placement; gap
  tp_pcr: {output: expansion_presence}
protein_consequence:
  polyq_length: "count(CAG|CAA codons) from codon 18 to first CCG"
  polyp_length: "count(CCG|CCA|CCT codons) in pro_block + ccg_tract + downstream CCTCCT"
  frame_check: body_length_mod_3 == 0
provenance:
  identity.hgnc_id: GeneFoundry hgnc_resolve_symbol HTT
  identity.mane_select: Ensembl REST mane=1 (2026-11-10)
  identity.first_repeat_codon: Ensembl CDS start 3074826 + translation of verified flank (this work)
  identity.diseases: GeneFoundry MONDO; ClinGen CGGV:assertion_617c18ee (Definitive AD)
  coordinates: STRchive/STRipy CAG start; EH/TRGT CCG end; CHM13 end derived and verified by UCSC getData/sequence
  coordinates.*.ref: parsed from verified sequence (this work)
  flanks: UCSC getData/sequence, identical across builds
  structure.interruption_block: Wright 2019 PMID 31104771; GeneReviews NBK1305:0016/0017/0058
  structure.pro_block: Dawson 2024 PMID 39140258; GeneReviews NBK1305:0016
  length_model.cag.population: STRipy HTT page
  length_model.cag.categories: GeneReviews NBK1305:0060/0019; max 250 from STRchive
  length_model.ccg: Andrew 1994 PMID 8162053 (n=205 normal, 113 HD chromosomes)
  priors.interruption.canonical: GeneReviews NBK1305:0019 (>95%)
  priors.pure_cag_any_loi_total: GeneReviews NBK1305:0019 (~1%)
  priors.conditional_on_symptomatic_36_39: Findlay Black 2020 PMID 32741964
  assay.fragment_pcr: GeneReviews NBK1305:0058/0060
  protein_consequence: codon translation of reference sequence (inferred, standard genetic code)
```

## Gaps
- No general-population LOI, DOI or CCG-LOI frequencies per ancestry. Dawson 2024 has ancestry data in the full text (not retrieved).
- No joint CAG×CCG×interruption haplotype distribution. The parts are treated as independent, which is known to be wrong for CCG7 on HD chromosomes.
- Primer positions and amplicon design for fragment assays were not retrieved, so `ccg_bias` is a placeholder.
- Somatic expansion rates and tissue distributions were not retrieved.
- How ExpansionHunter and TRGT actually behave on LOI/DOI alleles is untested. This is a hypothesis for benchmarking.
- The ancestry of the Andrew 1994 cohort is assumed to be mostly European (unverified).
- STRchive's long-read reference (PMID 41512049) and the claimed 21-35 CAG brain-structure effects were not checked.
- Not checked: whether earlier literature used a different RefSeq transcript, which would matter for HGVS mapping.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/HD_HTT.overlay.json](overlays/HD_HTT.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
