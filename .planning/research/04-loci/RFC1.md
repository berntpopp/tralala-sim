# RFC1 (CANVAS) locus research

**Summary**
- RFC1 (HGNC:9969), minus strand, intron 2 of MANE Select ENST00000349703 / NM_002913.5. The repeat is at the 3' end of an AluSx3 poly(A) tail. Reference allele is (AAAAG)11 in hg19, hg38 and T2T-CHM13; all three builds verified by sequence retrieval.
- This is the motif-replacement locus. Pathogenicity depends mainly on *which* motif is present, and length matters second. Benign alleles: (AAAAG)11, (AAAAG)exp, (AAAGGG)exp, (AAGAG)exp. Pathogenic in the biallelic state: (AAGGG)exp (most common), (ACAGG)exp, (AGGGC)exp, and the Maori (AAAGG)10-25(AAGGG)exp(AAAGG)4-6 configuration. Penetrance is size-dependent for (AAAGG)exp, which can be pathogenic above about 500-600 repeats.
- Disease is CANVAS, MONDO:0044720, OMIM 614575. Inheritance is autosomal recessive (ClinGen Definitive, 2024-10-09). Onset is typically 36-52 years.
- Pathogenic AAGGG size: GeneReviews (2026-09) gives 250 to >2,000 repeats with reduced penetrance below 250. STRchive and STRipy give ≥400. I chose GeneReviews and keep the other two as alternatives.
- Formalism impact: this locus needs an allele-level discrete state ("motif class") above the within-allele Markov chain. Each class has its own one-state or few-state chain and its own length model. Complex classes (Maori, AGAGG/AAAGG compounds) are ordered segments, each a self-transitioning state.
- Assays: flanking PCR, RP-PCR per motif, Southern blot, long reads, optical genome mapping. Callers: ExpansionHunter ((AARRG)*), TRGT (multi-motif), LongTR, STRling, GangSTR, ExpansionHunter Denovo.
- Main gaps: per-ancestry motif-class frequencies with long-read validation; interruption positions inside expanded AAGGG tracts; length distributions per class.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | RFC1, replication factor C subunit 1, 4p14 | GeneFoundry hgnc_resolve_symbol (HGNC:9969) |
| HGNC | HGNC:9969 | GeneFoundry HGNC |
| OMIM gene | 102579 | STRchive `omim_gene`; STRipy page |
| MANE Select | ENST00000349703 / NM_002913.5 | Ensembl REST lookup (mane=1), 2026-11-10 |
| Gene strand | minus (-1) | Ensembl REST; STRchive `gene_strand` |
| Repeat location | Intron 2 of MANE transcript (hg38 intron 2 = chr4:39345477-39351347, 1-based) | computed from Ensembl exon coordinates; STRchive `location_in_gene: Intron 2` |
| Genomic context | Poly(A) tail of an AluSx3 element | Cortese 2019, PMID 30926972; Rafehi 2019, PMID 31230722. The left flank matches the Alu 3' consensus `...GCACTCCAGCCTGGGCAACAGAGCAAGACTC...` (inferred, by eye) |

## 2. Coordinates (0-based half-open, BED style)

All three builds were checked with the UCSC API (`getData/sequence`, genomes hg19, hg38 and hs1 = T2T-CHM13v2.0). The 80 bp flanks are byte-identical across the builds.

| Source | hg19 | hg38 | T2T-CHM13 (hs1) | Interval content |
|---|---|---|---|---|
| STRchive `STRchive-loci.json` (main, 2026-11-10) | chr4:39350044-39350103 | chr4:39348424-39348483 | chr4:39318077-39318136 | (AAAAG)11 + AAAA (59 bp) |
| ExpansionHunter catalog (master) | 4:39350044-39350099 | chr4:39348424-39348479 | none | (AAAAG)11 exactly (55 bp) |
| TRGT `pathogenic_repeats.hg38.bed` | none | chr4:39348424-39348479 | none | (AAAAG)11 |
| STRipy locus page | chr4:39350044-39350105 | chr4:39348424-39348485 | chr4:39318077-39318138 ("hs1") | (AAAAG)11 + AAAAAG (61 bp) |
| **Chosen** | chr4:39350044-39350099 | chr4:39348424-39348479 | chr4:39318077-39318132 | (AAAAG)11, verified by sequence in all 3 builds |

I chose the EH/TRGT interval because it holds exactly the whole reference motif units. I derived the CHM13 end coordinate (STRchive start + 55), then verified it by retrieving the sequence.

Reference sequence (plus strand = "reference orientation"):
- left 80: `CCTGGGAGGCAGAGGTTGCAGTGAGCCGAGATTGCGCCACTGCACTCCAGTCTGGGCAACAGAGCAAGACTCTGTTTCAA`
- body: `(AAAAG)11`
- right 80: `AAAAAGCATGTTCTAAAGAGAATAGCAACGGTGTAGCTGGAGTATCACTTGATAAAGAGATTATGGGATTATACAGGCAA`

Orientation rule: STRchive, STRipy, EH and GeneReviews write motifs in reference (+) orientation (AAGGG). In gene orientation the same motif is CCCTT (STRchive `pathogenic_motif_gene_orientation`). The pack stores reference orientation plus `gene_strand: "-"`. Literature reports must not be mixed across the two.

Flank caveats: the left flank begins with a poly(A)-adjacent `TTTCAA` and the right flank begins with `AAAAAG`. The body boundary is therefore soft: A-rich sequence continues past both ends. Callers disagree by 4-6 bp for this reason. Unique-mapping anchors start at least about 10 bp out (inferred). Being an Alu flank, the region is multi-mapping for short reads beyond about 100 bp (inferred).

## 3. Repeat structure and motif classes

| Class (ref orientation) | Typical structure | Status | Size data | Source |
|---|---|---|---|---|
| Reference | (AAAAG)9-11 | benign | 11 in all 3 assemblies | GeneReviews NBK564656:0004; this work (sequence) |
| AAAAG-expanded | (AAAAG)exp | benign | 15-200 | GeneReviews NBK564656:0004; STRipy citing Cortese 2019 |
| AAAGGG-expanded (hexamer) | (AAAGGG)exp, may contain AAAAG/AAAGG interruptions | benign | not given | GeneReviews NBK564656:0004; Dominik 2023 PMID 37450567 |
| AAGAG-expanded | (AAGAG)exp | benign | not given | GeneReviews; Dominik 2023 |
| AAAGG-expanded | (AAAGG)exp | size-dependent penetrance | 30-110 usually benign. >600 (or AAAGG/AAGGG two-motif) can be pathogenic. STRchive: controls about 100-380, patients ≥600 | GeneReviews NBK564656:0004; STRchive `details` citing PMID 37450567 |
| **AAGGG-expanded** | (AAGGG)exp, sometimes with AAAGG interruptions | pathogenic (biallelic) | GeneReviews: 250 to >2,000 (max about 4,000), reduced penetrance <250. STRchive: 400-2,750. STRipy: ≥400. 40-1,000 AAGGG seen heterozygous in controls | GeneReviews; STRchive; STRipy; Cortese 2019 |
| ACAGG-expanded | (ACAGG)exp, about 1,000-1,015 | pathogenic; East Asia / Pacific | about 1,000 | Scriba 2020 PMID 33103729; Tsuchiya 2020 PMID 32694621; GeneReviews |
| AGGGC-expanded | pure (AGGGC)exp, or complex with AAGGG/AAAGG interruptions | pathogenic; European | >1,000 | Dominik 2023 PMID 37450567; GeneReviews |
| Maori/Cook Island complex | (AAAGG)10-25 (AAGGG)exp (AAAGG)4-6 | pathogenic | exp not sized in source | Beecroft 2020 PMID 32851396; GeneReviews |
| AGAGG compound | (AAAGG)470(AGAGG)470 | VUS (1 individual) | given | GeneReviews; Dominik 2023 |
| AAGGC compound | (AAGGC)exp(AAGGG)exp >1,000; (AGGGC)750(AAGGC)150 | VUS | given | GeneReviews |
| CAGGG | listed as pathogenic by STRchive only | unclear | none | STRchive `pathogenic_motif_reference_orientation` (unverified elsewhere) |
| Others seen (AAAAA, AAAAC, AACGG, ACAAG, AAGGT, AGGGG, AAAAGG, AAACG, AACAG, GAGGT, ACGGG, AAAAAG, CAAGG) | | unknown significance | | STRchive `unknown_motif_reference_orientation` |

On the "conformational" benign/pathogenic split: Dominik 2023 reports that all pathogenic motifs are predicted to form highly stable G-quadruplexes, and that the benign ones (AAAAG, AAAGGG, AAGAG) are not described that way (PMID 37450567 abstract). G4 propensity explains the split but plays no part in the model. The pack encodes motif identity → significance directly.

Interruptions: STRchive lists none as formal "interruptions". GeneReviews notes imperfect repeats with interruptions, for example AAAGG units inside AAGGG tracts. Dominik 2023 reports AGGGC tracts with AAGGG/AAAGG interruptions. I found no per-position interruption data.

Conserved flanks: Cortese 2019 and Rafehi 2019 report a shared core haplotype for pathogenic alleles (European origin, estimated >25 kya). Scriba 2020 found ACAGG on the same core haplotype. Flanking SNP haplotype is therefore correlated with class. This is not modelled in v1 (gap).

## 4. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Cerebellar ataxia with neuropathy and bilateral vestibular areflexia syndrome (CANVAS); spectrum includes isolated sensory neuronopathy, chronic cough, possibly parkinsonism | GeneFoundry MONDO; STRchive; GeneReviews |
| MONDO | MONDO:0044720 | GeneFoundry mondo_resolve_disease (OMIM:614575 → MONDO:0044720) |
| OMIM | 614575 (STRchive also lists 608088; not verified) | GeneFoundry MONDO xref; STRchive |
| ClinGen | Definitive, AR, Cerebellar Ataxia GCEP, 2024-10-09 | "ClinGen Gene-Disease Validity: RFC1 — MONDO:0044720 — Definitive (AR), curated by Cerebellar Ataxia Gene Curation Expert Panel, classified 2024-10-09T16:00:00.000Z. https://search.clinicalgenome.org/kb/gene-validity/CGGV:assertion_ca97da22-8a5e-47d8-837c-46433ee398a9-2024-10-09T160000.000Z" |
| Inheritance | AR. More than 99% of cases are biallelic expansions; under 1% are compound heterozygous expansion + LoF sequence variant. Pseudodominance occurs because carriers are common | GeneReviews NBK564656:0004/0005/0032 |
| Mechanism | Unknown. LoF is contested: RFC1 mRNA and protein are normal in patient tissue. G4 hypothesis | STRchive `mechanism_detail` (PMIDs 30926972, 39231235); Dominik 2023 |
| Onset | Typical 36-52 years, range 19-76 | STRchive citing GeneReviews |
| Penetrance | Biallelic AAGGG appears highly but not completely penetrant. AAGGG <250 has reduced penetrance. Asymptomatic biallelic carriers exist. MMR polygenic score modifies risk (MSH3 rs245100) | GeneReviews NBK564656:0015; STRchive (PMID 42473260) |
| Intergenerational instability | Small | GeneReviews NBK564656:0032 |

## 5. Ranges and population data. Disagreements

| Quantity | GeneReviews (2026-09-22) | STRchive | STRipy | Chosen |
|---|---|---|---|---|
| Benign | (AAAAG)9-11; AAAAG/AAAGGG/AAGAG exp | benign 0-11 | "Normal 0" (counts AAGGG units) | GeneReviews (motif-based) |
| Intermediate | AAAGG 30-110 benign; >600 can be pathogenic | 11-200 | none | GeneReviews: class `AAAGG_exp` with size-dependent label |
| Pathogenic AAGGG | 250 to >2,000 (<250 reduced penetrance) | 400-2,750 | ≥400 | 250 (GeneReviews, newest and expert-curated). 400 kept as `alt_threshold` |
| Carrier frequency, AAGGG | 8% northern European, 5.3% American, 4.7% East Asian, 2.9% South Asian, 0.7% African (Ibañez 2024, PMID 39354197) | 0.7-4% EUR, 2.24% Han | none | Report both. Ibañez 2024 used short reads, and STRchive (PMID 42473260) reports about 50% false positives for biallelic AAGGG calls from short reads. The 8% figure may be inflated (inferred) |
| Biallelic prevalence | 1:517 to 1:951 | 1/20,000 to 1/625 | none | Not needed by the simulator |

Control motif-class distribution, Cortese 2019 (608 European controls, as quoted by STRipy): (AAAAG)11 75%; (AAAAG)exp 13%; (AAAGG)exp 8% (STRipy says "400-1000 repeats", which conflicts with GeneReviews' "usually 30-110" for AAAGG; unresolved); AAGGG heterozygous 0.7% (4/608). STRipy's population chart (1000 Genomes: AFR 1322, AMR 694, EAS 1008, EUR 1006, SAS 978 alleles) shows only the pathogenic-motif count, which is 0 for all. It cannot be used to calibrate classes. Scriba 2020 reports ACAGG enriched in non-European gnomAD samples (no frequency in the abstract).

Ancestry caveat: every class prior above is European-dominated, except the ACAGG and Maori classes, which are ascertained in patients. The pack therefore has to carry ancestry-keyed class priors, with most cells empty (gap).

## 6. Variant types and position rules

1. Class replacement: the whole (AAAAG)11 tract is replaced by a different motif. In the simulator this is a change of allele class, not a point substitution.
2. Length within a class: geometric or empirical. Pathogenic labels apply only to AAGGG/ACAGG/AGGGC (≥250) and to AAAGG above about 600.
3. Segment order within complex classes: Maori is AAAGG-prefix (10-25) → AAGGG body → AAAGG-suffix (4-6). Compound AAAGG/AGAGG and AGGGC/AAGGC are two segments each.
4. Interruptions inside an expanded tract: AAAGG units inside AAGGG. Frequency and position are unknown (gap).
5. Genotype rule: disease label = both alleles pathogenic (recessive). A pathogenic allele with a benign one = carrier.
6. LoF sequence variants elsewhere in RFC1 (under 1% of cases) are outside the repeat model. A variant catalog could carry them as ordinary SNVs/indels.

## 7. Assays and callers

| Method | What it sees | Source |
|---|---|---|
| Flanking PCR | Amplifies only short alleles. Failure suggests expansion | GeneReviews NBK564656:0007 |
| RP-PCR (motif-specific: AAGGG, AAAAG, AAAGG; extra assays for ACAGG, AGGGC, AGAGG, AAGGC) | Motif presence, sawtooth pattern, no size | GeneReviews; Cortese 2019; Dominik 2023 |
| Southern blot | Size of expansions; used for biallelic confirmation | GeneReviews NBK564656:0006 |
| Long-read (ONT, PacBio) | Motif and size per allele | GeneReviews; Nakamura 2020 PMID 32066831; Erdmann 2023 PMID 36227727; Stevanovski 2022 PMID 35245110 |
| Optical genome mapping | Size | GeneReviews (Facchini 2023) |
| Short-read WGS | Detects motif, cannot size; over-calls biallelic | GeneReviews; STRchive (PMID 42473260) |

Primer sequences: not retrieved. Cortese 2019 Methods holds them (gap).

| Caller | RFC1 handling | Source |
|---|---|---|
| ExpansionHunter v5 catalog | `(AARRG)*` over 39348424-39348479. R = A/G, so it covers AAAAG/AAAGG/AAGGG/AAGAG/AGAGG but **not ACAGG or AGGGC** | Illumina/ExpansionHunter `variant_catalog/hg38`; Dolzhenko 2019 PMID 31134279 |
| TRGT | `MOTIFS=AAAAG,AAAGG,AAGGG,AAGAG,AGAGG,AACGG,GGGAC,AAAGGG,CAGGA,CAAGA`, `STRUC=<RFC1>`. CAGGA is a rotation of ACAGG. AGGGC rotations are absent (GGGAC is a rotation of ACGGG) (inferred) | PacificBiosciences/trgt `repeats/pathogenic_repeats.hg38.bed`; Dolzhenko 2024 PMID 38168995 |
| LongTR | genome-wide long-read TR genotyping | PMID 38965568 |
| STRling | k-mer-based, novel-motif capable | PMID 36517892 |
| GangSTR | short-read length estimation | PMID 31194863 |
| ExpansionHunter Denovo, Straglr, vamos | listed in the literature; locus handling not checked | (unverified) |

## 8. Calibration data for the Markov model

Available:
- Class priors (EUR controls): Cortese 2019 (75/13/8/0.7%); Dominik 2023 (about 10k Genomics England WGS, class counts in the full text, not retrieved).
- AAGGG carrier frequency per superpopulation: Ibañez 2024 (short-read, may be biased).
- Size ranges per class: GeneReviews and STRchive.
- Segment-length ranges for the Maori complex: Beecroft 2020.

Missing:
- Within-class interruption rates and positions (e.g. AAAGG inside AAGGG). Only qualitative.
- Length distributions per class (only ranges). Proposed: log-normal over the GeneReviews ranges until long-read population data (e.g. HPRC/1kGP-ONT via TRGT/LongTR summary tables, not individual genomes) are digested.
- Ancestry-resolved priors for ACAGG and AGGGC classes.
- Haplotype linkage between class and flanking SNPs.

## 9. How RFC1 exercises the tralala formalism

- Level 1, allele class: a categorical draw from `allele_classes` with ancestry-keyed priors. This is the "motif replacement as a separate allele-level state set" case. A first-order chain inside one tract cannot represent "AAAAG×11 *or* AAGGG×1000" sensibly, because the switch happens once per allele, not per unit.
- Level 2, within-class chain: most classes are one-state self-transitioning chains (pure STR). AAGGG-with-AAAGG-interruptions is a two-state chain (AAGGG ⇄ AAAGG) with a low leave probability. Complex classes are ordered segments; each segment is a one-state chain with its own length model, so the grammar is prefix/body/suffix applied *inside* the body.
- Unit length is 5 for most classes and 6 for AAAGGG. Unit length is therefore per-class, not per-locus, and the engine must not assume one period per locus.
- Strand: motifs are stored in reference orientation, with the gene strand recorded for protein/RNA annotation only.
- Truth manifest must record: class id, per-segment motif and count, total bp, disease label per genotype (recessive rule).

## 10. Draft locus pack (YAML)

```yaml
id: RFC1_CANVAS
identity:
  gene: RFC1
  hgnc_id: "HGNC:9969"
  mane_select: {ensembl: ENST00000349703, refseq: NM_002913.5}
  gene_strand: "-"
  region: intron_2
  diseases:
    - {name: CANVAS, mondo: "MONDO:0044720", omim: "614575", inheritance: AR}
coordinates:            # 0-based half-open; body = reference (AAAAG)11
  hg19: {chrom: chr4, start: 39350044, end: 39350099}
  hg38: {chrom: chr4, start: 39348424, end: 39348479}
  chm13v2: {chrom: chr4, start: 39318077, end: 39318132}
motif_orientation: reference_plus_strand
flanks:
  left:  CCTGGGAGGCAGAGGTTGCAGTGAGCCGAGATTGCGCCACTGCACTCCAGTCTGGGCAACAGAGCAAGACTCTGTTTCAA
  right: AAAAAGCATGTTCTAAAGAGAATAGCAACGGTGTAGCTGGAGTATCACTTGATAAAGAGATTATGGGATTATACAGGCAA
  identical_across_builds: true
unit_alphabet: [AAAAG, AAAGG, AAGGG, ACAGG, AGGGC, AAGAG, AGAGG, AAGGC, AAAGGG]
structure:
  prefix: flanks.left
  body: allele_class          # chosen per allele, see allele_classes
  suffix: flanks.right
allele_classes:               # level-1 state set (motif replacement)
  ref_AAAAG:
    segments: [{unit: AAAAG, length: {dist: empirical, support: [9, 11], mode: 11}}]
    significance: benign
  AAAAG_exp:
    segments: [{unit: AAAAG, length: {dist: uniform, min: 15, max: 200}}]
    significance: benign
  AAAGG_exp:
    segments: [{unit: AAAGG, length: {dist: lognormal, p05: 30, p95: 1000}}]
    significance: {by_length: [{max: 500, label: benign}, {min: 501, max: 599, label: uncertain}, {min: 600, label: pathogenic_reduced_penetrance}]}
  AAAGGG_exp:
    segments: [{unit: AAAGGG, length: {dist: lognormal, p05: 50, p95: 500}}]   # placeholder sizes
    significance: benign
  AAGAG_exp:
    segments: [{unit: AAGAG, length: {dist: lognormal, p05: 50, p95: 500}}]     # placeholder sizes
    significance: benign
  AAGGG_exp:
    segments:
      - unit_chain:            # level-2 Markov chain inside the tract
          states: [AAGGG, AAAGG]
          transitions: {AAGGG: {AAGGG: 0.995, AAAGG: 0.005}, AAAGG: {AAGGG: 0.9, AAAGG: 0.1}}  # placeholder
          start: AAGGG
        length: {dist: lognormal, p05: 250, p95: 2000, max: 4000}
    significance: {by_length: [{max: 249, label: pathogenic_reduced_penetrance}, {min: 250, label: pathogenic}]}
    alt_threshold: {source: STRchive/STRipy, pathogenic_min: 400}
  ACAGG_exp:
    segments: [{unit: ACAGG, length: {dist: normal, mean: 1000, sd: 150}}]
    significance: pathogenic
  AGGGC_exp:
    segments: [{unit_chain: {states: [AGGGC, AAGGG, AAAGG], transitions: placeholder}, length: {dist: lognormal, p05: 1000, p95: 2000}}]
    significance: pathogenic
  maori_complex:
    segments:
      - {unit: AAAGG, length: {dist: uniform, min: 10, max: 25}}
      - {unit: AAGGG, length: {dist: lognormal, p05: 250, p95: 2000}}
      - {unit: AAAGG, length: {dist: uniform, min: 4, max: 6}}
    significance: pathogenic
class_priors:                # per ancestry; null = unknown
  EUR: {ref_AAAAG: 0.75, AAAAG_exp: 0.13, AAAGG_exp: 0.08, AAGGG_exp: 0.007, other: 0.033}
  AFR: null
  AMR: null
  EAS: null
  SAS: null
  OCE_maori: null
length_model: per_class       # see allele_classes.*.length
genotype_rules:
  disease_label: both_alleles_in [AAGGG_exp, ACAGG_exp, AGGGC_exp, maori_complex, AAAGG_exp>=600]
variants:
  - {id: canvas_biallelic_AAGGG, alleles: [AAGGG_exp, AAGGG_exp]}
  - {id: canvas_ACAGG, alleles: [ACAGG_exp, ACAGG_exp]}
  - {id: carrier_AAGGG, alleles: [AAGGG_exp, ref_AAAAG]}
  - {id: benign_AAAGG_het, alleles: [AAAGG_exp, ref_AAAAG]}
assay:
  flanking_pcr: {amplifies_if_bp_below: null}   # gap: primer positions
  rp_pcr: {motifs: [AAGGG, AAAAG, AAAGG, ACAGG, AGGGC], output: presence_only}
  southern: {output: size_estimate}
protein_consequence: none      # intronic
provenance:
  identity.hgnc_id: GeneFoundry hgnc_resolve_symbol RFC1 (2026-11-10)
  identity.mane_select: Ensembl REST lookup/symbol mane=1 (2026-11-10)
  identity.gene_strand: Ensembl REST; STRchive gene_strand
  identity.region: computed from Ensembl MANE exons; STRchive location_in_gene
  identity.diseases: GeneFoundry MONDO + ClinGen CGGV:assertion_ca97da22 (Definitive AR)
  coordinates: EH/TRGT interval; CHM13 = STRchive start + 55 bp; all verified by UCSC getData/sequence (hg19, hg38, hs1)
  flanks: UCSC getData/sequence, 80 bp, identical in hg19/hg38/hs1
  unit_alphabet: GeneReviews NBK564656:0004/0005; Dominik 2023 PMID 37450567; STRchive
  allele_classes.*.significance: GeneReviews NBK564656:0004/0005; Dominik 2023; Scriba 2020 PMID 33103729; Beecroft 2020 PMID 32851396
  allele_classes.AAGGG_exp.length: GeneReviews (250 to >2000, max ~4000)
  allele_classes.AAGGG_exp.alt_threshold: STRchive pathogenic_min 400; STRipy >=400
  allele_classes.*.unit_chain.transitions: PLACEHOLDER (inferred), no source
  allele_classes.AAAGGG_exp.length: PLACEHOLDER (no source)
  allele_classes.AAGAG_exp.length: PLACEHOLDER (no source)
  allele_classes.maori_complex: Beecroft 2020 PMID 32851396 via GeneReviews
  class_priors.EUR: Cortese 2019 PMID 30926972 as quoted by STRipy; 'other' = remainder (inferred)
  genotype_rules: GeneReviews (AR; AAAGG >600 pathogenic)
  assay: GeneReviews NBK564656:0006/0007
  protein_consequence: intronic (Ensembl)
```

## Gaps
- Primer sequences and amplicon coordinates for flanking PCR and RP-PCR were not retrieved (Cortese 2019 / Dominik 2023 methods).
- Interruption frequencies and positions inside expanded tracts are unknown. All `unit_chain.transitions` are placeholders.
- No per-ancestry class priors outside Europe. The ACAGG gnomAD enrichment (Scriba 2020) has no number in the abstract.
- The AAAGG_exp size range conflicts between sources (STRipy/Cortese 400-1000 in controls vs GeneReviews usually 30-110) and is unresolved.
- STRchive's "CAGGG pathogenic" and the OMIM 608088 association are unverified.
- The sizes of the AAAGGG and AAGAG expansions are unknown.
- Haplotype linkage of the pathogenic classes is not modelled.
- STRipy's per-motif population data are not present in the page text.
- Not checked: ExpansionHunter Denovo, Straglr and vamos handling of RFC1.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/CANVAS_RFC1.overlay.json](overlays/CANVAS_RFC1.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
