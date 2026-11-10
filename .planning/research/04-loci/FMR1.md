# FMR1 (fragile X) locus research

**Summary**
- FMR1 (HGNC:3775), plus strand, CGG repeat in the exon 1 5' UTR of MANE Select ENST00000370475 / NM_002024.6. It ends about 70 bp upstream of the ATG.
- The reference alleles differ by build: hg19/hg38 = (CGG)10 AGG (CGG)9, 20 units; T2T-CHM13 = (CGG)10 AGG (CGG)9 AGG (CGG)9, 30 units. CHM13 carries the population-modal allele. All three builds were verified by sequence.
- Interrupted STR: AGG every 9-10 CGG on stable alleles. Most normal alleles carry 2 AGGs, and length variation is polar (at the 3' pure tract). Losing AGGs drives instability: the threshold is 34-38 uninterrupted CGG.
- Diseases: FXS (MONDO:0010383, OMIM 300624; full mutation >200, methylated); FXTAS (MONDO:0010382, OMIM 300623) and FXPOI (MONDO:0010706, OMIM 311360), both premutation 55-200. X-linked. ClinGen Definitive (FXS).
- Ranges chosen (GeneReviews/ACMG): normal 5-44, intermediate 45-54, premutation 55-200, full >200. STRipy uses 6-40 / 41-54; STRchive lumps 45-200 as "intermediate".
- Formalism impact: (1) the AGG spacing is near-periodic, which a first-order chain cannot reproduce, so the pack needs segment grammar or explicit-duration states; (2) X-linked ploidy (males have one copy); (3) methylation as an allele attribute; (4) somatic size mosaicism as a per-sample mixture of alleles.
- Assays: AmplideX PCR/CE with CGG-primed RP-PCR (AGG mapping), mPCR methylation, Southern (size and methylation), long reads. Callers: ExpansionHunter (RareRepeat), TRGT, LongTR, STRling, GangSTR.
- Main gaps: frequencies of AGG pattern classes per ancestry; quantitative transmission-instability tables (only summaries retrieved); primer coordinates.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene | FMR1, fragile X messenger ribonucleoprotein 1, Xq27.3 | GeneFoundry hgnc_resolve_symbol |
| HGNC | HGNC:3775 | GeneFoundry HGNC |
| OMIM gene | 309550 | STRchive; STRipy |
| MANE Select | ENST00000370475 / NM_002024.6 | Ensembl REST (mane=1), 2026-11-10 |
| Strand | plus | Ensembl; STRchive |
| Location | Exon 1, 5' UTR. hg38 exon 1 = chrX:147911919-147912230 (1-based). CDS starts at 147912180, so 69 bp lie between the last CGG (147912110) and the ATG | computed from Ensembl MANE; STRchive `location_in_gene: 5' UTR`; GeneReviews NBK1384:0075 |

## 2. Coordinates (0-based half-open)

| Source | hg19 | hg38 | T2T-CHM13 (hs1) | Note |
|---|---|---|---|---|
| STRchive | chrX:146993567-146993629 | chrX:147912049-147912111 | chrX:146176677-146176769 | 1 bp extra on each side (G…C) |
| ExpansionHunter catalog | X:146993568-146993628 | chrX:147912050-147912110 | none | `(CGG)*`, VariantType RareRepeat |
| TRGT pathogenic BED | none | chrX:147912050-147912110 | none | `(CGG)n` |
| STRipy | chrX:146993568-146993628 | chrX:147912050-147912110 | chrX:146176678-146176768 | |
| **Chosen** | chrX:146993568-146993628 | chrX:147912050-147912110 | chrX:146176678-146176768 | frame starts at the first CGG; verified by UCSC sequence |

Reference body sequence (verified, UCSC getData/sequence):
- hg19 = hg38: `(CGG)10 AGG (CGG)9`, 60 bp
- CHM13: `(CGG)10 AGG (CGG)9 AGG (CGG)9`, 90 bp

Flanks are identical in all three builds:
- left 80: `TCTGAGCGGGCGGCGGGCCGACGGCGAGCGCGGGCGGCGGCGGTGACGGAGGCGCCGCTGCCAGGGGGCGTGCGGCAGCG`
- right 80: `CTGGGCCTCGAGCGCCCGCAGCCCACCTCTCGGGGGCGGGCTCCCGGCGCTAGCAGGGCTGAAGAGAAGATGGAGGAGCT`

The right flank begins `CTG GGC`. The "CTG interruption" STRchive lists may in part be this boundary codon (inferred; STRchive cites PMID 29868108 for CTG interruptions, not checked). The left flank holds short CGG-like runs (`GGCGGCGG`), and the region is about 75-80% GC (inferred from the sequence). This matters for Illumina GC-bias simulation.

## 3. Repeat structure

| Feature | Value | Source |
|---|---|---|
| Motif | CGG (gene = reference orientation) | STRchive; EH; GeneReviews |
| Interruption | AGG, "at every nine to ten CGG repeats" on stable normal alleles | GeneReviews NBK1384:0026 |
| AGG count | Most normal alleles have 2 AGGs (n=84 X chromosomes) | Eichler 1994 PMID 7987398 |
| Polarity | The longest pure tract is usually at the 3' end. Length variation is polar and occurs mainly at the 3' end | Eichler 1994; Kunst & Warren 1994 PMID 7911740 |
| Instability threshold | 34-38 uninterrupted CGG. Unstable 34-55-repeat alleles had lost one or both AGGs | Eichler 1994 |
| Premutation AGG | 70% of premutation alleles have one AGG | Eichler 1994 |
| Predisposed normal alleles | >24 perfect 3' CGG in 2% of normal chromosomes | Kunst & Warren 1994 |
| Other interruptions | CTG (STRchive) | STRchive `interruption_reference_orientation` (PMID 29868108; unverified) |
| Common patterns | 9A9A9, 10A9A9 (= CHM13), 9A12A9, etc. | pattern notation is common in the literature; **frequencies unverified** |

## 4. Diseases

| Disease | MONDO | OMIM | Allele | Mechanism | Penetrance / onset | Source |
|---|---|---|---|---|---|---|
| Fragile X syndrome | MONDO:0010383 | 300624 | Full mutation >200 CGG, hypermethylated promoter | LoF: transcriptional silencing | Males: moderate-severe ID. Females: about 50% ID (X-inactivation dependent). Onset in infancy | GeneReviews NBK1384:0025/0075; ClinGen |
| FXTAS | MONDO:0010382 | 300623 | Premutation 55-200 | RNA gain of function. RAN translation produces FMRpolyG | Onset 60-65. Males >50 y: about 40-45.5%; females 16.5%. Males by age: 50-59 17%, 60-69 38%, 70-79 47%, ≥80 75% | GeneReviews NBK1384:0015/0016; STRchive |
| FXPOI (POF1) | MONDO:0010706 | 311360 | Premutation | RNA toxicity | 21% of premutation women; nonlinear with highest risk at 80-99 CGG. STRchive reports elevated POI risk from 36 repeats (PMID 42001465, not checked) | GeneReviews NBK1384:0023; STRchive |
| Gray-zone effects | none | none | 45-54 | none | Associated with parkinsonism signs and earlier death | Hall 2020 PMID 32463542 |

ClinGen: "ClinGen Gene-Disease Validity: FMR1 — MONDO:0010383 — Definitive (XL), curated by Intellectual Disability and Autism Gene Curation Expert Panel, classified 2019-06-03T10:00:00.000Z. https://search.clinicalgenome.org/kb/gene-validity/CGGV:assertion_e491d278-7123-434c-8de3-46e16afb4037-2019-06-03T100000.000Z"

Inheritance: X-linked (STRchive and STRipy write "XD"; ClinGen "XL"). Expansion to a full mutation occurs on maternal transmission only. A paternal premutation passes to daughters with small changes, often regressing (GeneReviews NBK1384:0061).

## 5. Ranges and population data

| Category | GeneReviews (2019-11) | STRipy | STRchive | Chosen |
|---|---|---|---|---|
| Normal | ~5-44 | 6-40 | 5-44 (benign) | 5-44 |
| Intermediate (gray zone) | ~45-54 | 41-54 | 45-200 (merges with premutation) | 45-54 |
| Premutation | ~55-200 (sometimes 230) | 55-200 | (inside 45-200) | 55-200 |
| Full mutation | >200 (hundreds to thousands) | ≥201 | 201-2000 | >200, max 2000 for simulation |

Why: GeneReviews matches the ACMG categories and is the only source with four tiers. STRipy's 41-54 gray zone follows Aziz 2003 (DOI 10.1002/ajmg.b.20030). GeneReviews boundaries are ±2-3 repeats in lab practice (NBK1384:0004).

Population lengths:
- GeneReviews: highest frequency at about 29-31 repeats, with smaller clusters near 20 and 40.
- STRipy (1000 Genomes-derived; mode and percentages computed by the fetch agent from STRipy counts):

| Ancestry | Alleles | Mode | 41-54 | ≥55 |
|---|---|---|---|---|
| AFR | 910 | 29 | 1.0% | 0% |
| AMR | 545 | 30 | 0.4% | 0% |
| EAS | 708 | 29 | 0.6% | 0% |
| EUR | 678 | 30 | 1.0% | 0.1% |
| SAS | 639 | 30 | 0.6% | 0.6% |
| All | 3,479 | 30 | 0.7% | 0.1% |

- STRchive: premutation carriers 1:290-855 males and 1:148-300 females. In Thailand, 1/600 women carry a premutation and 1/400 a gray-zone allele (PMID 39320553).

Ancestry caveat: none of these data stratify by AGG pattern, and the AGG pattern is what governs stability. Short-read-derived counts over 30 CGG (about 90 bp) are less reliable for 150 bp reads (inferred).

## 6. Variant types and rules

1. Length class: normal / intermediate / premutation / full. Labels apply to total CGG+AGG units. Clinical labs count all triplets, interruptions included (inferred from GeneReviews counting the "CGG repeat" region; standard practice).
2. AGG loss: an allele with 0 AGG, or a long 3' pure tract (>34-38), is unstable. This is a structure variant at constant length.
3. Transmission-risk modifiers (for pedigree simulation, later):
   - Maternal alleles <75 that expanded to a full mutation had no AGG in 89% (24/27) of cases (Nolin 2015 PMID 25210937).
   - 0 vs 2 AGG differential risk exceeds 60% at 70-80 CGG (Yrigollen 2012 PMID 22498846).
   - 70-79 repeats: 54% with a family history vs 18% without (Nolin 2011 via GeneReviews).
   - Paternal transmission never gives a full mutation.
   - About 14% of intermediate alleles are unstable on maternal transmission (GeneReviews).
4. Methylation: full mutation is usually fully methylated, which silences FMR1. Unmethylated or partly methylated full mutations exist and are milder. Premutations are unmethylated, with high mRNA (GeneReviews NBK1384:0025/0075).
5. Mosaicism:
   - Size mosaicism: PM + FM cell populations.
   - Methylation mosaicism.
   - A full mutation in blood typically shows a smear of several hundred repeats (GeneReviews NBK1384:0004/0025).
   - Rare complex mosaics include deletions.
6. Non-repeat FMR1 LoF (deletions, SNVs) under 1% of FXS. These are catalog SNVs, outside the repeat model (GeneReviews NBK1384:0075).
7. X-inactivation in females modifies which allele's methylation state is observed (GeneReviews; Hadd 2016 PMID 27980694).

## 7. Assays and callers

| Assay | Output | Source |
|---|---|---|
| Gene-specific PCR / CE (e.g. AmplideX, Asuragen) | Sizes all categories, including full mutations | GeneReviews NBK1384:0008; Chen 2010 PMID 20616364 |
| CGG repeat-primed PCR | AGG number and position from peak-ladder gaps | GeneReviews; Chen 2010 |
| Methylation PCR (mPCR) | Methylation, activation ratio, mosaicism | Hadd 2016 PMID 27980694; GeneReviews |
| Southern blot | All sizes (coarse), methylation status, X-inactivation | GeneReviews NBK1384:0008 |
| Long-read sequencing | Size, AGG/CTG interruptions, methylation, mosaicism | STRchive `detection` (PMIDs 29868108, 31740840, 42353815; not checked) |

Primer sequences: not retrieved (gap).

| Caller | FMR1 handling | Source |
|---|---|---|
| ExpansionHunter | `(CGG)*` RareRepeat, with about 200 off-target regions to rescue in-repeat reads. Sizes beyond read length are lower bounds or estimates | EH `variant_catalog/hg38/variant_catalog.json`; PMID 31134279, 28887402 |
| TRGT | `(CGG)n`; reports methylation from HiFi kinetics | TRGT BED; PMID 38168995 |
| LongTR / STRling / GangSTR | generic | PMIDs 38965568 / 36517892 / 31194863 |

## 8. Calibration data for the Markov model

Available:
- Qualitative structure: AGG every 9-10, 2 AGGs typical, polar 3' variation (Eichler 1994, n=84; Kunst & Warren 1994).
- Length distribution per ancestry (STRipy counts; GeneReviews modes).
- Premutation AGG count (70% one AGG).
- Transmission instability vs AGG count (Nolin 2015, n=1,040 alleles; Yrigollen 2012, n=267), summaries only.

Missing:
- Frequencies of AGG pattern classes (e.g. 9A9A9 / 10A9A9 / 9A12A9 / 0-AGG / 3-AGG) per ancestry. Large cohorts exist (Nolin 2015, Asuragen datasets), but the tables were not retrieved.
- Joint distribution of total length and pattern. 3' pure-tract length given total length.
- Distribution of somatic mosaicism for full mutations (smear width) and methylation fractions.
- CTG interruption frequency.

## 9. How FMR1 exercises the tralala formalism

- Pure STR baseline: a one-state CGG self-loop covers 0-AGG alleles and full mutations.
- Interruptions as alternative states: a two-state chain {CGG, AGG} with P(CGG→AGG) ≈ 0.1 gives the right mean spacing. But the spacing is geometric, so AGGs would cluster or vanish at random; real AGGs sit near positions 10-11 and 20-21 from the 5' end. Two options:
  - (a) Segment grammar: `(CGG){a} AGG (CGG){b} AGG (CGG){c}`. Each segment is a one-state chain with its own length distribution (a,b ∈ {9,10,12,...}; c variable and carrying most of the length variance). This is explicit-duration / phase-type, which is still Markov over expanded states.
  - (b) Pattern classes at allele level, as for RFC1: draw the AGG pattern, then the segment lengths.

  I recommend (a) inside (b): the RFC1 machinery (allele classes made of ordered segments) also covers FMR1. If the engine supports "ordered segments, each a chain with a length model", a single locus-agnostic construct covers RFC1, FMR1 and HTT.
- Ploidy: the locus is on chrX, so males have copy number 1. The engine must take ploidy from sample sex × locus chromosome rather than assuming two haplotypes. Coverage splitting must follow this, so a hemizygous male gets full coverage on one haplotype.
- Methylation: a per-allele attribute (unmethylated / methylated / fraction). Read simulators do not emit 5mC tags (inferred for PBSIM3/NanoSim). tralala therefore records methylation in the truth manifest only, and a later native long-read module could emit MM/ML tags.
- Somatic mosaicism: one sample = a mixture of haplotypes with fractions (e.g. PM 20% + FM smear 80%). Coverage splitting must allow more than two haplotypes per sample, with per-read assignment recorded in the truth manifest. HTT needs the same feature (somatic expansion).
- Protein consequence: none (5' UTR). RAN-translated FMRpolyG is out of scope.

## 10. Draft locus pack (YAML)

```yaml
id: FMR1_FXS
identity:
  gene: FMR1
  hgnc_id: "HGNC:3775"
  mane_select: {ensembl: ENST00000370475, refseq: NM_002024.6}
  gene_strand: "+"
  region: exon_1_5prime_UTR
  chromosome_class: X          # ploidy from sample sex
  diseases:
    - {name: fragile X syndrome, mondo: "MONDO:0010383", omim: "300624", inheritance: XL}
    - {name: FXTAS, mondo: "MONDO:0010382", omim: "300623", inheritance: XL}
    - {name: FXPOI/POF1, mondo: "MONDO:0010706", omim: "311360", inheritance: XL}
coordinates:                    # 0-based half-open; body = CGG tract incl. AGGs
  hg19: {chrom: chrX, start: 146993568, end: 146993628, ref_units: 20, ref_pattern: "10A9"}
  hg38: {chrom: chrX, start: 147912050, end: 147912110, ref_units: 20, ref_pattern: "10A9"}
  chm13v2: {chrom: chrX, start: 146176678, end: 146176768, ref_units: 30, ref_pattern: "10A9A9"}
motif_orientation: reference_plus_strand
flanks:
  left:  TCTGAGCGGGCGGCGGGCCGACGGCGAGCGCGGGCGGCGGCGGTGACGGAGGCGCCGCTGCCAGGGGGCGTGCGGCAGCG
  right: CTGGGCCTCGAGCGCCCGCAGCCCACCTCTCGGGGGCGGGCTCCCGGCGCTAGCAGGGCTGAAGAGAAGATGGAGGAGCT
  identical_across_builds: true
unit_alphabet: [CGG, AGG, CTG]
structure:
  prefix: flanks.left
  body: allele_class
  suffix: flanks.right
allele_classes:                 # AGG pattern classes; segments are 1-state CGG chains
  two_AGG:
    segments:
      - {unit: CGG, length: {dist: empirical, support: {9: 0.5, 10: 0.5}}}   # placeholder weights
      - {unit: AGG, length: 1}
      - {unit: CGG, length: {dist: empirical, support: {9: 0.8, 12: 0.2}}}   # placeholder
      - {unit: AGG, length: 1}
      - {unit: CGG, length: {dist: from_total_length}}                       # 3' tract absorbs variation
  one_AGG:
    segments:
      - {unit: CGG, length: {dist: empirical, support: {9: 0.5, 10: 0.5}}}
      - {unit: AGG, length: 1}
      - {unit: CGG, length: {dist: from_total_length}}
  zero_AGG:
    segments: [{unit: CGG, length: {dist: from_total_length}}]
  three_AGG:
    segments: placeholder
class_priors:
  normal_range: {two_AGG: null, one_AGG: null, zero_AGG: null, three_AGG: null}   # gap
  premutation_range: {one_AGG: 0.70, other: 0.30}                                   # Eichler 1994
length_model:                   # total units (CGG+AGG)
  population:
    ALL: {dist: empirical_counts, source: STRipy FMR1, mode: 30}
    AFR: {mode: 29}
    AMR: {mode: 30}
    EAS: {mode: 29}
    EUR: {mode: 30}
    SAS: {mode: 30}
  categories:
    normal: [5, 44]
    intermediate: [45, 54]
    premutation: [55, 200]
    full_mutation: [201, 2000]
allele_attributes:
  methylation: {default_by_category: {normal: unmethylated, intermediate: unmethylated, premutation: unmethylated, full_mutation: methylated}, allow_fraction: true}
sample_effects:
  somatic_mosaicism: {applies_to: [premutation, full_mutation], model: mixture, components: placeholder}
  x_inactivation_ratio: {applies_to: female, default: 0.5}
variants:
  - {id: normal_male, alleles: [two_AGG@30]}
  - {id: gray_zone_female, alleles: [two_AGG@30, one_AGG@48]}
  - {id: premutation_male_FXTAS, alleles: [one_AGG@90]}
  - {id: premutation_female_zeroAGG, alleles: [two_AGG@29, zero_AGG@70]}
  - {id: full_mutation_male_methylated, alleles: [zero_AGG@600], methylation: 1.0}
  - {id: size_mosaic_male, mixture: [{allele: one_AGG@120, fraction: 0.3}, {allele: zero_AGG@500, fraction: 0.7}]}
  - {id: unmethylated_full_mutation, alleles: [zero_AGG@300], methylation: 0.0}
assay:
  pcr_ce: {sizes_up_to: full_mutation, reports: total_units}
  rp_pcr: {reports: agg_positions}
  mpcr: {reports: methylation_fraction}
  southern: {reports: [size_coarse, methylation]}
protein_consequence: none        # 5' UTR
provenance:
  identity.hgnc_id: GeneFoundry hgnc_resolve_symbol FMR1
  identity.mane_select: Ensembl REST mane=1 (2026-11-10)
  identity.region: Ensembl MANE exon 1 / CDS start; GeneReviews NBK1384:0075
  identity.diseases: GeneFoundry MONDO xrefs; ClinGen CGGV:assertion_e491d278 (FXS Definitive XL); STRchive omim
  coordinates: EH/STRipy/TRGT interval; CHM13 from STRipy hs1; verified by UCSC getData/sequence
  coordinates.*.ref_pattern: parsed from verified sequence (this work)
  flanks: UCSC getData/sequence, identical across builds
  unit_alphabet: GeneReviews NBK1384:0026 (AGG); STRchive (CTG)
  allele_classes: structure from Eichler 1994 PMID 7987398, Kunst & Warren 1994 PMID 7911740, GeneReviews NBK1384:0026; segment weights PLACEHOLDER
  class_priors.premutation_range: Eichler 1994 (70% one AGG)
  class_priors.normal_range: GAP
  length_model.population: STRipy FMR1 page (1000 Genomes-derived counts); GeneReviews NBK1384:0003 (modes 29-31)
  length_model.categories: GeneReviews NBK1384:0003/0004; full-mutation max 2000 from STRchive
  allele_attributes.methylation: GeneReviews NBK1384:0025/0075
  sample_effects: GeneReviews NBK1384:0025 (mosaicism); x-inactivation default 0.5 (inferred)
  assay: GeneReviews NBK1384:0008; Chen 2010 PMID 20616364; Hadd 2016 PMID 27980694
```

## Gaps
- Frequencies of AGG pattern classes and segment lengths per ancestry were not retrieved. All segment weights are placeholders. Candidate sources: full texts of Nolin 2015 and Yrigollen 2012, or Asuragen population datasets.
- No quantitative transmission tables (premutation→full-mutation risk per size × AGG). Only abstract summaries.
- CTG interruption frequency and position are unverified (PMID 29868108 not read).
- Primer sequences and amplicon coordinates (AmplideX, Southern probe and enzymes) were not retrieved.
- Distribution of somatic mosaicism and methylation fractions in full mutations: none quantitative.
- STRipy population counts come from short reads. Their accuracy over about 40 units is not established.
- STRchive's claims (POI risk from 36 CGG, PMID 42001465; long-read PMIDs) were not checked.
- Not verified: whether PBSIM3 and NanoSim can emit base-modification tags (assumed no).

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/FXS_FMR1.overlay.json](overlays/FXS_FMR1.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
