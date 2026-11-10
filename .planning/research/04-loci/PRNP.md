# PRNP octapeptide-repeat VNTR (genetic CJD / GSS)

Summary (<=10 lines):
- A coding, in-frame VNTR in PRNP exon 2 (plus strand, chr20p13), codons about 51-91. A fixed 27-nt nonapeptide unit (R1) is followed by 24-nt octapeptide units. hg38/hg19 = **R1-R2-R2-R3-R4** (4 octarepeats).
- **T2T-CHM13 = R1-R2-R3-R4 (3 octarepeats)**: the reference carries the common benign 1-octarepeat deletion (1-OPRD). Verified by sequence. Any pack or benchmark built on CHM13 must take this into account.
- Units differ by synonymous SNVs (R2, R3, R4, and the variants R2a, R2c, R3g seen in insertion alleles). Every unit encodes P(H/Q)GGG(-/W)GQ. The synonymous "wobble" pattern is the only signal that tells individual insertions apart, so it must be simulated per unit.
- Disease: AD gain of function (misfolding). Insertions of 1-12 extra octarepeats (OPRI) are reported. 1-2 OPRI are at most low risk (Brennecke 2021). Insertions of 4 or more are clearly pathogenic. Thresholds differ by source (table below).
- Count conventions differ: STRchive counts octarepeats (normal 4, pathogenic 5-16). STRipy counts elements including R1 (normal 5, pathogenic >=10). The pack uses STRchive's octarepeat count.
- Protein consequence is direct: +8 aa per unit. Codon 129 M/V (rs1799990), 3' of the repeat, modifies phenotype and should be simulated as a linked SNV.
- The full allele (R1-R4 = 123 bp; 12-OPRI = 411 bp) fits in long reads and mostly in short-read pairs. The difficulty is the near-identical units, which cause misalignment and phasing errors.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene | PRNP (prion protein, Kanno blood group) | GeneFoundry HGNC |
| HGNC | HGNC:9449 | GeneFoundry HGNC |
| MANE Select | NM_000311.5 / ENST00000379440.9 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | P04156 / 176640 | GeneFoundry HGNC, STRchive |
| Strand | plus | STRchive; sequence reads in frame on the plus strand |
| Region | coding exon 2 (the only coding exon; exon 1 is non-coding) | GeneReviews NBK1229:0039 |
| STRchive ID | CJD_PRNP, evidence "Moderate" | STRchive |

## Coordinates
| Build | STRchive JSON (0-based; octarepeats only) | STRchive TRGT/EH catalog (0-based) | STRipy (1-based) | **Recommended R1..R4 (0-based half-open)** | Verified |
|---|---|---|---|---|---|
| hg19 | chr20:4680043-4680139 | - | chr20:4680016-4680091 | chr20:4680016-4680139 (123 bp) | yes |
| hg38 | chr20:4699397-4699493 | chr20:4699370-4699493 | chr20:4699370-4699445 | chr20:4699370-4699493 (123 bp) | yes |
| T2T-CHM13v2.0 | chr20:4738633-4738705 (72 bp = 3 units) | - | chr20:4738606-4738657 | chr20:4738606-4738705 (99 bp) | yes |

STRipy's interval ends after R1-R2-R2 (+1 bp) and does not cover R3-R4. It appears truncated (inferred).

Reference unit parse (plus strand = gene orientation):
- hg38/hg19: `R1 CCTCAGGGCGGTGGTGGCTGGGGGCAG | R2 CCTCATGGTGGTGGCTGGGGGCAG | R2 | R3 CCCCATGGTGGTGGCTGGGGACAG | R4 CCTCATGGTGGTGGCTGGGGTCAA`
- CHM13: `R1 | R2 | R3 | R4`

Flanks (plus strand, 50 bp, identical in all builds):
- left: `GGGGCAGCCGATACCCGGGGCAGGGCAGCCCTGGAGGCAACCGCTACCCA`
- right: `GGAGGTGGCACCCACAGTCAGTGGAACAAGCCGAGTAAGCCAAAAACCAA`
The left flank ends in frame. The R1 `CCT` codon is codon 51 by convention (GeneReviews: "between codons 51 and 90"). I did not verify the exact codon index against NM_000311.5 numbering.

## Repeat structure
| Unit | Nucleotides (in-frame codons) | Peptide | Role | Source |
|---|---|---|---|---|
| R1 | CCT CAG GGC GGT GGT GGC TGG GGG CAG (27) | PQGGGGWGQ | fixed prefix | STRipy (Goldfarb 1991, PMID 1683708); reference sequence |
| R2 | CCT CAT GGT GGT GGC TGG GGG CAG (24) | PHGGGWGQ | body | same |
| R3 | CCC CAT GGT GGT GGC TGG GGA CAG (24) | PHGGGWGQ | body (normally last before R4) | same |
| R4 | CCT CAT GGT GGT GGC TGG GGT CAA (24) | PHGGGWGQ | fixed suffix | same |
| R2a | CCT CAT GGT GGT GGC TGG GGA CAG | PHGGGWGQ | insertion-allele variant | STRipy |
| R2c | CCT CAT GGC GGT GGC TGG GGG CAG | PHGGGWGQ | insertion-allele variant | STRipy |
| R3g | CCC CAT GGT GGT GGC TGG GGG CAG | PHGGGWGQ | insertion-allele variant; a marker of OPRI (Schuermans 2023, PMID 37152446) | STRipy; PubTator |

Published insertion structures (STRipy, from Goldfarb 1991 and Krasemann 1995), counting elements including R1:
- R1-R2-R2-R3-R2-R3g-R2-R2-R3-R4 (10)
- R1-R2-R2-R2-R3-R2-R3g-R2-R2-R3-R4 (11)
- R1-R2-R2c-R3-R2-R3-R2-R3-R2-R3g-R3-R4 (12)
- R1-R2-R2-R3-R2-R2-R2-R2-R2-R2-R2-R2a-R4 (13)
- R1-R2-R2-R3-R2-R3-R3g-R2-R2a-R2-R3-R2-R3-R4 (14, Krasemann 1995)
Proposed mechanism: unequal crossover between misaligned units. R2c is likely an independent point mutation (Goldfarb 1991 via STRipy).
The STRchive `locus_structure` marks R1 as `flank_repeat` and R2 as `pathogenic_repeat`, which agrees with the prefix/body split.

## Disease
| Field | Value | Source |
|---|---|---|
| Diseases | Genetic CJD (OMIM 123400, MONDO:0007403); GSS (OMIM 137440, MONDO:0007656). FTD-like presentations are also reported (Hamada 2023, PMID 36977684) | STRchive; GeneFoundry MONDO |
| Validity | GenCC: GSS Definitive, inherited CJD Strong, HDL1 Strong. ClinGen: PRNP is not in its snapshot | GeneFoundry gencc / clingen |
| Inheritance | AD, reduced and age-dependent penetrance | GeneReviews NBK1229 |
| Mechanism | GoF. Insertions accelerate conversion to PrPSc and increase N-terminal self-association. >=8 octarepeats change copper binding (PMID 19381258, 16452616) | STRchive |
| Onset | Typical 50-60 for genetic prion disease overall. Range 31-63 for OPRI (STRchive). Onset falls with repeat number and duration rises with it (Appleby 2022, PMID 36277922). Large insertions have mean onset about 38 y, some 22-28 y (Goldfarb 1991 via STRipy) | |
| Phenotype vs length | CJD-like if <=6 extra, GSS-like if >=6 extra (Takada 2022, PMID 35976293; the boundary overlaps in that review). Codon 129 genotype modifies the phenotype | |
| Penetrance | 2-OPRI: "at most a low-risk genetic variant" (Brennecke 2021, PMID 34578375). Insertions of >=4 extra are clearly disease-associated (same paper via STRipy). Population penetrance framework: Minikel 2016 (PMID 26791950) | |

## Ranges
Convention used here: **octarepeats = R2..R4 units, excluding R1** (normal = 4).

| Source | Normal | Low risk / uncertain | Pathogenic | Notes |
|---|---|---|---|---|
| STRchive | 4 | - | 5-16 | any extra repeat counted pathogenic; max 16 observed |
| GeneReviews NBK1229 | 4 | - | 5-16 (1-12 extra) | |
| STRipy | 5 elements (= 4 OR) | - | >=10 elements (= >=9 OR, i.e. >=5 extra) | the text also cites Brennecke's >=4 extra (= 9 elements) |
| Brennecke 2021 (PMID 34578375) | - | 6 OR (2-OPRI) very low risk | >=8 OR (>=4 extra) | |
| ClinVar (via GeneFoundry) | - | 1-OPRI VCV002683528: conflicting | 8-OPRI VCV000689659: pathogenic (1 star) | |
| Benign deletion | 3 OR (1-OPRD) | 2 OR (2-OPRD), rare; reported in some CJD cases (unverified) | - | 1-OPRD is in the CHM13 reference |

STRipy population table: alleles by "repeats" 1/2/3, all 4994 alleles. Its unit is probably the count of exact R2 copies (inferred), so it is not comparable to the octarepeat count. STRchive gnomAD summary: 0.072% of NFE and 0.048% of Finnish individuals carry a STRchive-pathogenic genotype (`data/plots/gnomad.json`; interpretation inferred). That fits mostly 1-OPRI under STRchive's "any extra" rule (inferred).
**Choice:** normal 4; benign 3; uncertain/low penetrance 5-7; pathogenic 8-16. Reason: Brennecke 2021 is the most recent population-calibrated evidence. STRchive's 5-16 is kept as an alternative threshold set in the pack.

## Variant catalog
| Variant | Type | Position rule | Class |
|---|---|---|---|
| +k octarepeats (k=1..12) | in-frame insertion of 24k nt | inside body (between R1 and R4); unit types from {R2, R3, R2a, R2c, R3g} | k>=4 pathogenic; k=1-3 uncertain/low-risk |
| -1 octarepeat (1-OPRD) | in-frame 24-nt deletion | body (removes R2 or R3) | benign |
| -2 octarepeats (2-OPRD) | in-frame 48-nt deletion | body | uncertain |
| synonymous unit variants (R2a, R2c, R3g) | SNV inside a unit | specific codon positions | benign alone; markers of an insertion haplotype |
| c.385A>G p.Met129Val (rs1799990) | missense polymorphism 3' of repeat | fixed position, NM_000311 | modifier (phase with the OPRI matters) |
| point mutations (E200K, P102L, D178N, ...) | missense | CDS | pathogenic; outside VNTR scope |

HGVS: ClinVar uses a phase-shifted unit, `c.180TCATGGTGGTGGCTGGGGGCAGCC[3]`, for the 1-OPRI. The pack should store the unit as R2 and let the HGVS exporter shift the phase (inferred requirement).

## Assays and callers
- Clinical: PCR across codons 51-91 with fragment sizing, then Sanger for unit composition. Exome pipelines can detect a synonymous R3g (PMID 37152446). Routine SNV callers handle insertions poorly (inferred).
- Callers: ExpansionHunter STRchive catalog `(CCTCAGGGCGGTGGTGGCTGGGGGCAG)*(CCTCATGGTGGTGGCTGGGGGCAG)*` with two reference regions (hg38 chr20:4699370-4699397 and 4699397-4699493). TRGT STRchive catalog: MOTIFS R1 + R2 + 2 phase variants on chr20:4699370-4699493.
- Simulator relevance: units are near-identical and 24 nt long. Truth must record per-unit identity, because callers that count only length cannot tell R2/R3 insertions apart.

## Calibration data
- Exists: about 5 fully sequenced insertion haplotypes (above). Population allele-length counts (STRipy, gnomAD). Penetrance estimates (Minikel 2016; Brennecke 2021).
- Missing: a compiled set of all published OPRI unit strings (several dozen exist in literature, but no database was found); frequency of 1-OPRD per ancestry (unverified, often quoted as about 1-2% in Europeans); the R2-vs-R3 deletion breakpoint in 1-OPRD; long-read population data.

## Draft locus pack
```yaml
id: PRNP_OPRI
identity:
  gene: PRNP
  hgnc: HGNC:9449
  mane_select: NM_000311.5   # ENST00000379440.9
  strand: "+"
  disease:
    - {name: "genetic Creutzfeldt-Jakob disease", omim: "123400", mondo: "MONDO:0007403", inheritance: AD}
    - {name: "Gerstmann-Straussler-Scheinker syndrome", omim: "137440", mondo: "MONDO:0007656", inheritance: AD}
coordinate_convention: bed_0based_half_open
coordinates:
  hg19:  {chrom: chr20, start: 4680016, end: 4680139, reference_octarepeats: 4}
  hg38:  {chrom: chr20, start: 4699370, end: 4699493, reference_octarepeats: 4}
  chm13: {chrom: chr20, start: 4738606, end: 4738705, reference_octarepeats: 3}   # 1-OPRD reference!
orientation: gene   # = plus strand
flanks:
  left:  GGGGCAGCCGATACCCGGGGCAGGGCAGCCCTGGAGGCAACCGCTACCCA
  right: GGAGGTGGCACCCACAGTCAGTGGAACAAGCCGAGTAAGCCAAAAACCAA
unit_alphabet:
  R1:  CCTCAGGGCGGTGGTGGCTGGGGGCAG
  R2:  CCTCATGGTGGTGGCTGGGGGCAG
  R3:  CCCCATGGTGGTGGCTGGGGACAG
  R4:  CCTCATGGTGGTGGCTGGGGTCAA
  R2a: CCTCATGGTGGTGGCTGGGGACAG
  R2c: CCTCATGGCGGTGGCTGGGGGCAG
  R3g: CCCCATGGTGGTGGCTGGGGGCAG
structure:
  prefix: [R1]
  body: {states: [R2, R3, R2a, R2c, R3g]}
  suffix: [R4]
reference_body: {hg38: [R2, R2, R3], chm13: [R2, R3]}
transitions:   # normal haplotypes: deterministic reference body; insertion haplotypes use this chain
  insertion:
    START: {R2: 1.0}
    R2:  {R2: 0.45, R3: 0.35, R3g: 0.07, R2a: 0.05, R2c: 0.03, END: 0.05}
    R3:  {R2: 0.70, R3g: 0.05, END: 0.25}
    R3g: {R2: 0.6, R3: 0.4}
    R2a: {R2: 0.5, END: 0.5}
    R2c: {R3: 1.0}
  # ponytail: hand-estimated from the 5 published structures above; refit when a compiled OPRI set exists
count_convention: "octarepeats R2..R4 (excludes R1); hg38 reference = 4"
length_model:
  normal: {dist: categorical, values: {4: 0.99, 3: 0.01}}   # 1-OPRD freq (unverified)
  insertion: {dist: categorical, values: {5: 0.30, 6: 0.15, 7: 0.05, 8: 0.05, 9: 0.15, 10: 0.10, 11: 0.08, 12: 0.06, 13: 0.03, 14: 0.02, 15: 0.005, 16: 0.005}}  # (inferred) placeholder
  thresholds:
    default:  {benign: [3, 4], uncertain: [5, 7], pathogenic_min: 8}   # Brennecke 2021
    strchive: {benign: [4, 4], pathogenic: [5, 16]}
    stripy_elements: {normal: 5, pathogenic_min: 10, convention: "elements incl. R1"}
variants:
  - {id: opri, kind: length_insertion, unit: 24, in_frame: true, class_by_threshold: default}
  - {id: oprd1, kind: length_deletion, units: 1, class: benign}
  - {id: m129v, kind: snv, hgvs_c: "NM_000311.5:c.385A>G", rsid: rs1799990, class: modifier, phase_with_repeat: true}
assay:
  pcr_fragment_sizing: {resolves_length: true, resolves_units: false}
  sanger: {resolves_units: true}
protein_consequence:
  coding: true
  frame: 0
  unit_peptides: {R1: PQGGGGWGQ, R2: PHGGGWGQ, R3: PHGGGWGQ, R4: PHGGGWGQ, R2a: PHGGGWGQ, R2c: PHGGGWGQ, R3g: PHGGGWGQ}
  first_codon: 51   # unverified against NM_000311.5 numbering
provenance:
  identity: "GeneFoundry HGNC HGNC:9449, MANE NM_000311.5"
  disease: "STRchive; GeneFoundry MONDO/GenCC; GeneReviews NBK1229"
  coordinates: "STRchive TRGT catalog start (hg38); hg19/chm13 by sequence parse; verified UCSC getData 2026-11-10"
  flanks: "UCSC getData 2026-11-10"
  unit_alphabet: "STRipy (stripy.org/database/PRNP) citing PMID:1683708; R1-R4 confirmed in reference"
  structure: "STRchive locus_structure (flank_repeat R1, pathogenic_repeat R2); GeneReviews NBK1229:0040"
  reference_body: "UCSC sequence parse (this work)"
  transitions: "(inferred) from 5 published haplotypes via STRipy"
  length_model: "(inferred) placeholder; thresholds from PMID:34578375, STRchive, STRipy, GeneReviews"
  variants.m129v: "GeneReviews NBK1229:0039"
  variants.opri_clinvar: "ClinVar VCV000689659, VCV002683528 (release 2026-10-19)"
  protein_consequence: "GeneReviews NBK1229:0039-0040; codon translation of reference (this work)"
```

## Gaps
- No compiled database of published OPRI unit strings was found, so the transition matrix is hand-estimated from 5 structures.
- 1-OPRD and 2-OPRD population frequencies are not verified. The precise unit deleted in the CHM13 1-OPRD (R2 vs R2) cannot be told apart by sequence.
- The insertion length distribution is a placeholder. A per-k case count from a surveillance series (e.g. Mead/MRC Prion Unit) is needed.
- The exact codon index of R1 (codon 51) and the HGVS c. positions were not checked against NM_000311.5.
- I did not resolve the unit and source of STRipy's population counts (1/2/3).
- Brennecke 2021 was read as an abstract only; the ">=4 extra" statement comes via STRipy.
- Whether 3-OPRI is pathogenic is unclear in the sources I read.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/CJD_PRNP.overlay.json](overlays/CJD_PRNP.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
