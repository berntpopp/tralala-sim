# EIF4A3 5' UTR 18/20-mer VNTR (Richieri-Costa-Pereira syndrome)

Summary (<=10 lines):
- A complex tandem array of 20-nt (A, C) and 18-nt (B) units in the EIF4A3 5' UTR. The gene is on the minus strand at chr17q25.3, and the array ends 42 nt before the ATG.
- Reference (hg19 = hg38 = CHM13, identical) is **7 units: A A A A B A B** (gene orientation), 136 bp. I verified this by parsing the UCSC sequence.
- Normal is 3-12 units (Favaro 2014, n=520 controls), 2-12 in STRipy, 1-12 in STRchive. Pathogenic is 14-16 units, biallelic, or 14 in trans with a missense. STRchive treats 13 as intermediate.
- Pathogenic alleles differ in **unit composition**, not only length. Normal = A^n B A B (97% of controls). Pathogenic = A C^(12-13) A B, where C = A with one A>G change (STRipy summary of PMID 24360810).
- One grammar covers both: prefix [A], body over {A,B,C}, suffix [A,B]. It is a textbook case for tralala's Markov-state formalism (motif replacement within a VNTR).
- STRchive's region (0-based 80147009-80147139) cuts the 6 terminal nt of the 5'-most B unit. STRipy (80147003-80147139, 1-based) includes them plus 1 bp. Recommended hg38 0-based: [80147003, 80147139).
- ClinVar holds no repeat record for this locus (GeneFoundry ClinVar search). Detection is PCR + Sanger. Short reads can span it (pathogenic is at most about 320 bp), but the array is about 75% GC.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene | EIF4A3 | GeneFoundry HGNC |
| HGNC | HGNC:18683 | GeneFoundry HGNC |
| MANE Select | NM_014740.4 / ENST00000649764.2 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt / OMIM gene | P38919 / 608546 | GeneFoundry HGNC, STRchive |
| Strand | minus | STRchive; confirmed: the reverse complement of the downstream genomic sequence contains ATGGCGACCACG (MATT..., the start of EIF4A3) 42 nt after the array |
| Region | 5' UTR | STRchive, STRipy, PMID 24360810 |
| STRchive ID | RCPS_EIF4A3, evidence "Definitive", `novel: ref` | STRchive |

## Coordinates
| Build | STRchive (0-based) | STRipy (1-based) | **Recommended (0-based half-open)** | Verified |
|---|---|---|---|---|
| hg19 | chr17:78120808-78120938 | chr17:78120802-78120938 | chr17:78120802-78120938 | yes (sequence identical to hg38) |
| hg38 | chr17:80147009-80147139 | chr17:80147003-80147139 | chr17:80147003-80147139 | yes |
| T2T-CHM13v2.0 | chr17:81047404-81047534 | chr17:81047398-81047534 | chr17:81047398-81047534 | yes (identical sequence) |

Plus-strand reference of the recommended span (136 bp):
`CCTCGCTGCCGCTGCCGACCTCGCTGTGCCGCTGCCGACCTCGCTGCCGCTGCCGACCTCGCTGTGCCGCTGCCGACCTCGCTGTGCCGCTGCCGACCTCGCTGTGCCGCTGCCGACCTCGCTGTGCCGCTGCCGA`
Gene orientation (5'->3' toward the ATG) parses as A A A A B A B:
`TCGGCAGCGGCACAGCGAGG x4 | TCGGCAGCGGCAGCGAGG | TCGGCAGCGGCACAGCGAGG | TCGGCAGCGGCAGCGAGG`.
A partial unit `TCGGCAGCGG` follows, then `CGCGCGCTGTGCTCTTCCGCGGACTCTGAATCATG...`. This partial unit is part of the conserved suffix.

Flanks (plus strand, 50 bp, identical in all builds):
- left (genomic 5' = gene 3' side, toward the ATG): `GTCGCCATGATTCAGAGTCCGCGGAAGAGCACAGCGCGCGCCGCTGCCGA`
- right (genomic 3' = gene 5' side, toward the TSS): `GAACAGACGCCTTAAGTATGCGAAAGCGAGAGACGTGCGTGCGTACGTGC`

## Repeat structure (gene orientation)
| Unit | Sequence | Length | Note | Source |
|---|---|---|---|---|
| A | TCGGCAGCGGCACAGCGAGG | 20 | the main normal unit | STRipy summary of Favaro 2014 |
| B | TCGGCAGCGGCAGCGAGG | 18 | lacks CA | same |
| C | TCGGCAGCGGCGCAGCGAGG | 20 | A with A>G at position 12; enriched on pathogenic alleles | same |

- Normal pattern (97% of controls): A x(2-9), then B, A, B, giving 5-12 total units (STRipy summary of PMID 24360810). The reference has n=4, so 7 units.
- Pathogenic pattern: A, then C x(12-13), then A, B, giving 15-16 total. One unaffected individual carried A C x9 A (STRipy).
- Hsia et al. 2018 (PMID 29922329; abstract not read, STRipy summary only) report 2-17 total units in unaffected people, including heterozygous carriers of the disease-type motif.
- STRchive gives one motif per orientation and a phase-shifted 20-mer (`GCCGCTGCCGACCTCGCTGT` reference orientation). That loses the A/B/C distinction. The TRGT and EH catalogs both model it as a single-motif STR (`(GCCGCTGCCGACCTCGCTGT)*`), which miscounts B-containing alleles (inferred).
- Unified grammar used in the pack: prefix [A]; body = (A* B) for normal-type or (C+) for disease-type, with mixtures allowed; suffix [A, B]. Reference = A | A A A B | A B. Total count = 1 + body + 2.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Richieri-Costa-Pereira syndrome (Robin sequence, cleft mandible, laryngeal and limb anomalies) | STRchive; PMID 24360810 |
| OMIM / MONDO | 268305 / MONDO:0009998 | STRchive; GeneFoundry MONDO |
| Validity | GenCC strongest Definitive (5 submitters). No ClinGen curation | GeneFoundry gencc / clingen |
| Inheritance | AR: biallelic expansion, or expansion + in-trans missense (p.Asp270Gly from STRipy; the Favaro abstract says only "missense ... UPF3B interaction") | PMID 24360810 |
| Mechanism | Hypomorphic LoF: reduced EIF4A3 transcript in WBC and mesenchymal cells | PMID 24360810 |
| Onset / penetrance | Congenital. 14-unit alleles go with a milder phenotype (Bertola 2018, PMID 29112243) | |
| Population | Mostly Brazilian families (founder), plus one French patient and one English patient of African ancestry. 49 cases as of 2023 (STRchive) | STRchive; PMID 29112243 |

## Ranges (unit = total 18/20-nt units)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| Favaro 2014 (PMID 24360810) | 3-12 (520 controls) | - | 14-16 |
| STRchive | 1-12 | 13 | 14-16 |
| STRipy | 2-12 | - | >=14 |
| STRipy population table (all; dataset unverified) | 2: 14, 3: 12, 4: 183, 5: 222, 6: 391, 7: 1388, 8: 1468, 9: 770, 10: 398, 11: 99, 12: 27 | 13: 5 | 14: 1 (EAS), 17: 1 (EAS) |

Ancestry: modes are 7-8 in every superpopulation. AFR has a wider spread (2-13). EAS has the rare 13, 14 and 17 alleles.
**Choice:** normal 2-12 (STRipy, which is population-based), intermediate 13, pathogenic 14-16, with 17 recorded as seen in a population sample. Length alone is not diagnostic. The pack carries composition (C-content) as a separate classifier input (inferred from PMID 24360810 and STRipy).

## Variant catalog
| Variant | Type | Position rule | Class |
|---|---|---|---|
| A C{12,13} A B (15-16 units) | motif-replacement expansion | body | pathogenic (biallelic) |
| 14-unit alleles | expansion | body | pathogenic, milder (PMID 29112243) |
| A^n B A B, n 2-9 (5-12 units) | length polymorphism | body | benign |
| EIF4A3 missense in trans (e.g. p.Asp270Gly, unverified from primary text) | SNV, CDS | outside repeat | pathogenic in trans |

## Assays and callers
- Clinical: 5' UTR PCR + Sanger, which resolves unit composition (PMID 24360810, 29112243). Exome/short-read pipelines do not detect it reliably (STRchive `detection`).
- Short-read callers: the ExpansionHunter STRchive catalog uses `(GCCGCTGCCGACCTCGCTGT)*`. Alleles of at most about 16 x 20 = 320 bp may be spanned by 2x150 PE fragments, but not by single reads (inferred).
- Long reads: TRGT (STRchive catalog lists both orientations as MOTIFS). TRGT/vamos could report the composition if given the A/B/C alphabet (inferred).

## Calibration data
- Exists: population length tables (STRipy; gnomAD STR https://gnomad.broadinstitute.org/short-tandem-repeat/EIF4A3, not inspected). STRchive's gnomAD summary (`data/plots/gnomad.json`) has `values` of 0 for every population across about 18.5k genomes. I read `values` as the percentage of individuals with a pathogenic genotype (inferred). Allele structure classes come from Favaro 2014 (520 controls; patterns reported, Sanger data in supplement, not accessed).
- Missing: per-allele structure strings for controls, needed to estimate the A->A vs A->B and C->C transitions; any long-read population data on composition; frequency of C units on normal-length alleles.

## Draft locus pack
```yaml
id: EIF4A3_RCPS
identity:
  gene: EIF4A3
  hgnc: HGNC:18683
  mane_select: NM_014740.4   # ENST00000649764.2
  strand: "-"
  disease: {name: "Richieri-Costa-Pereira syndrome", omim: "268305", mondo: "MONDO:0009998", inheritance: AR}
coordinate_convention: bed_0based_half_open
coordinates:
  hg19:  {chrom: chr17, start: 78120802, end: 78120938}
  hg38:  {chrom: chr17, start: 80147003, end: 80147139}
  chm13: {chrom: chr17, start: 81047398, end: 81047534}
orientation: gene
flanks:   # plus strand
  left:  GTCGCCATGATTCAGAGTCCGCGGAAGAGCACAGCGCGCGCCGCTGCCGA
  right: GAACAGACGCCTTAAGTATGCGAAAGCGAGAGACGTGCGTGCGTACGTGC
unit_alphabet:
  A: TCGGCAGCGGCACAGCGAGG
  B: TCGGCAGCGGCAGCGAGG
  C: TCGGCAGCGGCGCAGCGAGG
structure:
  prefix: [A]
  body: {states: [A, B, C], end_states: [B, C]}
  suffix: [A, B]
reference_allele: [A, A, A, A, B, A, B]
haplotype_classes:          # two transition matrices; class chosen per haplotype
  normal:
    transitions: {START: {A: 1.0}, A: {A: 0.80, B: 0.20}, B: {END: 1.0}}   # ponytail: p chosen so mean body ~5 -> total ~8; refit from Favaro supplement
  disease:
    transitions: {START: {C: 1.0}, C: {C: 0.92, END: 0.08}}              # mean ~12.5 C units
count_convention: "total 18/20-nt units incl. prefix and suffix"
length_model:
  normal: {dist: categorical, source: stripy_all, values: {2: 14, 3: 12, 4: 183, 5: 222, 6: 391, 7: 1388, 8: 1468, 9: 770, 10: 398, 11: 99, 12: 27, 13: 5}}
  disease: {dist: categorical, values: {14: 0.2, 15: 0.3, 16: 0.5}}   # (inferred) 16 most frequent per PMID 29112243
  thresholds: {normal_max: 12, intermediate: [13, 13], pathogenic_min: 14}
variants:
  - {id: rcps_expansion, kind: structure, rule: "haplotype_class == disease and total >= 14", class: pathogenic, zygosity_rule: "biallelic or in trans with LoF/missense"}
  - {id: d270g, kind: snv, hgvs_p: "p.Asp270Gly", class: pathogenic_in_trans, verified: false}
assay:
  pcr_sanger: {resolves_composition: true}
protein_consequence: none   # 5' UTR; hypomorphic expression effect
provenance:
  identity: "GeneFoundry HGNC HGNC:18683 (MANE NM_014740.4)"
  disease: "STRchive; GeneFoundry MONDO/GenCC; PMID:24360810"
  coordinates: "STRipy start (stripy.org/database/EIF4A3) converted to 0-based; verified UCSC hg19/hg38/hs1 2026-11-10; STRchive start truncates 6 nt"
  flanks: "UCSC getData 2026-11-10"
  unit_alphabet: "STRipy summary of Favaro 2014 (PMID:24360810); A/B confirmed in reference by sequence parse"
  structure: "(inferred) unified from normal A^nBAB and disease AC{12,13}AB patterns"
  reference_allele: "UCSC sequence parse (this work)"
  transitions: "(inferred) placeholder probabilities; no per-allele data accessed"
  length_model.normal: "STRipy population table"
  length_model.disease: "PMID:24360810, PMID:29112243"
  thresholds: "STRchive (13 intermediate), STRipy (normal 2-12)"
```

## Gaps
- The Favaro 2014 full text and supplement (per-allele structures) were not read. The A/B/C definitions and patterns come from STRipy's summary, not the primary paper.
- Hsia 2018 (PMID 29922329) was not read.
- The transition probabilities are placeholders.
- The structure of 14-unit and 17-unit alleles is unknown. So is whether C units occur in the body of normal alleles at rates above zero.
- The dataset behind STRipy's population table and its unit-counting method are not confirmed. They may count total units differently from Favaro.
- The in-trans missense (p.Asp270Gly) is taken from STRipy and was not verified in ClinVar or the paper.
- gnomAD STR distributions were not inspected.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/RCPS_EIF4A3.overlay.json](overlays/RCPS_EIF4A3.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
