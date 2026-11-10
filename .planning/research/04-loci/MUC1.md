# MUC1 coding VNTR (ADTKD-MUC1)

**Summary (≤10 lines)**
- 60-bp coding VNTR in MUC1 exon 2, minus strand, about 80% GC. Alleles have about 20 to 125 units (GeneReviews NBK153723). The disease is caused by a frameshift in one unit (dupC in the C7 tract in about 90 to 95% of families), not by a change in length.
- No MANE Select exists (HGNC `mane_select` is empty). NCBI lists RefSeq Select NM_001371720.2 / NP_001358649.2. GRCh38 represents the array poorly: 3,753 bp, not a multiple of 60. GRCh37 collapses it to 1,068 bp.
- **T2T-CHM13 holds a clean 45-unit haplotype.** Every unit matches the MucOneUp alphabet exactly (decoded here, see below). That gives one more full haplotype for calibration and a better reference than hg38.
- The MucOneUp alphabet has 36 units of 60 bp (config.json:2-38). The VNtyper motif FASTA has 34 units, and three of them (L, R, S) differ from MucOneUp by 1 bp each. **This must be reconciled before the pack is frozen.**
- The MucOneUp transition matrix (config.json:66-189) matches first-order maximum-likelihood counts from about 36 Wenzel 2018 structures (PMID 29520014). The length model is a normal distribution (config.json:190-196), which contradicts the bimodal data and the docs.
- One rule covers every pathogenic VNTR frameshift found so far: a net indel of +1 (mod 3) inside any unit enters the MUC1fs frame. In-frame indels are benign or synthetic.
- Error found: MucOneUp cites "Olinger 2020, PMID:32647000", but that PMID is a paper about bats. The correct PMID is **32450155** (config.json:239, 255, 270).

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene / HGNC | MUC1, HGNC:7508, 1q22 | GeneFoundry hgnc_get_gene |
| OMIM gene | 158340 | HGNC; STRchive `omim_gene` |
| Ensembl / Entrez | ENSG00000185499 / 4582 | HGNC |
| UniProt | P15941 (canonical 1,255 aa) | GeneFoundry uniprot_get_protein |
| MANE Select | **None.** HGNC `mane_select: []` | GeneFoundry hgnc_get_gene |
| RefSeq Select | NM_001371720.2 → NP_001358649.2 (1,230 aa) | NCBI Datasets v2 product_report (gene 4582) |
| GeneReviews transcript | NM_002456.5 / NP_002447.4 | NBK153723 Table 6 |
| Region | Coding exon 2 (STRchive `location_in_gene`). On T2T, NM_001371720.2 exon 2 is 154327779-154330873 and contains the whole array. On GRCh38, NCBI splits the same transcript into 11 blocks across the array (inferred: the reference does not match the transcript). | STRchive; NCBI Datasets |
| Strand | − | STRchive `gene_strand`; Ensembl |

## 2. Coordinates (1-based closed, unit 1 through unit 9)

| Build | tralala choice | MucOneUp | STRchive (0-based start as given) | VNtyper array heuristic | Length |
|---|---|---|---|---|---|
| GRCh38 | chr1:155188487-155192239 | config.json:44 | 155188505-155192239 | 155188530-155192010 (vntyper/config.json:88-91) | 3,753 bp (62.55 × 60) |
| GRCh37 | chr1:155160963-155162030 | config.json:49 | 155160981-155162030 | 155161000-155161810 (vntyper/config.json:82-85) | 1,068 bp |
| T2T-CHM13v2.0 | chr1:154328103-154330802 | — | 154328121-154330802 | — | 2,700 bp = 45 × 60 |

- How the choice was made: the last 25 bp of MucOneUp's left flank and the first 25 bp of its right flank (config.json:42-43) were located in sequence fetched from the UCSC API (hg38, hg19, hs1). The array is what lies between them. For hg38 and hg19 this reproduces MucOneUp's `vntr_region` exactly. The T2T coordinates come from the same procedure, so they are **verified by sequence**, not lifted over.
- STRchive starts 18 to 19 bp further into the array than MucOneUp on every build. Its start values are 0-based (shown on VWA1, where the ClinVar VCF anchor is at 1435798). STRchive's boundary trims part of unit 9. tralala keeps the MucOneUp boundary because the unit alphabet is defined against it.
- 30-bp anchors in reference orientation are identical in all three builds. Left: `AGAGGTGCCGTTGTGCACCAGAGTAGAAGC`. Right: `TTCTCCACCTGGGGTAGAGCTTGCATGACC`.
- MucOneUp's flank constants are 10 kb each and are given in gene orientation (config.json:40-51). The hg19 and hg38 flank strings differ.

## 3. Repeat structure

**Unit alphabet.** MucOneUp config.json:2-38 has 36 units, all 60 bp, in gene (coding) orientation. Read in frame 0, unit X translates to `AHGVTSAPDTRPAPGSTAPP`. Hamming distance from X (computed here):

| Class | Units (distance to X) |
|---|---|
| Fixed prefix | 1 (48), 2 (35), 3 (24), 4 (11), 4p (11), 5 (5) |
| Body | X (0); 1 bp: C, D, F, H, I, M, O, P, Q, R, V, W; 2 bp: B, G, bJ; 3 bp: E, K, L, N, S, aH, 5C; 4 bp: A; 5 bp: J |
| Pre-suffix / suffix | V (1, the entry to the terminal block), 6 (5), 6p (4), 7 (27), 8 (29), 9 (31) |

- **VNtyper** (reference/MUC1_motifs_Rev_com.fa): 34 units, reverse-complemented. It has the same names minus `aH` and `bJ` (both from Vrbacká 2025). Reverse-complement mismatches against MucOneUp (1-based position in the MucOneUp unit):
  - L: pos 49, G (MucOneUp) vs A (VNtyper)
  - R: pos 20, C vs G
  - S: pos 18, G vs A
  - Which is correct is **unverified**. VNtyper also ships 9 code-adVNTR repeat units (reference/code-adVNTR_RUs.fa) and 551 merged pairwise motifs (reference/All_Pairwise_and_Self_Merged_MUC1_motifs_filtered.fa).
- **Structural grammar** (MucOneUp docs/getting-started/concepts.md:114-123):
  - Prefix: 1-2-3-4|4p-5 (fixed).
  - Body: a Markov chain over the body units.
  - Suffix: V → 6|6p → 7 → 8 → 9. The config allows 6p → 8 with p = 0.05.
  - The suffix units count toward total length.
- **T2T-CHM13 haplotype (decoded here, 45/45 exact matches):** `1-2-3-4-5-C-X-D-E-C-X-X-X-A-A-B-X-X-X-X-B-A-A-B-X-X-X-X-X-X-G-A-B-X-X-X-X-X-X-X-V-6-7-8-9`
- **GRCh37:** units 1-2-3-4-5-C decode, then nothing more matches exactly (collapsed or misassembled). **GRCh38:** the array is not tiled by exact 60-mers (GeneFoundry and VNtyper both treat it as heuristic).
- Interruptions: none in the STR sense. Heterogeneity is carried by the unit identities.
- Unit frequencies in the Wenzel 2018 structures (35 parsed here): X 1,109, A 296, B 195, C 96, E 56, D 47, V 47, G 46, 6p 19, 6 16, F 13, J 5, I 3, H 2, singletons N, R, L, P, Q, 4p.
- Vrbacká 2026 (PMID 41961547): 215 unique alleles built from **80 distinct units**, 46 of them novel. MucOneUp has 36, so the alphabet is incomplete.

## 4. Disease

| Field | Value | Source |
|---|---|---|
| Disease | ADTKD-MUC1 (tubulointerstitial kidney disease, autosomal dominant, 2) | MONDO via GeneFoundry |
| OMIM / MONDO | 174000 / MONDO:0020726 | mondo_resolve_disease(OMIM:174000) |
| Validity | ClinGen Definitive (AD), 2021-01-13. GenCC: Definitive is strongest, 5 submitters, range Limited to Definitive, no conflict. | clingen_get_gene_validity; gencc_get_genes_curations |
| Inheritance | AD; de novo cases occur (PMID 42498060) | STRchive |
| Mechanism | Frameshift → MUC1fs neoprotein with toxic gain of function (accumulates in ERGIC). No loss-of-function alleles are known. | GeneReviews NBK153723:0041 |
| Onset | ESKD at 16 to 70 years | STRchive (PMID 41000883; GeneReviews) |
| Prevalence | About 1-4/1,000,000 (likely underestimated) | STRchive / GeneReviews |
| Penetrance | High (unverified; no figure retrieved) | — |
| Modifier | Fast progressors have fewer units on the wild-type allele and more on the mutant allele, explaining about 6% of variance | Vrbacká 2025/2026 (PMIDs 41000883, 41961547) |

## 5. Length data

| Source | Value | Note |
|---|---|---|
| GeneReviews NBK153723 | 20-125 units | Normal range; no pathogenic length range applies |
| STRchive | 20-125 copies (about 1.5-5 kb); benign/pathogenic min/max = null | `details` field |
| Gamaarachchi 2025 (PMID 41285770, via STRchive) | 20 haplotypes, 40-83 copies | Small set |
| MucOneUp data/examples/vntr_database.tsv (Wenzel 2018) | 44 alleles, 42-85, **bimodal**: 22 alleles in 42-52, 22 in 69-85 (recomputed here) | Ancestry: German ADTKD families (inferred from source) |
| MucOneUp config.json:190-196 | normal, mean 60, min 20, max 130 (median 70 is informational) | Active config |
| MucOneUp docs/reference/configuration.md:230-233 | mean 63.3, min 42, max 85 | Docs disagree with the config |
| T2T-CHM13 | 45 | This work |

**Choice:** the default `length_model` is an empirical histogram over the Wenzel 2018 lengths (or a two-component mixture), clipped to 20-125 (GeneReviews). Reason: a single normal distribution misrepresents the bimodality. Ancestry caveat: every calibration set is European-heavy (Wenzel, Czech/US for Vrbacká). No ancestry-stratified MUC1 length data was found.

## 6. Variant catalog (position rules)

Rule (inferred from GeneReviews "always the same MUC1fs"): an indel inside any VNTR unit is pathogenic-class when its net length ≡ +1 (mod 3), i.e. +1, −2, +4, −5, +16, +25 and so on. In-frame indels (≡ 0 mod 3) do not create MUC1fs. Indels ≡ −1 (mod 3) are not reported (unverified whether they would be pathogenic). The affected unit differs between families but is constant within a family (STRchive).

MucOneUp catalog, config.json:197-502. Positions are 1-based within a unit. An `insert` at `start` inserts before that base (muc_one_up/mutate.py:320-327).

| ID | Change in unit | Net | Allowed units | Class | Source |
|---|---|---|---|---|---|
| dupC | ins C before pos 60 (C7→C8) | +1 | X | pathogenic, about 90-95% of families | Kirby 2013 PMID 23396133; GeneReviews; Vrbacká 2026 "59dupC" |
| dupA | ins A before pos 60 | +1 | X, C | pathogenic | Olinger 2020 **PMID 32450155** (config says 32647000); Vrbacká 2025 |
| insG | ins G before pos 59 | +1 | X | pathogenic | Olinger 2020; GeneReviews Table 6 |
| delinsAT | delins AT at 54-56 | +1 (inferred) | X | pathogenic | Olinger 2020; GeneReviews |
| insCCCC | ins CCCC before 60 | +4 | X | pathogenic | Vrbacká 2025 (doi 10.1101/2025.09.06.673538) |
| delGCCCA | del 1-5 | −5 | 22 body units | pathogenic | Saei 2023 PMID 37456840 |
| ins25bp | ins 25 bp before 31 | +25 | A, B, J, K, N, S, X | pathogenic | Saei 2023 |
| insC_pos23, insG_pos58, insG_pos54, insA_pos54, del18_31 (−14), ins16bp | see config.json:357-447 | all ≡ +1 | various | pathogenic | Vrbacká 2025 |
| dupGCCGGCCCCGGGTCC (15 bp) | in VNTR | +15 ≡ 0? | — | listed as frameshift by GeneReviews; the arithmetic does not fit (**unverified**, possibly a misprint) | GeneReviews Table 6 |
| delAG before the VNTR | hg19 g.155161911_155161912del | −2 | non-VNTR | pathogenic (<1%) | Yamamoto 2017 via GeneReviews |
| insCCC, insCCCCCC, delCCC, del3bp_pos30, bigDel, snpA | in-frame or test edits | 0 mod 3 | X | `synthetic`, benign controls | config.json:330-356, 448-501 |

Benign variation: unit substitutions (the alphabet itself) and length polymorphism. Bensouna 2025 (PMID 39325540) calls the same event "27dupC" under a different numbering. **Nomenclature is not standardised.** The pack should store the in-unit coordinate plus the unit index.

## 7. Assays and callers

| Assay / tool | Notes | Source |
|---|---|---|
| Long-range PCR + SMRT | Primers F `GGAGAAAAGGAGACTTCGGCTACCCAG`, R `GCCGTTGTGCACCAGAGTAGAAGCTGA`; product 500-15,000 bp | MucOneUp config.json:540-551; Wenzel 2018 PMID 29520014 |
| PacMUC1 SMRT protocol | 300 individuals | Vrbacká 2026 PMID 41961547 |
| Targeted long-read VNTR | Detects de novo cases | Wenzel 2026 PMID 42498060 |
| MwoI digest + probe extension / mass spec (Broad, CLIA) | Detects dupC (and dupA); about 85-90% of families | Kirby 2013; Blumenstiel 2016 PMID 27157321; Vrbacká 2026 |
| SNaPshot-style primer extension | PCR F `GGCCGGCCCCGGGCTCCACC`, R `TGTCACCTCGGCCCCGGA`; MwoI `GCNNNNNNNGC`; extension primer `CGGGCTCCACCGCCCCCCC`; mutant gives C (black, dTAMRA) | MucOneUp config.json:582-630 (which paper is the origin is unverified) |
| VNtyper / VNtyper 2 | Kestrel k-mer (k=20) on short reads; motif filters exclude terminal units 6/6p/7/8/9 | Saei 2023 PMID 37456840; vntyper/scripts/kestrel_config.json:49-56; preprint doi 10.64898/2026.05.27.26352937 |
| adVNTR / code-adVNTR | Profile-HMM genotyping | PMIDs 30352806, 35982790 |
| TRGT, vamos | Long-read genome-wide TR genotyping and annotation | PMIDs 38168995, 37501141 |
| Immunohistochemistry for MUC1fs | Independent of genotype | Živná 2018 PMID 29967284 |

## 8. Calibration data for the Markov matrix

- **Available:**
  - Wenzel 2018: 44 alleles, about 36 unique structures, in the MucOneUp repo (data/examples/vntr_database.tsv). The current matrix was fitted to these.
  - T2T-CHM13: 1 haplotype, decoded above.
  - Vrbacká 2026: 215 alleles and 80 units (PMC13641500). Whether per-allele unit strings are in its supplement is **unverified**.
  - Gamaarachchi 2025: 20 haplotypes.
  - Plender 2026 mucin pangenome, medRxiv (PMID 42428052): title only, whether it uses HPRC is unverified.
  - HPRC assemblies: not examined.
- **Recomputed check:** from 35 parsed structures, 3→4 = 34/35 (config 35/36), C→X = 0.802 (config 0.798), A→B = 0.439 (config 0.443), V→6p = 0.383 (config 0.396). Matches to within one structure.
- **Missing:**
  - Population-scale, ancestry-labelled unit strings.
  - The 44 units not in the MucOneUp alphabet.
  - Higher-order or position-dependent effects: the prefix region C-X-D-E-C recurs, which suggests position dependence a first-order chain cannot capture.
  - Joint length-by-structure modelling.

## 9. Draft locus pack

```yaml
identity:
  id: MUC1_VNTR
  gene: MUC1
  hgnc: HGNC:7508
  transcript: {mane_select: null, refseq_select: NM_001371720.2, legacy: NM_002456.5}
  region: coding_exon_2
  strand: "-"
  orientation_of_units: gene        # units are coding-strand; engine reverse-complements for + reference
  disease: {name: ADTKD-MUC1, omim: "174000", mondo: MONDO:0020726, inheritance: AD}
coordinates:   # 1-based closed, unit1..unit9
  GRCh38: {chrom: chr1, start: 155188487, end: 155192239, reference_tiles_cleanly: false}
  GRCh37: {chrom: chr1, start: 155160963, end: 155162030, reference_tiles_cleanly: false}
  CHM13v2: {chrom: chr1, start: 154328103, end: 154330802, reference_tiles_cleanly: true, ref_units: 45}
flanks:
  source: MucOneUp config.json constants (10 kb each, gene orientation)
  anchor_left_ref:  AGAGGTGCCGTTGTGCACCAGAGTAGAAGC
  anchor_right_ref: TTCTCCACCTGGGGTAGAGCTTGCATGACC
unit_alphabet:
  length: 60
  file: units/muc1_units.fa         # 36 units from MucOneUp config.json:2-38; L/R/S flagged
  flagged_conflicts: {L: "pos49 G/A", R: "pos20 C/G", S: "pos18 G/A"}
structure:
  prefix: ["1", "2", "3", ["4", "4p"], "5"]
  body: markov
  suffix_entry: V
  suffix: [["6", "6p"], "7", "8", "9"]
transitions:
  order: 1
  matrix: MucOneUp config.json:66-189 (MLE from Wenzel 2018 structures)
  end_state: END after "9"
length_model:
  kind: empirical               # replaces normal(60) in config.json:190-196
  support: [20, 125]
  data: wenzel2018_lengths      # 42-85, bimodal
variants:
  rule: {class: frameshift_into_MUC1fs, net_indel_mod3: 1, scope: any_body_unit}
  catalog: MucOneUp config.json:197-502 (positions 1-based within unit, insert-before semantics)
assay:
  long_range_pcr: {fwd: GGAGAAAAGGAGACTTCGGCTACCCAG, rev: GCCGTTGTGCACCAGAGTAGAAGCTGA, size: [500, 15000]}
  snapshot: MucOneUp config.json:582-630
protein_consequence:
  frame0_wt_repeat: AHGVTSAPDTRPAPGSTAPP
  mutant_motif: RCHLGPGHQAGPGLHR    # config.json:631-645; reproduced by translating X+dupC here
provenance:
  identity: GeneFoundry hgnc/mondo/clingen/gencc (2026-11-10); NCBI Datasets (RefSeq Select)
  coordinates.GRCh38/GRCh37: MucOneUp config.json:44,49; re-derived by flank anchoring on UCSC API
  coordinates.CHM13v2: derived here by flank anchoring on UCSC hs1; STRchive start differs by +18 (0-based)
  unit_alphabet: MucOneUp config.json:2-38; VNtyper reference/MUC1_motifs_Rev_com.fa
  structure: MucOneUp docs/getting-started/concepts.md:114-123
  transitions: MucOneUp config.json:66-189; data/examples/vntr_database.tsv (PMID 29520014)
  length_model: GeneReviews NBK153723; vntr_database.tsv; (choice: this note)
  variants: GeneReviews NBK153723 Table 6; PMIDs 23396133, 32450155, 37456840; Vrbacka 2025 bioRxiv
  assay: MucOneUp config.json:540-551, 582-630; PMID 29520014
  protein_consequence: MucOneUp config.json:631-645
```

## Gaps
1. L, R and S unit sequences disagree between MucOneUp and VNtyper. Check them against the original source (Wenzel 2018 supplement or Vrbacká 2025).
2. The 44 units described by Vrbacká 2026 are missing. It is unverified whether its supplement has per-allele unit strings.
3. MucOneUp cites a wrong PMID for Olinger 2020 (32647000 should be 32450155) at config.json:239, 255, 270.
4. The MucOneUp docs (mean 63.3, 42-85) disagree with config.json (mean 60, 20-130). The normal distribution does not fit the bimodal data.
5. The GRCh38 array cannot be decoded into exact units. Annotation would need a fuzzy decoder (not done here).
6. HPRC and other pangenome haplotypes were not examined. No ancestry-stratified length or structure data was found.
7. Penetrance figure, the original publication for the SNaPshot assay, and the arithmetic of the GeneReviews 15-bp "frameshift": unverified.
8. Whether indels ≡ −1 (mod 3) inside the VNTR are pathogenic: unknown.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/ADTKD_MUC1.overlay.json](overlays/ADTKD_MUC1.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
