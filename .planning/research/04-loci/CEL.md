# CEL coding VNTR (MODY8 / CEL-MODY; CEL-HYB pancreatitis risk)

**Summary (≤10 lines)**
- 33-bp coding VNTR (11 aa, `VPPTGDSGAPP`) at the 3′ end of CEL exon 11 (MANE NM_001807.6), plus strand. Common alleles have 3 to 23 repeats, most often 16 (PMID 27802312).
- MODY8 (AD, ClinGen Moderate) is caused by **single-base deletions in the C-tract of proximal repeats** (DEL1, DEL4, and per El Jellas 2022, segment 5). These cause a proteotoxic gain of function. Distal deletions (DEL9, DEL13) are not proteotoxic (PMID 33862081). Single-base insertions are common and benign, except possibly in repeats 1-4 (PMID 38483348).
- So **pathogenicity is a function of (variant class × repeat index)**, not of length. The pack needs a position-dependent variant rule.
- Structural alleles: **CEL-HYB1** (a CEL-CELP crossover that deletes part of the locus, a chronic pancreatitis risk allele, OR 5.2; PMID 25774637), CEL-HYB2 (Asian, no association; PMID 26946345) and a CEL duplication hybrid. These fall outside a single-VNTR Markov model and need a separate SV module.
- Coordinates are verified by sequence in all three builds. GRCh38 and GRCh37 have 17 repeats (identical sequence). **CHM13 has 16 repeats plus a 1-bp C insertion in a distal repeat** (inferred from alignment). The T2T reference is therefore a CEL-INS allele and must not be used as the wild-type template.
- Unit alphabet: one consensus unit (R) plus 7 variant units with fixed positions. The reference shows a fixed prefix (segments 1-2), a near-uniform body, and a fixed suffix (last 2-3 segments). No published unit-order tables were found.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene / HGNC | CEL, HGNC:1848, 9q34.13 | GeneFoundry hgnc_get_gene |
| OMIM gene | 114840 | HGNC |
| Ensembl / Entrez | ENSG00000170835 / 1056 | HGNC |
| UniProt | P19835 (753 aa) | GeneFoundry uniprot |
| MANE Select | ENST00000372080.8 / NM_001807.6 | HGNC; Ensembl REST (mane=1) |
| Exon | 11 of 11 (GRCh38 133070987-133071861); CDS 133062003-133071764 | Ensembl REST |
| Strand | + | Ensembl; STRchive |
| Neighbour | Pseudogene CELP (OTTHUMG00000020857) downstream; recombination partner for CEL-HYB | PMID 25774637 methods |

## 2. Coordinates (1-based closed)

| Build | Coordinates | Length | Source |
|---|---|---|---|
| GRCh38 | chr9:133071178-133071737 | 560 bp (16 × 33 + 32) | STRchive `start_hg38`=133071177 (0-based) |
| GRCh37 | chr9:135946565-135947124 | 560 bp | STRchive |
| CHM13v2 | chr9:145285334-145285861 | 528 bp (16 × 33) | STRchive `start_t2t` |

- Checked against sequence from the UCSC API (hg38, hg19, hs1). The 30-bp flanks are identical in all three builds. Left: `TGCCCACAGTGACCGACCAGGAGGCCACCC`. Right: `CAGATGCCTGCAGTCATTAGGTTTTAGCGT`. T2T is **verified**, not lifted over.
- STRchive coordinates are 0-based starts (inferred: the slice length equals end − start, and the VWA1 ClinVar anchor confirms the convention). STRipy has no CEL entry (68-locus list, checked 2026-11-10).

## 3. Repeat structure

Segmentation used here is 33-bp windows from the STRchive start. The codon phase is offset by 2 (frame 2 gives `VPPTGDSGAPP`). The poly-C run spans the window junction: `…CCGGGGCCCCCC|CCGTG…` makes a C8 tract, which is the STRchive reference motif `GGCCCCCCCCGTGCCGCCCACGGGTGACTCCGG`.

| Unit | Sequence (+ strand) | Hamming to R |
|---|---|---|
| R (consensus) | CCGTGCCGCCCACGGGTGACTCCGGGGCCCCCC | 0 |
| v0 (segment 1) | CTGTGCCCCCCACAGGGGACTCCGAGGCCACTC | 7 |
| v1 (segment 2) | CCGTGCCCCCCACGGGTGACTCCGAGACCGCCC | 4 |
| v2 | CCGTGCCGCCCACGGGTGACTCCGGCGCCCCCC | 1 |
| v3 | CCGTGCCGCCCACGGGTGACGCCGGGCCCCCCC | 2 |
| v4 | CCGTGACCCCCACGGGTGACTCCGAGACCGCCC | 5 |
| v5 (second-to-last) | CTGTGCCCCCCACGGGTGACTCTGAGGCTGCCC | 6 |
| v6 (last, 32 bp) | CTGTGCCCCCCACAGATGACTCCAAGGAAGCT | 10 |

- GRCh38 / GRCh37 order: `v0 v1 R R R R R R R v2 v3 v2 R v4 R v5 v6` (17 segments).
- CHM13 order, after re-phasing: `v0 v1 R R R R R R v2 v3 [+C] v2 R v4 R v5 v6`. Pairwise alignment (this work) shows one consensus R unit fewer (its position is ambiguous within the R block) and **+1 C at the C-tract after v3** (repeat 10/11 in CHM13 numbering). That matches the common distal INS9/INS10 class, which is benign (PMID 38483348). The in-silico phase shift is what makes CHM13 segments 11-16 look divergent.
- Literature segment numbering (DEL1, DEL4 and so on) counts from the 5′ end of the VNTR and matches this segmentation (segment n = unit n, v0 = segment 1). Verified 2026-11-26: NM_001807.4 (VNTR identical to GRCh38) puts v0 at c.1685; published deletions c.1685delC and c.1686delT (segment 1), c.1785delC and c.1786delG (segment 4) (PMID:33862081 Table 1, PMID:34850019), c.1950delC (DEL9) and c.2082delC (DEL13) all fall in unit n. DEL1 is not in a (C)8 run: it hits the CCCC|T tract at the v0 start. No paper states the exact segment boundary; any phase starting c.1655-c.1685 fits.
- STRchive `details`: 17 imperfect 33-bp motifs, with a stretch of 7 perfect ones.
- **Population unit-identity frequencies were not found.** In mapped alleles, VNTR length varies (3-23), and insertion and deletion position is tied to length (repeat-9 insertions always on 13-repeat alleles; PMID 38483348).

## 4. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Maturity-onset diabetes of the young type 8 (MODY8, CEL-MODY): diabetes plus exocrine dysfunction, lipomatosis, cysts; sometimes hereditary pancreatitis | MONDO; PMID 34850019 |
| OMIM / MONDO | 609812 / MONDO:0012348 | mondo_resolve_disease(OMIM:609812) |
| Validity | ClinGen Moderate (AD), 2023-09-13. GenCC strongest = Strong (4 submitters, Limited to Strong). Orphanet: MONDO:0018911 MODY, Supportive. | clingen; gencc |
| Inheritance | AD | STRchive; ClinGen |
| Mechanism | Frameshift → aberrant, aggregation-prone C-terminal tail → ER stress and UPR (proteotoxic gain of function). Lipase activity is preserved. | PMIDs 21784842, 33862081, 38483348 |
| Onset | 11-17 years (STRchive citing PMID 19760265); diabetes onset <25 years (OMIM via STRchive) | STRchive |
| Prevalence | Rare: found in Norwegian and Danish families; 2 positives among 352 Swedish/Finnish cases plus 58 Czech MODY-negative cases | PMIDs 16369531, 19760265, 34850019 |
| Penetrance | Reduced penetrance proposed for the 1-repeat contraction (sparse evidence) | STRchive citing PMID 19760265 |
| Related | CEL-HYB1 → chronic pancreatitis risk (not MODY8) | PMID 25774637 |

## 5. Length data

| Source | Normal range | Most common | Pathogenic range |
|---|---|---|---|
| Fjeld 2016 (PMID 27802312), German + UK, capillary electrophoresis | 3-23 repeats | 16 | none (no length association with alcoholic CP) |
| STRchive | benign and pathogenic min/max = null; `ref_copies` 17 | — | "difficult to define" |
| PMID 38483348 (Norwegian) | — | 16 (knock-in model); insertion alleles with 13 repeats | — |
| GRCh38 / CHM13 | 17 / 16 | — | — |

**Choice:** `length_model` = empirical over 3-23 with mode 16. The per-length frequencies come from the PMID 27802312 tables (not extracted here, **gap**). Ancestry caveat: all data are Northern European. CEL-HYB2 and Asian length data are not characterised.

## 6. Variant catalog and position rules

| Class | Position rule | Classification | Source |
|---|---|---|---|
| Single-base deletion (C8→C7 in a C-tract), "DEL" | Repeat 1 (DEL1, original family; c.1686delT reported, **unverified**), repeat 4 (DEL4), repeat 5 → pathogenic MODY8. Repeats 9 and 13 → not proteotoxic, no MODY8 evidence | P (proximal); likely benign / VUS (distal) | PMIDs 16369531, 33862081, 34850019 |
| Single-base insertion, "INS" | Distal (INS9, INS10, INS12) → benign, combined allele frequency about 0.075-0.078. Repeats 1-4 → possible exception (aggregation in vitro) | B (distal); VUS (proximal) | PMID 38483348 |
| 1-repeat contraction | Deletion of one 33-bp repeat; reduced penetrance | VUS / low evidence | PMID 19760265 via STRchive |
| delins in segment 12 | c.2041_2042delinsCGG p.(Val681Argfs*6) | reported, weak | PMID 39361122 via STRchive |
| CEL-HYB1 | CEL-CELP crossover deletion hybrid. Carrier frequency 3.7% of non-alcoholic CP cases vs 0.7% of controls | risk allele (CP) | PMIDs 25774637, 36379850, 39730750 |
| CEL-HYB2 | Different hybrid breakpoint (Asian) | no CP association | PMID 26946345 |
| CEL duplication hybrid | Found by fragment analysis, mapped by PCR walking | uncharacterised | PMID 25774637 methods |
| Length polymorphism | 3-23 repeats | benign | PMID 27802312 |

Engine requirement: `variants[].allowed_unit_index` (or ranges) together with a classification that depends on index. MUC1 only needs an allowed unit type. The CEL-HYB alleles need an SV operation that replaces the 3′ part of the locus with CELP sequence (breakpoints in PMID 25774637 supplement, **not retrieved**).

## 7. Assays and callers

| Assay | Notes | Source |
|---|---|---|
| Fluorescent PCR + capillary fragment sizing | VNTR length; also flagged the duplication allele | Torsvik 2010 PMID 19760265; PMID 27802312 |
| Long-range duplex PCR for CEL-HYB | Primers L11F, IAR, CELP-VNTR-R; LA Taq, 1 M betaine. **Sequences in Supplementary Table 3, not retrieved.** | PMID 25774637 |
| LightCycler 480 melting curve (SimpleProbe) for CEL vs CELP | High-throughput CEL-HYB screen | PMID 25774637 |
| Cloning + Sanger of VNTR | Maps the position of DEL and INS | PMIDs 16369531, 38483348 |
| Long-read (PacBio HiFi targeted / WGS) | Gene-proximal VNTR genotyping. Whether CEL is included specifically: unverified | PMID 40193344 |
| Callers | No CEL-specific caller found. Generic: TRGT (PMID 38168995), vamos (37501141), adVNTR (30352806). Short reads fail (GC-rich, the CELP paralog) | (inferred) |

## 8. Calibration data for a Markov matrix

- **Available:** the GRCh38/GRCh37 and CHM13 reference haplotypes (2 distinct alleles); the per-segment variant positions above. The length distribution is in PMID 27802312 (tables not extracted).
- **Missing:** unit-order strings for population alleles. The model must decide whether variant units v2, v3 and v4 sit at fixed positions relative to the 3′ end or move with length. HPRC haplotypes were not examined. The CELP sequence and the hybrid breakpoints were not retrieved.
- Modelling suggestion (inferred): a fixed prefix `[v0, v1]`, a body of R with low-probability v2/v3/v4 states, and a fixed suffix `[v5, v6]`. With no order data, body transitions should be fitted to the reference haplotypes and flagged as low-confidence.

## 9. Draft locus pack

```yaml
identity:
  id: CEL_VNTR
  gene: CEL
  hgnc: HGNC:1848
  transcript: {mane_select: NM_001807.6, ensembl: ENST00000372080.8}
  region: exon_11
  strand: "+"
  disease: {name: MODY8, omim: "609812", mondo: MONDO:0012348, inheritance: AD}
coordinates:   # 1-based closed
  GRCh38: {chrom: chr9, start: 133071178, end: 133071737, ref_units: 17}
  GRCh37: {chrom: chr9, start: 135946565, end: 135947124, ref_units: 17}
  CHM13v2: {chrom: chr9, start: 145285334, end: 145285861, ref_units: 16, note: "carries distal +1C (CEL-INS); not wild-type template"}
flanks:
  anchor_left_ref:  TGCCCACAGTGACCGACCAGGAGGCCACCC
  anchor_right_ref: CAGATGCCTGCAGTCATTAGGTTTTAGCGT
unit_alphabet:
  length: 33
  codon_phase_offset: 2
  units:
    R:  CCGTGCCGCCCACGGGTGACTCCGGGGCCCCCC
    v0: CTGTGCCCCCCACAGGGGACTCCGAGGCCACTC
    v1: CCGTGCCCCCCACGGGTGACTCCGAGACCGCCC
    v2: CCGTGCCGCCCACGGGTGACTCCGGCGCCCCCC
    v3: CCGTGCCGCCCACGGGTGACGCCGGGCCCCCCC
    v4: CCGTGACCCCCACGGGTGACTCCGAGACCGCCC
    v5: CTGTGCCCCCCACGGGTGACTCTGAGGCTGCCC
    v6: CTGTGCCCCCCACAGATGACTCCAAGGAAGCT   # 32 bp terminal
structure:
  prefix: [v0, v1]
  body: markov
  suffix: [v5, v6]
transitions:
  order: 1
  matrix: fit_to_reference_haplotypes   # placeholder; low confidence
  reference_body_GRCh38: [R,R,R,R,R,R,R,v2,v3,v2,R,v4,R]
length_model:
  kind: empirical
  support: [3, 23]
  mode: 16
  data: PMID 27802312 tables (to extract)
variants:
  - {id: DEL_proximal, op: delete_1bp_in_Ctract, unit_index: [1, 5], class: pathogenic}
  - {id: DEL_distal, op: delete_1bp_in_Ctract, unit_index: [6, last], class: likely_benign_or_vus}
  - {id: INS_proximal, op: insert_1C_in_Ctract, unit_index: [1, 4], class: vus}
  - {id: INS_distal, op: insert_1C_in_Ctract, unit_index: [5, last], class: benign}
  - {id: CONTRACTION_1, op: delete_unit, class: vus_reduced_penetrance}
  - {id: CEL_HYB1, op: structural_hybrid_with_CELP, class: risk_allele_CP, breakpoints: unverified}
assay:
  fragment_analysis: {source: PMID 19760265, primers: unverified}
  cel_hyb_lr_pcr: {primers: [L11F, IAR, CELP-VNTR-R], sequences: unverified, source: PMID 25774637}
protein_consequence:
  wt_repeat_aa: VPPTGDSGAPP
  frameshift_effect: aberrant tail length depends on unit_index (proximal = longest = proteotoxic)
provenance:
  identity: GeneFoundry hgnc, mondo, clingen, gencc (2026-11-10); Ensembl REST
  coordinates: STRchive-loci.json (0-based starts converted); verified by UCSC API sequence
  unit_alphabet: derived here from GRCh38 sequence
  structure: inferred from GRCh38 + CHM13 sequence
  transitions: none published; placeholder
  length_model: PMID 27802312
  variants: PMIDs 16369531, 33862081, 34850019, 38483348, 19760265, 25774637, 26946345, 39361122
  assay: PMIDs 19760265, 25774637, 27802312
  protein_consequence: translation here; PMID 33862081
```

## Gaps
1. Resolved 2026-11-26 (see section 3): literature segment n = unit n here; DEL1 c.1686delT and c.1685delC confirmed (PMID:33862081, PMID:34850019). Open: DEL5 has no published c. position.
2. Per-length allele frequencies (PMID 27802312 tables) were not extracted. No non-European length data.
3. CEL-HYB1 and HYB2 breakpoints, the CELP VNTR sequence, and the CEL-HYB primer sequences (Supplementary Table 3, PMID 25774637) were not retrieved.
4. No population unit-order data: the transition matrix is a placeholder.
5. HPRC haplotypes were not examined. CHM13 is a CEL-INS allele (inferred), so it is not a clean template.
6. Where the 1-repeat-contraction allele was reported and how it was classified: only through STRchive (PMID 19760265 abstract not read).
7. Engine feature needed: variant rules indexed by repeat position, and a hybrid-allele SV operation.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/MODY8_CEL.overlay.json](overlays/MODY8_CEL.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
