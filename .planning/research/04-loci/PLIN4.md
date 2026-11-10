# PLIN4 coding 99-mer VNTR (PLIN4 myopathy, MRUPAV)

**Summary (≤10 lines)**
- 99-bp coding VNTR in PLIN4. Each unit encodes 33 aa (3 × 11-mer amphipathic helix). Minus strand. It lies in exon 5 of MANE NM_001367868.2. The literature calls it "exon 3" (Ruggieri 2020; STRchive "Coding Exon 3"), a transcript-numbering difference.
- **The brief's premise is wrong on two counts.** The disease mechanism is an in-frame **expansion** of whole 99-mer units (normal 29/31 → 37-50), not a frameshift. Ruggieri 2020 is **PMID 32451610**; PMID 32514590 is a cardiac-arrest paper.
- AD myopathy with rimmed, ubiquitin-positive autophagic vacuoles. OMIM 601846, MONDO:0011155. GenCC Moderate (1 submitter). Not in ClinGen.
- Units are highly heterogeneous: 29 units in GRCh38, 28 distinct sequences, pairwise Hamming median 27/99 (max 58). A pure STR model or a single-consensus model does not fit. The pack should treat the reference unit array as the body and model expansions as tandem duplication of unit blocks.
- Coordinates verified by sequence in all builds. GRCh37 and GRCh38 have identical arrays (2,932 bp, about 29 units). CHM13 has 3,130 bp: a 31-unit allele with a 2-unit insertion near unit 19 (inferred by alignment).
- Callers and assays: long-range PCR of the exon (expanded band about 1 kb larger), ONT or PacBio targeted long reads. Short reads and exomes fail. Calibration data is minimal.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene / HGNC | PLIN4, HGNC:29393, 19p13.3 (prev. KIAA1881, alias S3-12) | GeneFoundry hgnc_get_gene |
| OMIM gene | 613247 | HGNC |
| Ensembl / Entrez | ENSG00000167676 / 729359 | HGNC |
| UniProt | Q96Q06 (1,371 aa) | GeneFoundry uniprot |
| MANE Select | ENST00000301286.5 / NM_001367868.2 (8 exons; CDS 4504459-4518272 GRCh38, starting in exon 2) | HGNC; Ensembl REST |
| Exon | MANE exon 5 (GRCh38 4510446-4513701) = coding exon 4 (inferred). Ruggieri 2020 and STRchive say "exon 3" / "Coding Exon 3". | Ensembl REST; PMID 32451610; STRchive |
| Strand | − | Ensembl; STRchive |

## 2. Coordinates (1-based closed)

| Build | Coordinates | Length | Units (99 bp) | Source |
|---|---|---|---|---|
| GRCh38 | chr19:4510728-4513659 | 2,932 bp | 29 full units + 51-bp partial at the 5′ (gene) end + 10-bp partial at the 3′ end | STRchive (0-based start 4510727) |
| GRCh37 | chr19:4510740-4513671 | 2,932 bp (identical to GRCh38) | same | STRchive |
| CHM13v2 | chr19:4494213-4497342 | 3,130 bp | 31 (+198 bp) | STRchive |

- Checked against sequence from the UCSC API. The flanks are identical in all three builds. Left (reference orientation): `GGGCCTCTTGGGGGCTCAGGGCAGTCTGCT`. Right: `GGACATCTTGGAACACACCAGGTCTTTGGC`. T2T is **verified**.
- The STRchive boundaries include partial units (inferred). STRchive `ref_copies` is 31, but the GRCh38 length gives 29.6 copies. The difference is probably because STRchive's copy count follows the 31-unit literature allele (inferred). STRipy has no PLIN4 entry (404 at stripy.org/database/PLIN4; it is absent from the 68-locus list).

## 3. Repeat structure

- STRchive representative motif, gene orientation (99 bp): `AAAGGAACCATCCAGACCGGCGTGGACACCAGTAAGACTGTCCTAACAGGTACCAAGGACACCGTCTGTAGTGGGGTGACTGGTGCCATGAATGTGGCC`. Frame 0 translates to `KGTIQTGVDTSKTVLTGTKDTVCSGVTGAMNVA` (33 aa, computed here).
- Gene-orientation segmentation of GRCh38 (this work): a 51-bp partial prefix (`AGGGCCAAGGATGCCGTGTCCTCCGGGGTGGCCAGCGTGGTGGACGTGGCT`), then 29 × 99-bp units, then a 10-bp tail. Hamming distance of each unit to the STRchive motif, in order: 33, 28, 25, 27, 4, 0, 0, 11, 32, 21, 15, 29, 13, 29, 31, 16, 32, 29, 13, 31, 18, 24, 32, 30, 11, 29, 19, 33, 44.
- **Only units 6 and 7 are identical.** Units 1-4 and 28-29 are the most divergent, giving a natural prefix and suffix. All units are exactly 99 bp: no indels between units in the reference, so the reading frame is preserved.
- CHM13 vs GRCh38: a 198-bp insertion at gene-orientation offset 1934 (the boundary between units 19 and 20). Its best match is GRCh38 units 21-22 (3 mismatches). There is also a reciprocal 99-bp indel pair at offsets 2180 and 2197, about 15 SNVs, and a 2-bp indel pair at 1742-1745 (inferred by alignment). So **unit order varies between haplotypes, not only copy number**.
- Ruggieri 2020: the 33-mer amphipathic domain is "repeated 29 or 31 times" in normal alleles (PMID 32451610).

## 4. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Myopathy with rimmed ubiquitin-positive autophagic vacuolation (MRUPAV), PLIN4-related | STRchive; OMIM via MONDO |
| OMIM / MONDO | 601846 / MONDO:0011155 ("vacuolar neuromyopathy") | mondo_resolve_disease(OMIM:601846) |
| Validity | GenCC Moderate (Ambry, AD). ClinGen: no record. STRchive evidence: Moderate. | gencc; clingen (not_found); STRchive |
| Inheritance | AD | PMIDs 32451610, 40693562 |
| Mechanism | In-frame unit expansion → extra amphipathic repeats → perilipin-4 aggregation that exceeds aggrephagy capacity (gain of function) | PMID 32451610 |
| Onset | 22-66 years; adult onset, slowly progressive distal and/or proximal lower-limb weakness | STRchive (PMIDs 36151849, 37145156, 35499779, 40693562) |
| Penetrance | Not quantified. STRchive tags `anticipation` and `length_affects_onset`, but Llansó 2025 found no clear size-severity correlation. | STRchive; PMID 40693562 |
| Populations | Italian (4-generation family, 22 affected), Chinese, Spanish | PMIDs 32451610, 36151849, 40693562 |

## 5. Length data

| Source | Normal | Intermediate | Pathogenic | Note |
|---|---|---|---|---|
| Ruggieri 2020 (PMID 32451610) | 29 or 31 | — | 40 (+9 units, +297 aa) | 60 ethnic controls lacked the expanded band |
| Llansó 2025 (PMID 40693562) | — | — | 39 and 37 (two Spanish families) | Targeted long-read |
| STRchive | 29-31 | null | 37-50 | Upper bound 50 from Chinese cohorts (inferred; PMID 35499779 not read) |
| GRCh38 / CHM13 | 29 / 31 | | | This work |

**Choice:** normal 29-31 (agreed across sources), pathogenic ≥37 (STRchive, consistent with 37 in Llansó 2025). The intermediate range 32-36 is unknown, so the pack marks it `unknown`, not `benign`. Ancestry caveat: control data are tiny (60 individuals) and population length frequencies are not published.

## 6. Variant catalog

| Class | Rule | Classification | Source |
|---|---|---|---|
| Expansion | +6 or more whole 99-mer units (37-50 total); reading frame preserved | pathogenic | PMIDs 32451610, 40693562; STRchive |
| Normal length polymorphism | 29 or 31 units; unit order varies (CHM13) | benign | PMID 32451610; this work |
| Intermediate 32-36 | — | unknown | — |
| Frameshift in VNTR | **None reported**. The brief's "PLIN4 VNTR frameshift" is not supported. | n/a | Searched PubTator and PubMed (PLIN4 + repeat + myopathy: 6 hits, all expansions) |

Which units are duplicated in pathogenic expansions is **not established** in the abstracts read. Model: duplication of a contiguous internal block (inferred).

## 7. Assays and callers

| Assay | Notes | Source |
|---|---|---|
| Exon PCR + gel | Expanded allele runs about 1,000 bp above wild type (Ruggieri used "exon 3" primers; **sequences not retrieved**, in the supplement) | PMID 32451610 |
| ONT cDNA / genomic long reads | Resolved 31 → 40 | PMID 32451610 |
| Targeted long-read (CRISPR / adaptive / panel) | Llansó 2025; dmTGS panel (PMID 39492694) | PMIDs 40693562, 39492694 |
| Long-read diagnostics in neuromuscular disorders | PMID 38406378 | — |
| Callers | No PLIN4-specific caller found. Generic: TRGT (38168995), vamos (37501141), adVNTR (30352806). Exome sequencing shows high exon coverage as an indirect clue. | PMID 32451610; (inferred) |

## 8. Calibration data

- **Available:** 2 reference haplotypes (GRCh38/GRCh37 29-unit, CHM13 31-unit) and a handful of published expanded alleles (sizes only).
- **Missing:** unit-resolved population haplotypes (HPRC was not examined), which units duplicate in expansions, population length frequencies, and the intermediate range.
- Modelling suggestion (inferred): `body.kind = reference_array` with copy-number operators (duplicate block i..j, k times). A Markov matrix over 28 near-unique units would just memorise the reference.

## 9. Draft locus pack

```yaml
identity:
  id: PLIN4_VNTR
  gene: PLIN4
  hgnc: HGNC:29393
  transcript: {mane_select: NM_001367868.2, ensembl: ENST00000301286.5}
  region: {mane_exon: 5, literature_exon: 3}
  strand: "-"
  orientation_of_units: gene
  disease: {name: PLIN4 myopathy (MRUPAV), omim: "601846", mondo: MONDO:0011155, inheritance: AD}
coordinates:   # 1-based closed
  GRCh38: {chrom: chr19, start: 4510728, end: 4513659, ref_units: 29}
  GRCh37: {chrom: chr19, start: 4510740, end: 4513671, ref_units: 29}
  CHM13v2: {chrom: chr19, start: 4494213, end: 4497342, ref_units: 31}
flanks:
  anchor_left_ref:  GGGCCTCTTGGGGGCTCAGGGCAGTCTGCT
  anchor_right_ref: GGACATCTTGGAACACACCAGGTCTTTGGC
unit_alphabet:
  length: 99
  kind: reference_derived       # U1..U29 extracted from GRCh38 at load time (gene orientation, phase 51)
  representative: AAAGGAACCATCCAGACCGGCGTGGACACCAGTAAGACTGTCCTAACAGGTACCAAGGACACCGTCTGTAGTGGGGTGACTGGTGCCATGAATGTGGCC
structure:
  prefix_partial_bp: 51
  prefix: [U1, U2, U3, U4]
  body: reference_array           # U5..U27
  suffix: [U28, U29]
  suffix_partial_bp: 10
transitions:
  kind: none                      # ponytail: no Markov; block-duplication operator instead. Upgrade when unit-resolved haplotypes exist.
length_model:
  benign: [29, 31]
  intermediate: unknown           # 32-36
  pathogenic: [37, 50]
  normal_weights: {29: unverified, 31: unverified}
variants:
  - {id: EXPANSION, op: duplicate_unit_block, block: internal, target_total: [37, 50], class: pathogenic, frame: preserved}
assay:
  exon_pcr: {expected_shift_bp_per_unit: 99, primers: unverified, source: PMID 32451610}
protein_consequence:
  per_unit_aa: 33
  expansion_effect: in-frame insertion of 33-aa amphipathic repeats; aggregation
provenance:
  identity: GeneFoundry hgnc, mondo, gencc, uniprot (2026-11-10); Ensembl REST
  coordinates: STRchive-loci.json (0-based starts converted); verified by UCSC API sequence
  unit_alphabet: STRchive motif; segmentation of GRCh38 done here
  structure: inferred from GRCh38 and CHM13 sequence
  length_model: PMID 32451610; PMID 40693562; STRchive
  variants: PMIDs 32451610, 40693562
  assay: PMIDs 32451610, 40693562, 39492694
  protein_consequence: PMID 32451610
```

## Gaps
1. PCR primer sequences (Ruggieri supplement) were not retrieved.
2. Which units are duplicated in expanded alleles, and whether expansions are homogeneous blocks: unknown.
3. Population length frequencies (how often 29 vs 31 occurs) and the intermediate range: unknown. Controls in the literature are tiny.
4. The exon-numbering conflict (MANE exon 5 vs "exon 3") must be stated explicitly in any HGVS output.
5. The Yang 2022, Wang 2022 and Maggi 2023 letters were read by title only. The STRchive pathogenic maximum of 50 is not traced to a primary source.
6. HPRC haplotypes were not examined. CHM13 shows that unit order varies between haplotypes.
7. Engine features needed: a `reference_array` body and a `duplicate_unit_block` variant operator.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/MRUPAV_PLIN4.overlay.json](overlays/MRUPAV_PLIN4.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
