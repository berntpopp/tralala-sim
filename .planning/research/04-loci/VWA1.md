# VWA1 exon-1 10-bp repeat (HMNR7)

**Summary (≤10 lines)**
- The reference carries 2 tandem copies of `GGCGCGGAGC` (10 bp) in VWA1 exon 1 (MANE NM_022834.5), plus strand, c.51-c.70 (inferred from the CDS start). The region is extremely GC-rich and is next to the exon-1 splice donor.
- Disease is autosomal recessive distal hereditary motor neuronopathy 7 (HMNR7). OMIM 619216, MONDO:0030977. GenCC Strong. ClinGen has no record.
- **Pathogenicity depends on the reading frame, not on size.**
  - 3 copies = c.62_71dup p.(Gly25Argfs*74): founder allele, ClinVar VCV000830327, Likely Pathogenic, 2 stars.
  - 1 copy = c.62_71del p.(Gly21fs): ClinVar VCV000830324, Pathogenic, 2 stars.
  - Both are loss of function (partial NMD, no detectable protein).
- Ranges disagree. STRipy says pathogenic ≥3. STRchive says no pathogenic range applies, because the frame is what matters. **Chosen: frame rule** (any copy count ≠ 2 that shifts the frame, i.e. n ≢ 2 mod 3, is LoF-class). Observed alleles are 1, 2 and 3 copies.
- Population: gnomAD v4.1 dup AF 9.7e-4 exome (NFE 1.06e-3, 1 homozygote). Del AF 4.2e-5 (ASJ genomes 1.2e-3). STRipy: 6 of 5,008 alleles have 3 copies. Carrier frequency about 1/441 in UK and Western Europe (PMID 39502942).
- Coordinates verified by sequence in hg19, hg38 and CHM13, and checked against the ClinVar VCF anchor. This is the degenerate "pure STR" case of the tralala model: one self-transitioning state with a very short length distribution.

## 1. Identity

| Field | Value | Source |
|---|---|---|
| Gene / HGNC | VWA1, HGNC:30910, 1p36.33 (alias WARP) | GeneFoundry hgnc_get_gene |
| OMIM gene | 611901 | HGNC |
| Ensembl / Entrez | ENSG00000179403 / 64856 | HGNC |
| UniProt | Q6PCB0 | HGNC |
| MANE Select | ENST00000476993.2 / NM_022834.5 (3 exons; exon 1 = 1435690-1435821; CDS 1435749-1439787; 445 aa) | HGNC; Ensembl REST |
| Region | Coding exon 1; the repeat ends 3 bp before the exon-1 donor (`…GGAGC|GCG|GTGAGT`) | Ensembl exon end 1435821; sequence here |
| Strand | + | Ensembl; STRchive |

## 2. Coordinates (1-based closed, both reference copies)

| Build | Coordinates | Source |
|---|---|---|
| GRCh38 | chr1:1435799-1435818 | STRchive / STRipy list 1435798-1435818. The ClinVar VCF anchor of the dup is at 1435798, so 1435798 is the base before the repeat and the listed start is 0-based. |
| GRCh37 | chr1:1371179-1371198 | STRchive / STRipy 1371178; ClinVar GRCh37 anchor 1371178 |
| CHM13v2 | chr1:870159-870178 | STRchive and STRipy (hs1) 870158 |

- Verified with the UCSC API. All three builds read `CTTGCGGCTGGCGCT | GGCGCGGAGC GGCGCGGAGC | GCGGTGAGTGCGGCG`. Each build has exactly 2 copies of the motif.
- 30-bp anchors. Left: `CGGCCTGGCCCTGAGCTTGCGGCTGGCGCT`. Right: `GCGGTGAGTGCGGCGGGCGGCCGGGCCGGG`.
- The cDNA position c.51 = g.1435799 (GRCh38), computed from CDS start 1435749. HGVS 3′ shifting moves the dup and del by 1 to c.62_71, because the base after the array (G) continues the motif.

## 3. Repeat structure

- Motif `GGCGCGGAGC` in reference orientation, which is also gene orientation (+ strand). STRchive gives the rotation `AGCGGCGCGG` as the "pathogenic motif". It is the same repeat with a different phase.
- Partial-motif context (inferred): the upstream `…GGCGCT` resembles the motif start, and downstream `GCGG` is a 4-bp partial copy. Callers must anchor outside these.
- No interruptions and no known unit variants.

## 4. Disease

| Field | Value | Source |
|---|---|---|
| Disease | Neuronopathy, distal hereditary motor, autosomal recessive 7 (HMNR7). Also listed by Orphanet: MONDO:0013947 HMNR5 (Supportive). | GenCC |
| OMIM / MONDO | 619216 / MONDO:0030977 | mondo_resolve_disease(OMIM:619216) |
| Validity | GenCC Strong (Labcorp, PanelApp Australia). ClinGen: not in snapshot. STRchive: Definitive. | gencc; clingen (not_found); STRchive |
| Inheritance | AR (homozygous, or compound heterozygous with another VWA1 variant) | PMID 33559681 |
| Mechanism | Frameshift → partial NMD, no detectable protein → loss of function (zebrafish model supports this) | PMID 33559681 |
| Onset | Mean 2.0 ± 1.4 years (range 0-10; patients aged 6-83 at study); slow progression, ambulation largely preserved | PMIDs 33559681, 39502942; OMIM via STRchive |
| Founder | Shared 220 kb haplotype; the dup arose more than 7,000 years ago | PMID 33559681 |
| Burden | Up to 1% of unexplained hereditary motor neuropathy in Europeans; 14/15 families carried the dup, 10/15 homozygous | PMIDs 33559681, 39502942 |

## 5. Length data (copies of the 10-mer)

| Source | 1 | 2 | 3 | Ranges given |
|---|---|---|---|---|
| STRipy (1000G-like panel; all populations) | — | 5,002 | 6 (AFR 3, EAS 1, EUR 2) | normal 2, pathogenic ≥3 |
| STRchive | — | benign 2 | — | pathogenic range n/a (frame-dependent) |
| gnomAD v4.1 exomes (dup / del as small indels) | AF 4.2e-5 | — | AF 9.7e-4 (NFE 1.06e-3; AFR 7.5e-4; EAS 7.2e-5; SAS 7.7e-5; 1 homozygote) | — |
| gnomAD v4.1 genomes | AF 4.7e-5 (ASJ 1.2e-3) | — | AF 6.7e-4 | — |

**Choice:** `length_model` = categorical {1: 4.2e-5, 2: about 0.999, 3: 9.7e-4} from the gnomAD exome AF (the largest sample), with ancestry-specific overrides available. Pathogenicity comes from the frame rule (STRchive), not from STRipy's "≥3", because STRipy's range would wrongly call the 1-copy allele benign. ClinVar classifies the 1-copy allele Pathogenic, while STRchive says it was "proposed likely pathogenic".

## 6. Variant catalog

| Variant | HGVS (NM_022834.5) | Copies | Class | Evidence |
|---|---|---|---|---|
| Founder dup | c.62_71dup p.(Gly25Argfs*74) (ClinVar "p.Gly25fs"); rs749383814; GRCh38 VCF 1-1435798-T-TGGCGCGGAGC | 3 | LP (ClinVar 2 stars, 14 submitters); P in the literature | VCV000830327; PMID 33559681 |
| Contraction | c.62_71del p.(Gly21fs); same rsID; VCF 1-1435798-TGGCGCGGAGC-T | 1 | P (ClinVar 2 stars) | VCV000830324 |
| 4 copies (+20 bp) | c.52_71dup (hypothetical) | 4 | expected LoF (frameshift; inferred) | not observed |
| 5 copies (+30 bp) | — | 5 | in-frame; unknown (inferred) | not observed |
| Other VWA1 SNVs and indels | 11 novel variants in Nagy 2024; not repeat-related | — | — | PMID 39502942 |

Rule for the pack: `frameshift_if (copies - 2) * 10 % 3 != 0`. Combined with AR inheritance, disease requires two LoF alleles.

## 7. Assays and callers

| Assay | Notes | Source |
|---|---|---|
| Short-read WGS / exome | Detectable as a 10-bp indel, but GC content causes low coverage. Re-analysis with relaxed QC finds missed cases. | PMIDs 33559681, 39502942 |
| STRipy / ExpansionHunter catalog entry | STRipy lists the locus; it uses ExpansionHunter-style genotyping (inferred from STRipy's method, DOI 10.1002/humu.24382) | stripy.org/database/VWA1 |
| Targeted PCR + Sanger or fragment sizing | Plausible given the 10-bp size difference. Primers not retrieved (**unverified**). | (inferred) |
| Duplex RT-PCR, immunoblot | Functional NMD and protein checks | PMID 33559681 |
| Long reads | TRGT (PMID 38168995) will call it trivially | (inferred) |

## 8. Calibration data

There is nothing to calibrate beyond the length categorical: one state, self-transition, no unit variants. The useful benchmark dimension is GC-driven coverage dropout. tralala's Illumina adapter should be tested here as a GC-bias case.

## 9. Draft locus pack

```yaml
identity:
  id: VWA1_10MER
  gene: VWA1
  hgnc: HGNC:30910
  transcript: {mane_select: NM_022834.5, ensembl: ENST00000476993.2}
  region: coding_exon_1
  cdna_span: c.51_70
  strand: "+"
  disease: {name: HMNR7, omim: "619216", mondo: MONDO:0030977, inheritance: AR}
coordinates:   # 1-based closed
  GRCh38: {chrom: chr1, start: 1435799, end: 1435818, ref_copies: 2}
  GRCh37: {chrom: chr1, start: 1371179, end: 1371198, ref_copies: 2}
  CHM13v2: {chrom: chr1, start: 870159, end: 870178, ref_copies: 2}
flanks:
  anchor_left_ref:  CGGCCTGGCCCTGAGCTTGCGGCTGGCGCT
  anchor_right_ref: GCGGTGAGTGCGGCGGGCGGCCGGGCCGGG
unit_alphabet:
  length: 10
  units: {M: GGCGCGGAGC}
structure:
  prefix: []
  body: markov
  suffix: []
transitions:
  M: {M: 1.0}     # degenerate STR; length set by length_model
length_model:
  kind: categorical
  weights: {1: 4.2e-5, 2: 0.998988, 3: 9.7e-4}   # sums to 1
  ancestry_overrides: {nfe: {3: 1.06e-3}, asj: {1: 1.17e-3}}
variants:
  rule: {class: frameshift_lof, when: "((copies-2)*10) % 3 != 0"}
  catalog:
    - {id: c.62_71dup, copies: 3, clinvar: VCV000830327, class: likely_pathogenic}
    - {id: c.62_71del, copies: 1, clinvar: VCV000830324, class: pathogenic}
assay: {}
protein_consequence:
  c.62_71dup: p.(Gly25Argfs*74)
  c.62_71del: p.(Gly21fs)
  effect: partial NMD, no detectable protein (LoF)
provenance:
  identity: GeneFoundry hgnc, mondo, gencc (2026-11-10); Ensembl REST
  coordinates: STRchive-loci.json and STRipy (0-based starts converted); ClinVar VCF anchors; UCSC API sequence
  unit_alphabet: STRchive, STRipy
  structure: sequence inspected here
  transitions: degenerate by design (tralala brief principle 2)
  length_model: GeneFoundry gnomad_get_variant_frequencies (gnomAD 4.1.1); STRipy population table
  variants: GeneFoundry clinvar_get_variant (release 2026-10-19); PMIDs 33559681, 39502942
  protein_consequence: ClinVar; PMID 33559681
```

## Gaps
1. No PCR primers or targeted assay were retrieved.
2. 4- and 5-copy alleles are not observed. Their consequence is inferred only.
3. Ancestry-stratified copy-number frequencies come from gnomAD indel calls, which may undercount in GC-poor-coverage samples (inferred). STRipy's panel source was not confirmed.
4. Whether STRipy uses ExpansionHunter genotypes for this locus is unverified.
5. The HMNR5 (MONDO:0013947) assignment by Orphanet was not investigated.

## Overlay
Machine-readable overlay on the STRchive seed: [overlays/HMNR7_VWA1.overlay.json](overlays/HMNR7_VWA1.overlay.json) (tralala-locus-overlay/1). Coordinates there are 0-based half-open; see its `coordinate_convention` and `unmapped` notes.
