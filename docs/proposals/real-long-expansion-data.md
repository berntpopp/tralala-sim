# Proposal: real long-read data with validated long tandem-repeat expansions

Status: data survey of 2026-11-15, based on READMEs and summary CSVs only. Datasets 1 and 2 have
since been staged and are now a regression set, not a holdout (see
[real-short-expansion-data.md](real-short-expansion-data.md)).

Maintainer decision 2026-11-15: #1 and #2 approved for download (cluster only, truth as size ranges, nothing derived in git); #3 and #4 not approved.

## Problem

The long-read STR caller benchmark has one real sample, HG002. Its GIAB truth alleles top out at
196 bp, so the caller is never scored on a real expanded allele (kb-scale CGG, CTG, GAA, G4C2,
AAGGG). We need public reads from carriers whose expansion size was measured another way.

Rule 5 still holds. These are reads from real people (Coriell cell lines and patients), so they
are fetched at benchmark time and never committed to this repo. The same holds for derived
per-person truth tables (sample, locus, sizes), license or not: the truth TSV is built at
benchmark time next to the downloaded reads on the cluster and never committed (quoting published
summary values from public landing pages in prose below is not a truth table). Only a fetch script
and the source URLs go in the repo.

## Shortlist (ranked)

Ranking: open access first, then a measured truth size, number of loci, then HiFi and ONT on
the same samples.

| # | Dataset | Platform | Loci (expanded) | Access | Size |
|---|---|---|---|---|---|
| 1 | PacBio PureTarget RE, Coriell, Sequel IIe | HiFi, targeted | DMPK, FMR1, FXN, HTT, ATXN1, ATXN3, ATN1, AR, PABPN1 | open HTTP, no license; site says Research use only | ~11 MB BAMs |
| 2 | PacBio PureTarget RE, Coriell24, Revio SPRQ (+ Vega twin) | HiFi, targeted | above + C9orf72 (2 lines) + RFC1 (3 lines) | open HTTP, no license; site says Research use only | small (locus-only BAMs), not measured |
| 3 | PacBio PureTarget RE, RFC1 samples (NKUA) | HiFi, targeted | RFC1 AAGGG/ACAGG etc. | open HTTP, no license; site says Research use only | small, not measured |
| 4 | Stevanovski et al. 2022, PRJNA786382 | ONT R9.4.1 adaptive sampling | FMR1, HTT, DMPK, FXN, ATXN1, C9orf72-region lines + patients | open SRA | 654 Gbases / ~0.58 TB across 114 runs (BioProject page) |
| 5 | PacBio PureTarget 2.0 RE, Nanobind Coriell 48-plex (Revio SPRQ, Vega) | HiFi, targeted | HTT, ATXN1, DMPK, RFC1, FXN, PABPN1 | open HTTP, no license; site says Research use only | not measured |

Below the top 5: 1000 Genomes ONT, HPRC release 2 and the TRGT paper data. They are population or
trio data with no validated pathogenic expansions (see "Weaker candidates").

## 1. PacBio PureTarget repeat expansion panel, Coriell, Sequel IIe

- Publication: none peer reviewed. PacBio application data (2024-03), listed at
  <https://www.pacb.com/connect/datasets/>.
- URL: <https://downloads.pacbcloud.com/public/dataset/PureTargetRE/Coriell/>
- Platform: Sequel IIe, 30 h movie, PureTarget (Cas9 enrichment, amplification-free) 20-target
  panel. lima 2.9.0, pbmm2 1.13.1, TRGT 0.8.0.
- Samples: 21 Coriell lines. AR NA23709; ATN1 NA13716, NA13717; ATXN1 NA06926, NA13536, NA13537;
  ATXN3 NA06153; DMPK NA03697, NA03756, NA23265, NA23378; FMR1 NA04026, NA05131, NA06905, NA09237;
  FXN NA14519, NA15850, NA16215; HTT NA13509, NA13515; PABPN1 NA23629. File names carry a Coriell
  vial suffix (for example `NA09237E2`). IDs without a letter (`NA137164`) are read here as
  ID plus a one-digit suffix. This is an inference, so check it against Coriell.
- Sizes measured by TRGT in `QC-Target_Genotype_Table.csv` (longest allele, bp): FMR1 4.0 to
  5.0 kb (NA04026 4256, NA05131 4059, NA09237 4953), FXN up to 11.1 kb (NA14519 11091, NA15850
  5578, NA16215 5540), DMPK up to ~2.0 kb (NA03697 1985, NA03756 1879), HTT ~310, ATXN1 to 404.
- Truth: the README gives no expected genotypes. It says only that the samples come from Coriell.
  The orthogonal truth is the Coriell catalog genotype for each line (PCR, RP-PCR or Southern
  blot, depending on the line). Join it by hand per line, then cite the catalog page. Long FMR1,
  DMPK and FXN alleles are mosaic in culture, so expect a size range rather than one number.
- Files: `PBMM2-BAM-Input-For-IGV-And-TRGT/*.pbmm2.repeats.bam` (+ `.bai`), TRGT VCF and spanning
  BAMs, TRVZ plots. The mapped BAMs total about 11.4 MB for all 21 samples.
- GRCh38: yes, `GRCh38_no_alt_analysis_set`. Already a locus slice, no full BAM to subset.
- Access: open anonymous HTTP. No license file. The site footer says "Research use only". Nothing
  derived from it enters the repo (rule 5); only the URL and a fetch script do.

Why first: free, tiny, GRCh38, real kb-scale alleles at the loci the packs model, and the truth can
be traced to Coriell.

## 2. PacBio PureTarget RE, Coriell24 (Revio SPRQ; Vega version)

- URL: <https://downloads.pacbcloud.com/public/dataset/PureTargetRE/RevioSPRQ/Coriell24>, Vega:
  <https://downloads.pacbcloud.com/public/2024Q4/Vega/PureTargetCoriell24/>.
- Platform: Revio, SPRQ chemistry, 24 h movie; SMRT Link 25.1. Vega is the same panel.
- Samples (24): RFC1 HG01175, HG04228, NA20752; DMPK HM03756, NA03697; FMR1 HM06968, NA06905,
  NA09237 (two replicates); FXN HM16212, NA15850, NA16202, NA16212, NA16215, NA16237; PABPN1
  HM23629; AR HM23709; ATXN3 NA06153; HTT NA13509, NA13515; ATXN1 NA13536; ATN1 NA13716;
  C9orf72 ND11494, ND14442.
- Sizes from the Vega landing page (<https://www.pacb.com/vega-targeted-datasets/>), expanded allele
  in bp: C9orf72 ND14442 4563, FXN NA16215 2963, FMR1 NA09237 2683, RFC1 HG01175 1948, DMPK
  HM03756 1305. Note that NA09237 reads 4953 bp in dataset 1 and 2683 bp on Vega. That is either
  mosaicism or a different sizing rule, so treat it as a known spread, not a single truth value.
- Truth: Coriell catalog, as in dataset 1. `puretarget_report.genotype.csv` holds the TRGT sizes.
- Files: README says sequence data were limited to each sample's target locus (privacy), so the
  BAMs are locus slices. GRCh38 is not stated in this README (dataset 1 used GRCh38 no-alt). Check
  the BAM header before use.
- Access: open HTTP, no license; site says Research use only.

This is the only open set found with C9orf72 G4C2 expansions on HiFi. Several of its other lines
also appear in datasets 1 and 5, which allows replicate and cross-chemistry checks.

## 3. PacBio PureTarget RE, RFC1 samples

- URL: <https://downloads.pacbcloud.com/public/dataset/PureTargetRE/RFC1>
- Platform: Sequel IIe, as in dataset 1. GRCh38 no-alt, TRGT 0.8.0.
- Samples: NG5, NG10, NG11, NG24, NG26, from neurogenetics clinicians at Eginition Hospital, NKUA.
- Truth: README expected genotypes from PCR sizing plus three RP-PCRs (Cortese et al. 2019,
  doi:10.1038/s41588-019-0372-4). NG5, NG24 and NG26 are biallelic AAGGG-expanded; NG10 and NG11
  carry mixed-motif alleles (4A1G or 3A2G with an AAGGG expansion). This is motif truth more than
  size truth: RP-PCR shows motif and "expanded", not a length.
- Access: open HTTP, no license; site says Research use only. These are patient samples, not cell lines, so confirm consent and
  terms with PacBio before deriving anything.

## 4. Stevanovski et al. 2022, programmable targeted nanopore sequencing

- Publication: Stevanovski I. et al., Sci Adv 2022, doi:10.1126/sciadv.abm5386.
- Accession: SRA BioProject PRJNA786382 (in the paper's Data and materials statement: raw data
  "where permitted under patient ethics protocols").
- Platform: ONT R9.4.1, MinION and GridION, ReadUntil adaptive sampling over a panel of disease
  STR loci; FAST5 and FASTQ. Not HiFi.
- Samples (ENA metadata): 114 WGS runs, 32 sample titles, including Coriell NA03697, NA04026,
  NA05131, NA06890, NA06893, NA06905, NA13505, NA13507, NA13509, NA13512, NA13515, NA13537,
  NA15850, NA16213, NA16215, NA23265, NA23378, NA23629, ND14339, CD00014, CD00022, plus HG001,
  HG002 and patient IDs (R...).
- Truth: the paper compares ONT HTT and FMR1 lengths with Coriell RP-PCR (fig. 2B); two FMR1
  samples exceed the RP-PCR ceiling (~200 CGG). The patients have clinical diagnostic results.
- Size: 654 Gbases / ~0.58 TB across 114 runs (BioProject page). No GRCh38 BAMs;
  reads must be aligned, but adaptive sampling means most reads are already on-target, so
  per-sample FASTQs could be fetched selectively.
- Access: open SRA.

Main value: many of the Coriell lines in datasets 1, 2 and 5, here on ONT, which allows a HiFi vs ONT
comparison on real expansions. The chemistry is the older R9.4.1, not the R10.4.1 that `native_ont` models.

## 5. PacBio PureTarget 2.0, Repeat Expansion 2.0, Nanobind Coriell 48-plex

- URL (Revio SPRQ): <https://downloads.pacbcloud.com/public/dataset/PureTarget2.0/PureTarget-Repeat2.0-Datasets/Repeat2.0_NanobindCoriell_48plex_RevioSRPQ/>;
  Vega twin under `.../Repeat2.0_NanobindCoriell_48plex_Vega/`. Dated 2026-03, SMRT Link 25.3.
- The sample sheet `Sample_info_summary_...csv` gives reported genotypes, which is the most explicit
  truth of any PacBio set. Examples: HTT NA13509 15/70 CAG, NA13515 16/66; ATXN1 NA13537 32/60,
  NA13536 31/43, HM06926 29/52; DMPK NA03697 "up to 500 CTG"; FXN NA15848 830 GAA, NA16202 830,
  NA16237 700, NA16212 500, NA16213 420; RFC1 HG01175, HG04228, NA20752 "expanded"; PABPN1 NA23629
  9 GCG. It also has HG002 replicates and anonymous blood donors as negatives.
- No README at the top level. The reference and the file layout under `01-run-folder/` and
  `02-SMRTLink-...-outputs/` were not checked.
- Access: open HTTP, no license; site says Research use only.

Best for a cheap truth table. It is lower on the list only because its file layout and
reference are unverified.

## Weaker candidates

- **1000 Genomes ONT** (Gustafson et al., Genome Res 2024, doi:10.1101/gr.279273.124, PMID
  38496498): open, `s3.amazonaws.com/1000g-ont` (`FIRST_100_FREEZE/`), ~37x, N50 54 kb. The
  pathSTR browser (De Coster et al., Genome Res 2024, 34(11):2074) genotypes medical STRs in 1,040
  1KG ONT genomes, using this set and the Vienna set (Noyvert et al.). These are callers' calls
  with no orthogonal validation and few or no kb-scale pathogenic alleles. Useful as a
  "no false expansions" negative set. Whole-genome CRAMs, so slice by region over HTTP or S3 range
  reads; I did not confirm the file names or the build.
- **HPRC release 2** (<https://www.humanpangenome.org/hprc-data-release-2>): 200+ samples with HiFi
  and ONT ultra-long reads and phased assemblies, all open. The assemblies give haplotype truth
  for long polymorphic alleles (VNTRs, long benign STRs) well past 196 bp, with HiFi and ONT on the
  same sample. They do not provide validated pathogenic expansions. Building truth means aligning
  assembly haplotypes at catalog loci (tooling, not a download). No ready-made HPRC r2
  TR truth set was found.
- **TRGT paper** (Dolzhenko et al., Nat Biotechnol 2024, doi:10.1038/s41587-023-02057-3, PMID
  38168995): six samples with known expansions, all detected. The data statement found lists
  HG002-HG004 Revio data on SRA, HPRC under PRJNA850430, and TRGTdb on Zenodo. I could not confirm
  accessions for the six expansion samples (PMC returned a captcha). Likely Coriell lines that
  overlap the PureTarget sets, but this is unverified.
- **STRchive**: a locus catalog (thresholds, motifs, literature), not a sample or reads
  repository. Use it for pack ranges, not reads.
- **Clinical cohorts** (C9orf72 ALS/FTD, FGF14 SCA27B, RFC1 CANVAS, DM1 long-read series): most
  patient long-read data sits in EGA or dbGaP under a DUA. No specific accession was verified here.
  CaBagE (PLoS ONE 2021, C9orf72, two ALS patients) gives access to "authorized investigators"
  only. Not worth a DUA while datasets 1, 2 and 5 openly cover C9orf72, RFC1 and DMPK. None of them
  lists an FGF14 expansion.

## Not verified

- License or redistribution terms for any PacBio dataset (none stated). Download sizes for
  datasets 2, 3 and 5. Reference build for datasets 2 and 5.
- Coriell catalog sizes per line. They are the real orthogonal truth for datasets 1 and 2 and
  must be pulled line by line.
- No ONT R10.4.1 open set with validated expansions was found. Stevanovski is R9.4.1.
- The accessions for the TRGT paper's six expansion samples.

## Suggested next step

Commit only a fetch script and the source URLs. On the cluster, fetch datasets 1 and 2 and build the
truth TSV (sample, locus, Coriell size range, TRGT size, source URL) next to the reads. Never commit
it. Score the caller on the PureTarget BAMs with the Coriell size range as the truth window. Dataset 4
(Stevanovski ONT) is not approved at present.
