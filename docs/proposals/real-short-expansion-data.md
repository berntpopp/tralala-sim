# Proposal: open real-sample short-read expansion holdout (Tier C, `#64`)

Status: accession inventory verified via ENA Portal API (2026-12-29); no reads downloaded; no per-person truth committed.

## Problem

Real short-read evaluation currently covers only normal/polymorphic genomes (HG002 NovaSeq PCR-free 30x, CHM1+CHM13
SynDip HiSeq X PCR-free ~40x), whose validated repeats do not reach pathogenic expansion lengths. Meanwhile, the
staged PacBio PureTarget #1 (`Coriell`, Sequel IIe) and #2 (`Coriell24`, Revio SPRQ / Vega) datasets in
`docs/proposals/real-long-expansion-data.md` have been repeatedly inspected during long-read development and therefore
serve as the **real-expansion regression set (not held out)** — never as a sealed holdout.

We need a **sealed Tier-C short-read holdout (`#64`)** spanning real pathogenic repeat-expansion carriers and high-depth
PCR-free negative controls across all pack loci, scored strictly against orthogonal Coriell / molecular clinical truth
via `tools/gate/realexp.py`.

**Rule 5 (hard guard):** zero `.bam`/`.cram` files, zero per-person truth TSVs (`sample`, `locus`, repeat counts), and
zero cluster hostnames, usernames, or private paths may enter git. Truth tables live strictly next to staged reads on
scratch storage (mode `600`) and are scored only in aggregate-only mode under the Tier-C seal.

## Holdout Role Split

| Cohort | Role | Held out? |
|---|---|---|
| PacBio PureTarget #1 (`Coriell`, Sequel IIe) & #2 (`Coriell24`, Revio SPRQ / Vega) | **Real-expansion regression set (not held out)** | No (development regression only) |
| Illumina Polaris (`PRJEB20654`) + NYGC 1000G 30x CRAMs (`PRJEB31736` / `PRJEB36890`) + Coriell SR carriers (`EGAD00001003562`) | **Sealed Tier-C short-read expansion holdout (`#64`)** | Yes (release-tag sealed, aggregate-only) |

## Candidate Accessions

| # | Dataset | Accession / Source | Platform | Loci Covered | Access |
|---|---|---|---|---|---|
| 1 | NYGC 1000G 30x CRAMs (*RFC1* carriers + 70+ negative controls/sample) | ENA `PRJEB36890` (`ERR3988851`, `ERR3989262`), `PRJEB31736` (`ERR3239832`); IGSR / `s3://1000genomes/1000G_2504_high_coverage/` | Illumina NovaSeq 6000 PCR-free 2x150, ~30x, GRCh38 CRAM | *RFC1* (`CANVAS_RFC1` `AAGGG`) + 70+ negative-control pack loci per sample | Open (no DUA) |
| 2 | Illumina Polaris HiSeq X Diversity Cohort (Coriell PCR-free 30x WGS) | ENA `PRJEB20654` (150 low-passage Coriell 1000G lines; companion Kids cohort `PRJEB25009`) | Illumina HiSeq X Ten PCR-free 2x150, ~30x | 70+ negative-control pack loci per sample (population specificity & zero-false-expansion ceiling) | Open (no DUA) |
| 3 | Illumina Coriell Repeat-Expansion WGS Cohort (Dolzhenko et al. 2017) | EGA `EGAD00001003562` (study `EGAS00001002462`, DAC `EGAC00001000686`) | Illumina HiSeq X Ten PCR-free 2x150, ~30x | *FMR1*, *HTT*, *DMPK*, *ATXN1*, *ATXN3*, *FXN*, *C9orf72* (+ 70+ negative-control pack loci per sample) | Controlled access (EGA DUA) |

### 1. NYGC 1000G 30x CRAMs (*RFC1* `AAGGG` carriers)

Three 1000 Genomes Coriell cell lines (`HG01175`, `HG04228`, `NA20752`) have orthogonally confirmed *RFC1* `AAGGG`
expansions (also sequenced on HiFi in PacBio PureTarget #2 `Coriell24` and PureTarget 2.0) and open 30x PCR-free
GRCh38 CRAMs verified directly via the ENA Portal API (2026-12-29):

- `HG01175` — `PRJEB36890` / `ERR3988851`:
  `ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR398/ERR3988851/HG01175.final.cram` (+ `.crai`)
- `HG04228` — `PRJEB36890` / `ERR3989262`:
  `ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR398/ERR3989262/HG04228.final.cram` (+ `.crai`)
- `NA20752` — `PRJEB31736` / `ERR3239832`:
  `ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239832/NA20752.final.cram` (+ `.crai`)

Each CRAM tests motif-gated pathogenic `AAGGG` detection at `CANVAS_RFC1` alongside 70+ negative-control pack loci on
real PCR-free NovaSeq 30x WGS, with zero DUA delay.

### 2. Illumina Polaris Coriell PCR-free 30x WGS (`PRJEB20654`) & Coriell Carrier Accession Check

Direct ENA Portal API inspection of `PRJEB20654` (2026-12-29) confirmed 150 open-access PCR-free 30x HiSeq X Ten
WGS runs from low-passage (<3 passages) Coriell 1000 Genomes cell lines (the Polaris HiSeq X Diversity Cohort;
`https://www.ebi.ac.uk/ena/browser/view/PRJEB20654`). These provide an immediate, open, large-N specificity control
across all 70+ pack loci per sample (over 10,000 negative-control locus calls across the cohort).

**Important accession verification:** querying `PRJEB20654` (and `PRJEB23074` / `PRJEB25009`) against the Coriell
repeat-expansion carrier IDs from `real-long-expansion-data.md` (`NA09237`, `NA04026`, `NA03697`, `NA13509`, `NA15850`,
`NA13536`, `NA06153`, `ND11494`, `ND14442`, `HG01175`, `HG04228`, `NA20752`) returned **zero carrier matches inside
`PRJEB20654`**. The Illumina PCR-free 30x HiSeq X Coriell repeat-expansion validation cohort covering *FMR1*, *HTT*,
*DMPK*, *ATXN1*, *ATXN3*, *FXN*, and *C9orf72* (Dolzhenko et al., *Genome Res* 2017; ~120 Coriell lines) is archived
at EGA under **`EGAD00001003562`** (study `EGAS00001002462`, DAC `EGAC00001000686`, controlled-access DUA).

Consequently:
- **Immediately open (no DUA):** NYGC 1000G CRAMs (`HG01175`, `HG04228`, `NA20752` for *RFC1* `AAGGG`) + Illumina
  Polaris `PRJEB20654` (open PCR-free 30x specificity panel across 70+ pack loci per sample).
- **7-locus Coriell SR positive carriers (*FMR1*, *HTT*, *DMPK*, *ATXN1*, *ATXN3*, *FXN*, *C9orf72*):** require
  submitting a DAC request for `EGAD00001003562` (or substituting newly released open Coriell PCR-free SR WGS as
  available). Many Coriell lines in `EGAD00001003562` overlap the PureTarget #1/#2 Coriell lines listed in
  `docs/proposals/real-long-expansion-data.md`; keep their short-read BAMs strictly sealed in Tier C even when the
  corresponding HiFi panel BAM is in the long-read regression set.

### 3. `(GCN)n` Polyalanine Coverage (Non-Blocking)

No open PCR-free 30x WGS dataset with orthogonally validated pathogenic `(GCN)n` polyalanine carriers (*ARX*, *PHOX2B*,
*HOXA13*, *HOXD13*, *PABPN1*, *RUNX2*, *FOXL2*, *SOX3*, *ZIC2*, *ZIC3*) was found. **`(GCN)n` is explicitly not a hard
blocker** for staging and scoring `#64`: normal-allele specificity at all `(GCN)n` pack loci is still evaluated on
every Polaris/1000G genome, while expanded `(GCN)n` accuracy continues to be gated by Tier-B synthetic cells (`multi2`,
`gcnwide`).

## Orthogonal Truth & Anti-Circularity Policy

1. **Never use ExpansionHunter or TRGT calls as ground truth.** Ground truth must come strictly from orthogonal
   molecular measurements (Coriell catalog PCR / RP-PCR / Southern blot clinical status and size range, or
   independently validated molecular assay for *RFC1* `AAGGG`).
2. **Passage-tolerant clinical bands and ranges:** long Coriell alleles (*FMR1*, *DMPK*, *FXN*, *C9orf72*) drift in
   culture and are frequently mosaic (for example, `NA09237` spans ~2.7–5.0 kb across vials in PureTarget #1/#2). Truth
   rows therefore encode clinical status (`unaffected`, `carrier`, `affected`, or clinical band label) plus a
   passage-tolerant `[truth_min, truth_max]` range or censored lower bound (`>N`), never an exact single-unit target.
3. **Optional head-to-head comparison columns:** ExpansionHunter (`eh_status`) and TRGT (`trgt_status`) calls may be
   recorded in optional comparison columns of the off-git truth TSV so `tools/gate/realexp.py` reports their aggregate
   concordance + Wilson 95% CIs side-by-side without ever feeding them into truth.

## Tier-C Seal & Gate Scoring (`tools/gate/realexp.py`)

`tools/gate/realexp.py` scores an off-git truth TSV (`sample`, `locus`, `truth_status`, `truth_min`, `truth_max`,
`vcf`, plus optional `eh_status`, `trgt_status`) against per-sample `tralala` VCFs:

- **Seal guard:** refuses to run (`exit 2`) unless `--unlock-tier-c` or `UNLOCK_TIER_C_RELEASE_SCORE=1` is set **and**
  a non-empty release/candidate `--tag-sha` is supplied.
- **Aggregate-only output:** prints provenance (`ident()`), aggregate counts, Wilson 95% CIs (status, sensitivity,
  specificity, bounds, optional EH/TRGT comparison), and `LowerBound` consistency (`consistent` vs `overshoot`). Never
  prints sample IDs, locus names, or per-row truth values.
- **Hard gate:** `0` wrong-status `PASS` calls (`exit 0` on `PASS`, `exit 1` on `FAIL`, `exit 2` on missing/invalid/0
  rows or sealed refusal).
- **Audit trail:** appends one UTC timestamped summary line (`tag`, `rows`, `status_ok`, `wrong_pass`, `rc`, verdict)
  to `--audit-log` (default `holdout_audit.log` alongside the truth table).

## Not Verified / Caveats

- Access approval turnaround and exact GRCh38 realignment requirements for EGA `EGAD00001003562` (originally Isaac
  GRCh37/hg19 BAMs; realign to GRCh38 no-alt before calling).
- Exact per-sample Coriell catalog PCR / Southern blot ranges for each `EGAD00001003562` carrier; pull directly from
  Coriell catalog entries when building the off-git truth TSV.
- Incidental expanded alleles in the 150 `PRJEB20654` controls: treat any unexpected non-normal call at a Polaris
  control locus via orthogonal inspection before assuming a false positive, while still enforcing the Tier-C seal.

## Suggested Next Step

1. Stage the three open NYGC 1000G *RFC1* CRAMs (`HG01175`, `HG04228`, `NA20752`) plus an initial subset (e.g. 20–30
   genomes) of open Polaris `PRJEB20654` PCR-free 30x controls in off-git benchmark storage.
2. Submit the EGA DAC (`EGAC00001000686`) request for `EGAD00001003562` to add the 7-locus Coriell SR positive carriers
   (*FMR1*, *HTT*, *DMPK*, *ATXN1*, *ATXN3*, *FXN*, *C9orf72*).
3. Archive a frozen `v0.7.0` baseline (alongside ExpansionHunter) before unlocking Tier C for the `v0.8.0` release
   candidate via `tools/gate/realexp.py`.
