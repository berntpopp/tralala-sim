# Long-read callers on the diverse set (2026-11-14, issue #84)

Nine long-read repeat callers on tralala's diverse long-read set. Only aggregate numbers are here; raw
outputs stay on the cluster. Older per-caller runs (LongTR, straglr, strkit, TRGT on the 4d8f3a0 sweep) are in
[benchmark.md](benchmark.md#long-reads-hg38-longtr-straglr-strkit).

## The set

`tools/sweep_long.py write tools/sweeps/lr-diverse.toml` writes 542 cases (hg38, every pack with length
bands): 500 WGS runs (strata `normal`, `intermediate`, `expanded`, `very_long` = 5 kb, every allele class,
explicit `extra` and `mosaic` cases, each at 15x and 30x, XX and XY for X-linked packs), 38 amplicon runs
(packs with primers, 500 reads, PCR length bias `e_max 0.95, alpha 5e-5, 25 cycles`) and 4 Cas9 runs (one per
stratum, every PureTarget panel locus, published cut sites, 81 % off-target reads). WGS has PBSIM3 HiFi and
ONT reads, amplicon and Cas9 HiFi only; minimap2. Seeds come from the case name, so cases never move each other.

```sh
python3 -I tools/sweep_long.py write tools/sweeps/lr-diverse.toml --fasta hg38.fa --out WORK
tralala simulate WORK/<case>/run.toml --adapters ADAPTERS                     # per line of WORK/cases.tsv
python3 -I tools/bench.py call WORK/<case>/out --caller C --reference hg38.fa --tsv WORK/<case>/calls.C.tsv
python3 -I tools/sweep_long.py summary WORK --caller C --by kind,stratum,reads
```

Callers (`tools/callers_long.py` has the catalogue conversions): LongTR 1.2, TRGT 0.5.0 (HiFi only), STRdust
1.3.1, TREAT (holstegelab, git), vamos 3.1.1, tandem-genotypes 1.9.2, STRkit 0.25.0, straglr 1.5.6, NanoRepeat
1.8.3. XY runs pass `--haploid-chrs chrX,chrY` to LongTR. One SLURM task per case, 4 CPUs, 24 GB, 4 h; reruns at
48 GB and a 90 min per-caller cap.

## Results

Each cell is exact / every allele within max(1 unit, 2 %), on `al_units` (allele bp / primary motif length),
over all cases of the stratum (a missing call or a missing calls file counts as a miss).

WGS HiFi:

| Stratum | n | LongTR | TRGT | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|---|
| normal | 128 | 0.89 / 0.98 | 0.84 / 0.98 | 0.77 / 0.88 | 0.88 / 0.98 | 0.80 / 0.89 | 0.66 / 0.87 | 0.68 / 0.88 | 0.35 / 0.60 | 0.59 / 0.65 |
| intermediate | 114 | 0.78 / 0.97 | 0.68 / 0.93 | 0.73 / 0.95 | 0.77 / 0.97 | 0.69 / 0.89 | 0.54 / 0.81 | 0.48 / 0.89 | 0.29 / 0.53 | 0.60 / 0.75 |
| expanded | 126 | 0.62 / 0.95 | 0.56 / 0.94 | 0.63 / 0.94 | 0.60 / 0.95 | 0.62 / 0.85 | 0.29 / 0.67 | 0.41 / 0.83 | 0.20 / 0.59 | 0.45 / 0.72 |
| very_long (5 kb) | 52 | 0.10 / 0.88 | 0.08 / 0.88 | 0.12 / 0.94 | 0.10 / 0.90 | 0.13 / 0.73 | 0.08 / 0.71 | 0.06 / 0.73 | 0.08 / 0.58 | 0.04 / 0.08 |
| class | 48 | 0.46 / 0.96 | 0.46 / 0.92 | 0.56 / 0.98 | 0.50 / 1.00 | 0.25 / 0.77 | 0.31 / 0.73 | 0.27 / 0.58 | 0.10 / 0.31 | 0.38 / 0.52 |
| extra | 24 | 0.29 / 0.83 | 0.25 / 1.00 | 0.38 / 0.96 | 0.38 / 0.96 | 0.21 / 0.79 | 0.17 / 0.79 | 0.00 / 0.54 | 0.00 / 0.38 | 0.17 / 0.33 |
| mosaic | 8 | 0.12 / 0.38 | 0.00 / 0.62 | 0.25 / 0.25 | 0.00 / 0.75 | 0.25 / 0.50 | 0.00 / 0.25 | 0.00 / 0.25 | 0.00 / 0.25 | 0.00 / 0.38 |

WGS ONT (TRGT takes HiFi only):

| Stratum | n | LongTR | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|
| normal | 128 | 0.95 / 0.98 | 0.91 / 0.96 | 0.97 / 0.98 | 0.81 / 0.91 | 0.88 / 0.94 | 0.71 / 0.86 | 0.38 / 0.53 | 0.64 / 0.65 |
| intermediate | 114 | 0.96 / 0.98 | 0.89 / 0.98 | 0.94 / 0.95 | 0.82 / 0.91 | 0.87 / 0.92 | 0.68 / 0.85 | 0.43 / 0.56 | 0.73 / 0.75 |
| expanded | 126 | 0.94 / 0.98 | 0.79 / 0.98 | 0.96 / 0.98 | 0.74 / 0.91 | 0.68 / 0.83 | 0.44 / 0.75 | 0.37 / 0.58 | 0.70 / 0.74 |
| very_long (5 kb) | 52 | 0.67 / 0.92 | 0.33 / 0.92 | 0.81 / 0.94 | 0.46 / 0.81 | 0.33 / 0.85 | 0.04 / 0.62 | 0.33 / 0.69 | 0.08 / 0.08 |
| class | 48 | 0.75 / 0.94 | 0.54 / 0.98 | 0.94 / 1.00 | 0.69 / 0.88 | 0.73 / 0.98 | 0.23 / 0.52 | 0.21 / 0.38 | 0.44 / 0.52 |
| extra | 24 | 0.62 / 0.92 | 0.38 / 1.00 | 0.96 / 1.00 | 0.62 / 0.88 | 0.62 / 0.92 | 0.08 / 0.46 | 0.08 / 0.38 | 0.29 / 0.33 |
| mosaic | 8 | 0.25 / 0.25 | 0.25 / 0.75 | 0.38 / 0.75 | 0.25 / 0.38 | 0.12 / 0.38 | 0.00 / 0.38 | 0.00 / 0.38 | 0.12 / 0.25 |

Cas9 (PureTarget-like, HiFi):

| Stratum | n | LongTR | TRGT | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|---|
| normal | 19 | 0.95 / 1.00 | 0.84 / 1.00 | 0.89 / 0.89 | 1.00 / 1.00 | 0.58 / 0.79 | 0.79 / 0.89 | 0.58 / 0.79 | 0.47 / 0.74 | 0.68 / 0.74 |
| intermediate | 19 | 0.89 / 1.00 | 0.47 / 1.00 | 0.58 / 0.89 | 0.79 / 1.00 | 0.42 / 0.84 | 0.58 / 0.89 | 0.53 / 0.79 | 0.32 / 0.68 | 0.84 / 0.89 |
| expanded | 19 | 0.74 / 1.00 | 0.53 / 0.95 | 0.74 / 1.00 | 0.63 / 1.00 | 0.42 / 0.89 | 0.21 / 0.63 | 0.16 / 0.79 | 0.11 / 0.68 | timeout |
| very_long | 6 | 0.00 / 0.83 | 0.00 / 1.00 | 0.17 / 0.83 | 0.00 / 1.00 | 0.00 / 0.67 | 0.00 / 0.67 | 0.00 / 0.50 | 0.00 / 0.50 | timeout |

Amplicon (HiFi, 38 runs): every caller fails on most cases. Best is LongTR at 6/14 exact on `normal`; TREAT
makes no call on any amplicon case, and TRGT, tandem-genotypes, STRkit and straglr make no call on 10–13 of
14 `normal` cases. Not yet explained (#84): either these callers need flank sequence beyond the primers, or the
simulated products lack something real amplicon reads have.

## Findings

- **Exact vs ±2 %.** At 5 kb, exact counts are rare for every caller (HiFi ≤ 0.13), but most are within
  2 % (100 bp). ONT beats HiFi on exact calls at every stratum for LongTR, TREAT and tandem-genotypes. The
  HiFi model (PBSIM3 10 passes + ccs) carries more in-repeat stutter than real Revio data (#65), so the HiFi
  numbers are probably pessimistic.
- **TRGT's n** is half the other callers' because it only takes HiFi; per HiFi case it matches LongTR and TREAT.
- **NanoRepeat** does not finish on most `very_long` cases: no result within 90 min at 48 GB (42 of 52 WGS
  cases, both Cas9 expanded and very_long). It also leaves about a third of `normal` alleles uncalled. Treat its
  `very_long` row as a runtime limit, not an accuracy number.
- **straglr** with `--genotype_in_size` leaves 15–40 % of every stratum uncalled and has a positive size bias
  on allele classes. Its settings are the earlier run's, not tuned (#84).
- **Mosaic** (somatic spread, 8 cases): no caller gets more than 3/8 exact.
- **vamos** reports per-unit composition. Mean composition accuracy is 0.93–0.96 at normal to expanded, 0.77/0.86
  (HiFi/ONT) at 5 kb, 0.63–0.66 on mosaic cases.
