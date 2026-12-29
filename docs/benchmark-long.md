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

Callers (`tools/callers_long.py` has the catalog conversions): LongTR 1.2, TRGT 0.5.0 (HiFi only), STRdust
1.3.1, TREAT (holstegelab, git), vamos 3.1.1, tandem-genotypes 1.9.2, STRkit 0.25.0, straglr 1.5.6, NanoRepeat
1.8.3. XY runs pass `--haploid-chrs chrX,chrY` to LongTR. One SLURM task per case, 4 CPUs, 24 GB, 4 h; reruns at
48 GB and a 90 min per-caller cap.

## Results

Each cell is exact / every allele within max(1 unit, 2 %), on `al_units` (allele bp / primary motif length),
over all cases of the stratum (a missing call or a missing calls file counts as a miss).

WGS HiFi:

| Stratum | n | LongTR | TRGT | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|---|
| normal | 128 | 0.89 / 0.98 | 0.84 / 0.98 | 0.77 / 0.88 | 0.88 / 0.98 | 0.80 / 0.89 | 0.66 / 0.87 | 0.68 / 0.88 | 0.55 / 0.84 | 0.59 / 0.65 |
| intermediate | 114 | 0.78 / 0.97 | 0.68 / 0.93 | 0.73 / 0.95 | 0.77 / 0.97 | 0.69 / 0.89 | 0.54 / 0.81 | 0.48 / 0.89 | 0.40 / 0.70 | 0.60 / 0.75 |
| expanded | 126 | 0.62 / 0.95 | 0.56 / 0.94 | 0.63 / 0.94 | 0.60 / 0.95 | 0.62 / 0.85 | 0.29 / 0.67 | 0.41 / 0.83 | 0.38 / 0.87 | 0.45 / 0.72 |
| very_long (5 kb) | 52 | 0.10 / 0.88 | 0.08 / 0.88 | 0.12 / 0.94 | 0.10 / 0.90 | 0.13 / 0.73 | 0.08 / 0.71 | 0.06 / 0.73 | 0.08 / 0.77 | 0.04 / 0.08 |
| class | 48 | 0.46 / 0.96 | 0.46 / 0.92 | 0.56 / 0.98 | 0.50 / 1.00 | 0.25 / 0.77 | 0.31 / 0.73 | 0.27 / 0.58 | 0.33 / 0.81 | 0.38 / 0.52 |
| extra | 24 | 0.29 / 0.83 | 0.25 / 1.00 | 0.38 / 0.96 | 0.38 / 0.96 | 0.21 / 0.79 | 0.17 / 0.79 | 0.00 / 0.54 | 0.17 / 0.79 | 0.17 / 0.33 |
| mosaic | 8 | 0.12 / 0.38 | 0.00 / 0.62 | 0.25 / 0.25 | 0.00 / 0.75 | 0.25 / 0.50 | 0.00 / 0.25 | 0.00 / 0.25 | 0.00 / 0.75 | 0.00 / 0.38 |

WGS ONT (TRGT takes HiFi only):

| Stratum | n | LongTR | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|
| normal | 128 | 0.95 / 0.98 | 0.91 / 0.96 | 0.97 / 0.98 | 0.81 / 0.91 | 0.88 / 0.94 | 0.71 / 0.86 | 0.61 / 0.77 | 0.64 / 0.65 |
| intermediate | 114 | 0.96 / 0.98 | 0.89 / 0.98 | 0.94 / 0.95 | 0.82 / 0.91 | 0.87 / 0.92 | 0.68 / 0.85 | 0.59 / 0.74 | 0.73 / 0.75 |
| expanded | 126 | 0.94 / 0.98 | 0.79 / 0.98 | 0.96 / 0.98 | 0.74 / 0.91 | 0.68 / 0.83 | 0.44 / 0.75 | 0.60 / 0.86 | 0.70 / 0.74 |
| very_long (5 kb) | 52 | 0.67 / 0.92 | 0.33 / 0.92 | 0.81 / 0.94 | 0.46 / 0.81 | 0.33 / 0.85 | 0.04 / 0.62 | 0.42 / 0.87 | 0.08 / 0.08 |
| class | 48 | 0.75 / 0.94 | 0.54 / 0.98 | 0.94 / 1.00 | 0.69 / 0.88 | 0.73 / 0.98 | 0.23 / 0.52 | 0.50 / 0.90 | 0.44 / 0.52 |
| extra | 24 | 0.62 / 0.92 | 0.38 / 1.00 | 0.96 / 1.00 | 0.62 / 0.88 | 0.62 / 0.92 | 0.08 / 0.46 | 0.25 / 0.83 | 0.29 / 0.33 |
| mosaic | 8 | 0.25 / 0.25 | 0.25 / 0.75 | 0.38 / 0.75 | 0.25 / 0.38 | 0.12 / 0.38 | 0.00 / 0.38 | 0.38 / 0.75 | 0.12 / 0.25 |

Cas9 (PureTarget-like, HiFi):

| Stratum | n | LongTR | TRGT | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|---|
| normal | 19 | 0.95 / 1.00 | 0.84 / 1.00 | 0.89 / 0.89 | 1.00 / 1.00 | 0.58 / 0.79 | 0.79 / 0.89 | 0.58 / 0.79 | 0.47 / 0.74 | 0.68 / 0.74 |
| intermediate | 19 | 0.89 / 1.00 | 0.47 / 1.00 | 0.58 / 0.89 | 0.79 / 1.00 | 0.42 / 0.84 | 0.58 / 0.89 | 0.53 / 0.79 | 0.32 / 0.68 | 0.84 / 0.89 |
| expanded | 19 | 0.74 / 1.00 | 0.53 / 0.95 | 0.74 / 1.00 | 0.63 / 1.00 | 0.42 / 0.89 | 0.21 / 0.63 | 0.16 / 0.79 | 0.11 / 0.68 | timeout |
| very_long | 6 | 0.00 / 0.83 | 0.00 / 1.00 | 0.17 / 0.83 | 0.00 / 1.00 | 0.00 / 0.67 | 0.00 / 0.67 | 0.00 / 0.50 | 0.00 / 0.50 | timeout |

Amplicon (HiFi, 38 runs): the first run failed on most cases. TREAT made no calls, and TRGT, tandem-genotypes,
STRkit and straglr made none on 10–13 of 14 `normal`. The harness and the aligner were at fault, not the
amplicons (#84):

1. **Flank settings.** The packs use diagnostic PCR primers, so reads end 25–120 bp past the repeat. That is
   shorter than the callers' defaults: TRGT `--flank-len` 250, STRkit `--flank-size` 70, tandem-genotypes
   `--far` 100. `bench.py call` now measures the aligned flank and lowers these settings to match. It also
   raises TREAT's `-omc` above the read depth, because otter skips loci over 200 reads.
   - On the same 38 BAMs, no-calls drop from 35 to 0 (TRGT), 33 to 5 (tandem-genotypes), 38 to 4 (TREAT) and
     30 to 8 (STRkit). TRGT is within 2 % on 13 of 14 `normal` and 9 of 14 `expanded`.
   - straglr (50 bp flank, hard-coded) and NanoRepeat (minimap2 anchor mapping) cannot be tuned. They still
     miss cases with flanks under about 50 bp.
2. **Soft clipping.** map-ont clips the short far flank behind a repeat insertion. In DM1 `expanded`, 466 of
   467 reads end inside the repeat, so callers see only the short allele. Amplicon runs in `lr-diverse.toml`
   now use the `minimap2_amplicon` aligner (map-ont `--end-bonus 1000 -z 100000,100000 -r 20000,100000`).
   - On 8 re-simulated cases it recovers the long allele for LongTR (DM1 expanded 4/4 → 5/74, SCA1
     27/28 → 28/58, SCA3 29/30 → 30/50, FGF14 no call → 103/104), STRdust, TREAT and STRkit.
   - Still failing: FMR1 302 CGG (100 bp CGG-rich flank) stays clipped for LongTR, RFC1 5 kb AAGGG (15 bp
     flanks) maps to chrX, and MUC1 (6 bp flank) stays uncalled.

Full 38-run set re-simulated with `minimap2_amplicon` and the flank-aware settings (exact / within 2 %):

| Stratum | n | LongTR | TRGT | STRdust | TREAT | vamos | tandem-genotypes | STRkit | straglr | NanoRepeat |
|---|---|---|---|---|---|---|---|---|---|---|
| normal | 14 | 0.71 / 0.86 | 0.36 / 0.93 | 0.64 / 1.00 | 0.57 / 1.00 | 0.00 / 0.50 | 0.21 / 0.79 | 0.14 / 0.71 | 0.21 / 0.36 | 0.31 / 0.46 |
| expanded | 14 | 0.36 / 0.57 | 0.00 / 0.57 | 0.14 / 0.29 | 0.07 / 0.71 | 0.00 / 0.29 | 0.00 / 0.64 | 0.00 / 0.50 | 0.00 / 0.14 | 0.00 / 0.42 |
| very_long (5 kb) | 7 | 0 / 0 | 0 / 0.14 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.14 | 0 / 0 | 0 / 0 | 0 / 0 |

(NanoRepeat n is 13/12/5: it failed on six FMR1/FGF14 cases.) `normal` is now usable for most callers; TREAT and
STRdust are within 2 % on every case. At 5 kb every caller reports two short alleles, and that is the PCR model
working as set: with `e_max 0.95, alpha 5e-5` over 25 cycles the 5 kb product is about 5 % of reads (DM1 25 of
474, FGF14 31 of 469), and no caller reports an allele with that little support. Whether real long-range PCR
of a 5 kb expansion yields more is the #83 calibration question.

## Findings

- **Exact vs ±2 %.** On 5 kb HiFi, exact counts are rare for every caller (≤ 0.13), but most calls are within
  2 % (100 bp). ONT beats HiFi on exact calls at every stratum for LongTR, TREAT and tandem-genotypes. The
  HiFi model (PBSIM3 10 passes + ccs) carries more in-repeat stutter than real Revio data (#65), so the HiFi
  numbers are probably pessimistic.
- **TRGT** takes HiFi only, so it has no ONT results. On WGS HiFi it is close to LongTR and TREAT within 2 %,
  but lower on exact calls in most strata.
- **NanoRepeat** does not finish on most `very_long` cases: no result within 90 min at 48 GB (42 of 52 WGS
  cases, both Cas9 expanded and very_long). It also leaves about a third of `normal` alleles uncalled. Treat its
  `very_long` row as a runtime limit, not an accuracy number.
- **straglr**: the columns above are a rerun of all 500 WGS cases after two harness fixes.
  - **Haploid X:** on X in XY, its single allele was doubled into two, so 67 of 500 d30 rows failed the allele
    count.
  - **Motif list:** the loci BED gave only the primary motif. straglr keeps only reads whose TRF motif is
    listed, so it dropped GCN polyalanine (PHOX2B, ARX, HOXA13), RFC1 classes, FAME1 and MUC1. The BED now
    lists every catalog motif.
  - **Effect on a 92-case d30 sample** (every case with a straglr miss, plus every fifth other case; 184 rows,
    HiFi/ONT): misses fell from 53/45 to 4/4, exact calls rose from 15/19 to 44/57, and mean signed error moved
    from −46/−72 to −2/−1 units. The 8 remaining misses are XYLT1, which has no straglr catalog entry.
  - **Effect on all 500 cases:** 2 rows per stratum stay uncalled (XYLT1), and 70–90 % of cases are within 2 %,
    up from 31–69 %. Exact calls stay below LongTR and TREAT, and HiFi 5 kb alleles are undercalled (mean −42
    units).
  - **Unchanged settings:** `--min_support 2`, `--min_cluster_size 0.1` and `--flank_size 80` match the straglr
    1.5.6 defaults. `--max_str_len` is ignored for `--loci`.
- **Mosaic** (somatic spread, 8 cases): no caller gets more than 3/8 exact.
- **vamos** reports per-unit composition. Mean composition accuracy is 0.93–0.96 at normal to expanded, 0.77/0.86
  (HiFi/ONT) at 5 kb, 0.63–0.66 on mosaic cases.

## tralala caller (2026-11-15)

The Rust genotyper `tralala` (berntpopp/tralala at ea1372e, 0.1.0; installed as `tralala-caller` because the
simulator's binary has the same name) on the same cases, `--caller tralala_caller`: `catalogs/trgt.bed`,
`--sex`, tech, assay and PCR mode left on auto. Exact / within max(1 unit, 2 %):

| Set | normal | intermediate | expanded | very_long | class | extra | mosaic |
|---|---|---|---|---|---|---|---|
| WGS HiFi | 0.88 / 0.98 | 0.78 / 0.98 | 0.68 / 0.98 | 0.04 / 0.92 | 0.52 / 0.98 | 0.42 / 1.00 | 0.25 / 0.62 |
| WGS ONT | 0.91 / 0.97 | 0.87 / 0.96 | 0.79 / 0.98 | 0.13 / 0.96 | 0.60 / 1.00 | 0.42 / 0.92 | 0.50 / 0.62 |
| Cas9 HiFi | 0.95 / 1.00 | 0.84 / 1.00 | 0.53 / 1.00 | 0.00 / 1.00 | | | |
| Amplicon HiFi | 0.79 / 0.93 | | 0.29 / 0.93 | 0.00 / 0.29 | | 0.33 / 0.33 | |

On HiFi it matches LongTR and TREAT on exact calls (best on `expanded`, 0.68) and is within 2 % on 0.98 of
normal to expanded cases, the best of the ten callers. On ONT it trails TREAT and LongTR on exact calls (expanded
0.79 vs 0.96/0.94, 5 kb 0.13 vs 0.81/0.67) but is within 2 % as often. One ONT `expanded` outlier gives a mean
signed error of +38 units. On amplicons it is the best on `normal` exact (0.79, LongTR 0.71) and within 2 % on
13 of 14 `expanded` (the next best is TREAT, 10), and the only caller to size two of seven 5 kb products. Its
2 no-calls per WGS stratum are XYLT1, the patched pack, as for the others.

## ONT adaptive-sampling panels (#162, 2026-11-19)

Real ONT R10.4.1 adaptive-sampling panel reads (pooled aggregates over 7 samples at C9orf72, RFC1, FMR1,
HTT and DMPK) are much shorter and noisier than `native_ont` (HG002 sup WGS):

| | Panel | `native_ont` |
|---|---|---|
| read length, q50 | about 6 kb | 25-31 kb |
| mismatches / insertions / deletions | about 1 % each | 0.3 / 0.1 / 0.1 % |

Short reads matter at expansions because many end inside the repeat. These *censored* reads are the main
evidence on real data, but `native_ont` WGS cells almost never produce them.

**Setup.** `adapters/native_ont_panel.toml` sets the panel read length and error rates. Combine it with the
wgs library's `adaptive = { buffer_bp, reject_len, enrichment, repeat_start_bp }` block. For C9orf72 at
coverage 6:
`adaptive = { buffer_bp = 10000, reject_len = { mean = 600, sd = 200 }, enrichment = 5.0, repeat_start_bp = 200 }`.
`repeat_start_bp` ejects reads that start inside a repeat, which real panels never keep (#162).

**First validation** (before the #162 tail refit):

- Read length q10/50/90 is 2.2-2.7 / 6.3-6.4 / 10.1-10.3 kb; mismatches and deletions are 1.0 %.
- The tract gets 16-25 reads (real 18-38). A 1600-unit allele gives 6 spanning reads (the normal allele) and
  19 censored.

**Pore stalls.** Real expanded alleles keep about one spanning read against 8-9 censored, fewer than read
length alone predicts. The native parameter `gc_run_stall` models this as a per-bp stop probability inside
G/C runs >= 12 bp (single-end reads only). The results below used 0.002; current values and their fit are in
the adapter's TOML comments.

- 144-unit allele: 8 spanning (both alleles), 12 censored.
- 400-unit allele: 7 spanning (all from the normal allele), 16 censored.

**Soft-clipped ends.** `end_junk` is now 0.015. Among reads clear of the tract, 7.5 % have 3' clips > 10 %
(real 6.8 %).

## Repeat slips by length, three platforms (2026-11-29)

**Superseded by [Clean loci](#clean-loci-2026-11-29-refit) below.** About 7 % of these loci carry real HG002
alleles, which inflated many of the real-data values. The table shows read-level whole-unit changes at pure
repeats listed as hom-ref in GIAB HG002 TR v1.0.1 Tier1. Loci come from the
longest exact run in each Tier1 region with deltas 0/0. Every read spanning the interval ±20 bp contributes its net
CIGAR length change inside the interval, in units, with ±3-unit outliers trimmed. The table gives the share of reads
±1 unit off. The sim column is measured with the same loci and counting, on a sim over the same regions where every
locus has its own slip multiplier.

| period, units | loci | ONT R10 sup | sim native_ont | HiFi Revio | sim native_hifi | Illumina PCR-free |
|---|---|---|---|---|---|---|
| 2, 8–12 | 149 | 0.128 | | 0.021 | 0.012 | 0.002 |
| 2, 12–20 | 150 | 0.225 | | 0.094 | 0.099 | 0.032 |
| 2, 20–30 | 194–200 | 0.313 | 0.308 | 0.230 | 0.211 | 0.092 |
| 2, 30–36 | 6–7 | 0.286 | 0.305 | 0.333 | 0.388 | |
| 3, 8–12 / 12–20 | 149 / 145 | 0.040 / 0.092 | | 0.020 / 0.085 | 0.011 / 0.089 | 0.012 / 0.060 |
| 4, 8–12 / 12–20 | 150 / 148 | 0.044 / 0.101 | | 0.039 / 0.095 | 0.030 / 0.097 | 0.030 / 0.089 |

Real ONT at exact lengths is 0.198 / 0.264 / 0.316 / 0.306 / 0.310 at 12–13 / 16–17 / 20–21 / 22–23 / 24–26 units.
- **ONT:** levels off near 20 units, hence `repeat_slip_units_max = 22` in `native_ont`.
- **HiFi:** near zero up to about 8 units, then about linear in the units beyond, hence `repeat_slip_units_free` (8 here, 7 after the clean refit)
  in `native_hifi`.
- **Illumina:** bounds anything the sample itself contributes, such as cell-line mosaicism. Most of the HiFi and ONT
  shares are therefore platform error.
- **Library `stutter`:** acts on pack haplotypes only. Background regions get slips only from a native adapter's own
  `repeat_slip_*`. The short-read adapters have none, so short-read background repeats read without slips: sim
  0.000–0.004 against real 0.002–0.092 above.
- **Non-unit changes:** reads off by a non-whole number of units come out about 2× real in `native_ont` at 20–30 units
  (0.051 vs 0.027). A uniform rate change doesn't fit, because the real share is highest at short repeats, and HiFi at
  the same loci shows as much, so part of it is sample or truth noise. Left as is.

### Clean loci (2026-11-29 refit)

Deltas of 0/0 do not prove a locus is hom-ref. At 77 of 1107 loci, the reads of one or both phased haplotypes
(HP tags) sit at one nonzero offset on both HiFi and ONT; 33 of these have a length record in the GIAB TR VCF
itself. A correct selection also needs every caller to be TN (Tier1 BED column 5 `TN_TN_TN`). The table uses
only the 874 loci where both HiFi and ONT haplotypes read the reference. Counting is as above, with minimap2
for real and sim reads. The sim columns use the refit parameters.

| period, units | loci | ONT | sim native_ont | HiFi | sim native_hifi | Illumina | sim background_slips |
|---|---|---|---|---|---|---|---|
| 2, 8–12 | 139 | 0.128 | 0.131 | 0.021 | 0.021 | 0.003 | 0.004 |
| 2, 12–20 | 121 | 0.217 | 0.198 | 0.075 | 0.090 | 0.013 | 0.012 |
| 2, 20–30 | 132 | 0.289 | 0.304 | 0.174 | 0.165 | 0.014 | 0.014 |
| 3, 8–12 / 12–20 | 132 / 111 | 0.031 / 0.045 | 0.030 / 0.053 | 0.014 / 0.044 | 0.012 / 0.046 | 0.003 / 0.007 | 0.003 / 0.013 |
| 4, 8–12 / 12–20 | 129 / 108 | 0.012 / 0.031 | 0.019 / 0.023 | 0.009 / 0.027 | 0.011 / 0.029 | 0.002 / 0.003 | 0.002 / 0.004 |

±2 units: ONT 0.022 / 0.031 / 0.052 (period 2; sim 0.019 / 0.037 / 0.053), HiFi <= 0.008 (sim <= 0.005), Illumina
<= 0.007. Illumina is now near zero, so the HiFi and ONT slips are platform error. The earlier fits were 2-4x
too high at periods 3-4 and about 10x too high in the HiFi ±2 tail; the old `background_slips` setting was
about 7x too strong. A classifier that separates real from simulated HiFi reads at the clean loci dropped from
a locus-bag AUC of 0.854 to 0.753 after the refit (lower is more realistic; bin2 e1bag.py).
