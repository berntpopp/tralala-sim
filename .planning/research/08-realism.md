# Realism and targeted enrichment: analysis and options (2026-11-13)

Question: are tralala's simulated benchmarks as hard as real data, and how do we make them so?
Short answer: **unknown, and almost certainly easier.** No sim-vs-real comparison exists yet. This
document lists the gaps, a way to measure them, and implementation options ranked by expected
gain per effort. Sources: own repos (MucOneUp, ReSeq2, pulsar-sim; surveyed read-only) and the
literature (PMIDs below; claims marked *unverified* were not checked in full text).

## 1. Why the current benchmark is optimistic

What `tools/bench.py` simulates today (docs/benchmark.md):

| Aspect | Current | Real data |
|---|---|---|
| Illumina errors | `native_basic`: uniform fragments (400±50), substitutions only, Q30 flat | context-dependent systematic errors, quality decay, indel slippage in homopolymers/STRs, long fragment tail (ReSeq, PMID 33608040) |
| Coverage | uniform at the locus | GC dropout: in PCR WGS, FMR1 was assessable in 1 of 12 samples, HTT unaffected (EH 2017, PMC5668946) |
| Library stutter | none in WGS (amplicon only) | PCR libraries have up to 9x more STR errors than PCR-free (Fungtammasan 2015, *Genome Res* 25:736) |
| Genome background | reads only from locus ±2 kb | real mapping and MAPQ. **Measured (#60): no effect on EH calls** — with catalogues without `OfftargetRegions`, EH reads only the locus ±1 kb; it matters for EH streaming mode / EHdn only |
| Flanks | reference sequence, no SNPs | ~1 SNV/kb het, flank indels; phasing callers (strkit, TRGT, LongTR) depend on them |
| HiFi | PBSIM3 + ccs | MucOneUp measured its PBSIM3 HiFi at ~Q21 vs ≥Q30 real (*for its amplicon profile; ours unmeasured*) |
| ONT | PBSIM3 ONT model | PBSIM3 ONT error floor ~3.5–4% (MucOneUp docs); R10 real ~2%; repeat indels dominate (LongTR, PMC11229021) |
| Scoring | exact repeat count | papers use ±1 unit (TRGT), length bins, size error, EH CI, Truvari (GIAB TR) |

Expected direction: errors and stutter hurt LongTR/TRGT/strkit less than reality (too clean); the
missing background inflates EH accuracy for long alleles in one direction (no spurious IRRs) and
hides real dropout (GC) in the other. Both biases are plausible; only measurement will tell which wins
per locus.

## 2. Measure first: the "twin" calibration experiment

Simulate the *same genotypes* as a real sample with a known truth, run every caller on both, and
compare caller error per locus (paired). The realism gap is `err(real) − err(sim)`; a feature is
worth implementing only if it closes part of that gap.

Real samples (public, consented reference material; reads stay on the cluster, only aggregate
metrics and fitted parameters are committed — AGENTS rule 5):

| Platform | Sample / data | Truth |
|---|---|---|
| Illumina PCR-free 2×151, ~40x | CHM1–CHM13 (SynDip) ERR1341796 (verified in PMC10197592) | 146,640 TR genotypes from CHM1/CHM13 assemblies (Weisburd 2023, PMID 37214979) |
| HiFi, ONT | HG002 (GIAB) | HG002 Q100 assembly; GIAB TR v1.0 (PMID 38671154; deprecated in favour of Q100, *path unverified*) |
| Expansions | PacBio PureTarget Coriell datasets (vendor, *format unverified*); EGA Coriell WGS (EGAS00001002462, controlled access) | GeT-RM consensus sizes (CDC tables) |

Read-level statistics compared per locus between real and twin BAMs (realism harness, design from
pulsar-sim `results/H4_realism.md`: KS ≤ 0.10, W1/IQR ≤ 0.10, JSD ≤ 0.02 bits, each against a
real-vs-real floor, ≥3 real runs, leave-one-out):
- read classes per allele: spanning, flanking, in-repeat (IRR) pairs, and IRR pairs anchored elsewhere;
- depth over repeat / depth over flank, vs repeat GC;
- stutter: per spanning read, units − true allele units (histogram);
- indel and mismatch rate inside vs outside the repeat; MAPQ and soft-clip distributions;
  fragment length; quality by cycle.

Lesson carried over from pulsar-sim: never use the simulator to make the reference sample
(its first "all PASS" report was circular), and never fit on one run.

## 3. Options

Effort S ≤ 1 day, M ≤ 1 week, L > 1 week. "Gain" is the expected effect on how far the callers'
results move toward real.

### 3.1 Short reads

| # | Option | Effort | Gain | Notes |
|---|---|---|---|---|
| S1 | **ReSeq2 as the benchmark adapter** | S | high | adapter exists (`adapters/reseq2.toml`); profile `Hs-Nova-TruSeq.reseq` (+ `.ipf`, Zenodo 10.5281/zenodo.19383555, MIT) is local in MucOneUp. Gives systematic errors, GC spline coverage, fragment tail. Also: learn a profile from ERR1341796 itself (`reseq2 illuminaPE -b`) |
| S2 | **Spike-in into a real BAM** | M | high | EHdn precedent (PMID 32345345, Methods "Simulated repeat expansions"). Simulate locus ±2 kb, drop the real reads in that window, merge. Background (CHM1–CHM13 or HG002) gives real IRR sinks, mapping, MAPQ. samtools only; binary crate. Caveat: boundary pairs and the sim haplotype's reference flanks vs the real sample's SNPs |
| S3 | **WGS library stutter** (PCR / PCR-free switch) | S–M | med | generalise the amplicon `stutter` to `wgs` molecules; parameters from HipSTR PCR/PCR-free models or fitted on the twin data |
| S4 | **Repeat GC dropout presets** | S | med | the `gc` curve exists; add PCR/PCR-free presets fitted on twin data (sanity target: EH 2017 FMR1 numbers) |
| S5 | **Flank variation on by default** | S | med | `[emit.snps] random_per_kb` exists; bench should use ~1/kb het. Later: sample from gnomAD site frequencies (no individual data) |
| S6 | Native Illumina model port | M | med | pulsar-sim's per-cycle quantile copula + homopolymer slippage (Rust, fitted on HiSeq 2×75 RNA): deterministic and fast, but needs refitting on DNA, and slippage covers only mono-runs |

**S1 measured (2026-11-13).** A profile trained on HG002 NovaSeq PCR-free chr20 + chr21
(`tools/train-reseq-profile.sh`, ~3.7 h) against the stock `Hs-Nova-TruSeq`, same 64 packs and genotypes,
`tools/realism.py` vs HG002: insert size median 514 → 374 bp (real 377; KS 0.42 → 0.019, now passes),
flank mismatch rate passes (W1/IQR 0.12 → 0.075), soft-clipped flank reads 2.4 → 3.6 % (real 4.6 %),
repeat/flank depth ratio 0.82 → 0.90 (real 0.96); pooled gates 16 → 17 of 26. Worse: GC-depth (two more
bins fail; under-coverage below GC 0.55, +8 % at ≥ 0.65, likely too little extreme-GC sequence on two
contigs). EH accuracy unchanged within noise.
Retrained on chr19–chr22 (4c, 51.5 M reads, ~2.9 h): insert size kept (median 377, KS 0.013 vs floor
0.012), soft clips 4.0 %, spanning reads off the modal length 2.8 % (real 2.0 %), pooled gates 18 of 26.
GC improves only at the AT end: < 0.35 and 0.35–0.45 now pass with real-like depth, 0.45–0.65 still
sags (0.95–0.98 vs 0.99–1.01) and ≥ 0.65 is +7 % (summed bin KS stock .38, 2c .57, 4c .48). EH
unchanged. The 4c profile is the documented short-read benchmark profile and the script's default
(`docs/benchmark.md`); the next short-read gap is mid/high-GC depth (more contigs or S4 presets) and S2/S5.

### 3.2 Long reads

| # | Option | Effort | Gain | Notes |
|---|---|---|---|---|
| L1 | **Measure HiFi/ONT error in repeats** vs HG002 real | S | gate | decides L2/L3 |
| L2 | ONT empirical channel from MucOneUp | M | med | fitted on PRJEB92208 R10 (2.27% sim vs 2.14% real); per-homopolymer stutter table, per-read error scale. Port as native adapter or call MucOneUp |
| L3 | HiFi error model fit (PBSIM3 parameters or pulsar-sim HIFI_HP_DEL curve) | M | med | MucOneUp found Q21 vs Q30 |
| L4 | Squigulator / seq2squiggle + dorado (signal level) | L | high for ONT | basecaller errors in repeats emerge naturally; GPU and runtime cost |
| L5 | Realistic read-length distributions per platform | S | low–med | spanning-read counts for kb-scale alleles depend on the tail |

### 3.3 Targeted enrichment (new library kinds)

| # | Kind | Molecule geometry | Effort | Prior art |
|---|---|---|---|---|
| T1 | **`cas9`** (PacBio PureTarget / No-Amp; ONT nCATS) | PureTarget/No-Amp: both ends fixed at the two guide cuts (~2–3 kb around the repeat), no PCR, methylation kept. nCATS: one end fixed at the cut, the other open, reading away from it; off-target from random breakage | S–M | none (no published simulator found). Reuses the amplicon primer locator: guides are sequences located on each haplotype; reads = cut-to-cut molecules (or cut + length draw) |
| T2 | **`adaptive`** (ONT read-until) | WGS molecules; off-target reads truncated to a rejection length (~500 nt *unverified*), on-target kept (~15 kb median *unverified*); enrichment factor and decay as parameters | S | Icarust, SimReadUntil (signal-level; overkill) |
| T3 | **`capture`** (hybrid capture, exome/panel) | random fragments that overlap a probe by ≥ 50% (Wessim2/MucOneUp), probes from a user BED (public kit BEDs, never committed real reads), off-target fraction, GC + repeat-interior penalty (MucOneUp: VNTR penalty 0.39 from 1,043 Twist v2 exomes) | M | Wessim2, CapSim (BSD), MucOneUp. Today's `wgs` `capture`/`gc` thinning is the cheap approximation |
| T4 | amplicon (exists) | both ends at primers, stutter, chimeras | done | add PCR-free switch only via S3 |

MucOneUp's capture uses reads of real exomes as pseudo-probes; tralala cannot ship those (rule 5),
hence probe BEDs or a tiling model.

### 3.4 Scoring

| # | Option | Effort |
|---|---|---|
| E1 | Report ±1 unit, within 5%/10%, signed size error, EH CI containment, all stratified by allele length vs read length, fragment length and 1 kb | S |
| E2 | Sequence-level scoring (interruptions, edit distance) with Truvari bench/refine for long-read callers | M |

## 4. Recommended order

1. **E1 + S1 + S5** (S each): rerun the existing bench with ReSeq2 and flank SNPs, report the new
   metrics. Cheapest test of how much "realism" moves the numbers.
2. **Twin experiment** (§2) on CHM1–CHM13 (short) and HG002 (HiFi/ONT) at the 69 disease loci plus a
   random TR sample from the truth set; realism harness `tools/realism.py`. This is the decision point.
3. ~~S2 spike-in~~ done (#60): no effect on EH at default settings (22/22 identical calls on HG002 30x); keep it for the twin experiment and for callers that read genome-wide.
4. **T1 `cas9`, T2 `adaptive`** (no simulator exists for either; PureTarget is the clinical TR assay
   people actually run), then **T3 `capture`** with probe BEDs.
5. Long-read error fits (L2/L3) only where the twin gap says so.

## 5. References (checked unless marked)

- Schmeing & Robinson 2021, ReSeq, *Genome Biol* 22:67, PMID 33608040.
- Dolzhenko et al. 2017, ExpansionHunter, *Genome Res* 27:1895, PMC5668946.
- Dolzhenko et al. 2020, ExpansionHunter Denovo, *Genome Biol* 21:102, PMID 32345345 (spike-in method, verified in full text).
- Weisburd et al. 2023, TR truth set (CHM1–CHM13), bioRxiv, PMID 37214979 (ERR1341796 verified in full text).
- English et al. 2024, GIAB TR benchmark, *Nat Biotechnol*, PMID 38671154.
- Dolzhenko et al. 2024, TRGT, *Nat Biotechnol*, PMID 38168995.
- Ziaei Jam et al. 2024, LongTR, *Genome Biol* 25:176, PMC11229021.
- Fungtammasan et al. 2015, STR-FM, *Genome Res* 25:736 (*numbers from agent summary*).
- Willems et al. 2017, HipSTR, *Nat Methods* (stutter models).
- Gilpatrick et al. 2020, nCATS, *Nat Biotechnol*, PMC7145730 (*numbers unverified*).
- Payne et al. 2021, readfish, *Nat Biotechnol* 39:442 (*numbers unverified*).
- Sehgal et al. 2024, simTR, *Bioinformatics* (*unverified*).
- Own repos: MucOneUp (`docs/guides/vntr-capture-efficiency.md`, `realistic-read-simulation.md`),
  ReSeq2 (`docs/user-guide`), pulsar-sim (`results/H4_realism.md`).

## 6. Measured long-read gaps (L1, 2026-11-13)

HG002 real (HiFi Revio 48x; ONT R10 sup, PAW71238) vs PBSIM3 defaults from the first long-read bench
(2 kb flanks, region alignment), `tools/realism.py`, 64 loci pooled. Read length and fixed-start rows
are window artefacts of that bench setup, not of PBSIM3; the error rows are real model gaps.

| Metric | HiFi real | HiFi sim | ONT real | ONT sim |
|---|---|---|---|---|
| Median read length | 17.2 kb | 4.0 kb | 28.1 kb | 4.0 kb |
| Fixed-start fraction per locus | 0.02 | 0.93 | 0.04 | 0.64 |
| Indel rate, flank | 0.0012 | 0.0047 | 0.0023 | 0.0147 |
| Repeat length deviation = 0 bp | 90 % | 81 % | 90 % | 62 % |
| MAPQ ≥ 60, flank | – | – | 0.99 | 0.77 |

PBSIM3's ONT model is ~6x too noisy for R10 sup in flanks and puts 38 % of reads off the true repeat
length (real: 10 %), so ONT benchmark numbers are pessimistic. Decision: L2 (empirical ONT channel)
is worth doing.

HiFi recalibrated (25 kb flanks, genome-wide alignment, Revio length model 16.7 ± 4.7 kb): read length
now matches (median 17.8 vs 17.2 kb, KS 0.06) and fixed starts vanish (0.01 vs 0.02). Flank indel rate
vs PBSIM3 `pass_num`: 10 → 0.0033, 15 → 0.0015, 20 → 0.00105 (real 0.0012); default set to 20. The
in-repeat metrics of that run are not comparable (the bench sweeps repeat lengths, so one locus mixes
genotypes); they need the per-locus twin run (#59).

ONT recalibrated (2026-11-13). Real HG002 R10.4.1 sup (chr20, 17.8 k primary reads, aggregate): per-read
length mean 18.2 kb, sd 16.2 kb, median 15.8 kb; per-read accuracy median 0.993 (mean 0.968); per-read
median error rates sub 0.0025, ins 0.0018, del 0.0023 bases per aligned base. PBSIM3's ONT models cannot
reach that: QSHMM-ONT-HQ and ERRHMM-ONT-HQ cap at `accuracy_mean` 0.99 (0.995 gives identical reads),
realised median accuracy ~0.978. PBSIM3's sample mode with a real R10 FASTQ overshoots (median 0.998, the
sup qualities are optimistic). So the adapter keeps QSHMM-ONT-HQ at 0.99 with the real length model and
moves the ~3x excess error budget to substitutions. Twin run: 44 single-segment autosomal loci simulated
at HG002's genotypes (the two modal HiFi spanning lengths), 40x, 50 kb flanks, genome-wide minimap2, so
the in-repeat rows are comparable:

| Metric (sim vs real) | real | before (0.95, 39:24:36, 5.7 kb) | len only (0.99) | 75:10:15 | 90:4:6 (new) | ERRHMM-ONT-HQ |
|---|---|---|---|---|---|---|
| Median read length at loci | 28.1 kb | 6.2 kb | 29.9 kb | 29.0 kb | 29.0 kb (KS 0.14) | 29.0 kb |
| Indel rate, flank (median) | 0.0024 | 0.0133 | 0.0096 | 0.0061 | 0.0025 (KS 0.19) | 0.0088 |
| Flank reads with 0 indels | 4 % | 0.3 % | 16 % | 22 % | 23 % | 19 % |
| Repeat length deviation = 0 bp | 93 % | 66 % | 74 % | 79 % | 85 % | 74 % |
| Repeat length deviation 1-2 bp | 2.8 % | 24 % | 20 % | 17 % | 12 % | 17 % |
| Per-read median mismatch rate | 0.0025 | 0.014 | 0.010 | 0.016 | 0.020 | 0.007 |
| MAPQ ≥ 60, flank | 0.99 | 0.99 | 1.00 | 0.99 | 1.00 | 1.00 |

The earlier MAPQ gap (0.77) was the 2 kb-flank window, not the error model. After calibration the
in-repeat gap is still large: 15 % of spanning reads off the modal repeat length vs 7 % real (1-2 bp
slips 4x real), with substitutions 8x real and too many indel-free reads. An empirical R10 error
channel (L2) is needed to close it; PBSIM3 parameters are exhausted.
