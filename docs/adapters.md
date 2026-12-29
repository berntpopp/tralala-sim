# Read-simulator adapters

`tralala-sim` builds the haplotypes and owns ploidy, coverage split, seeds and truth. Each simulator
call sees only **one haploid FASTA** (`cas9` jobs use a multi-record one). `tralala-sim` then renames
the reads and records where each came from.

- **`native_basic`:** built in. Uniform fragments, paired or single-end, substitution errors, fixed
  Phred qualities. Needs no external tool, so it drives the smoke test, CI and golden files.
  - **With a coverage,** the depth matches it, as in a window cut from a chromosome (#219). The job
    spends `coverage × L` read bases on a haplotype of length `L`. Fragments start uniformly; one that
    runs off the end is dropped but still counted, so the interior gets the full coverage and the
    ends thin out.
  - **Short haplotypes.** On a haplotype shorter than two reads, a single-end read is clipped instead
    (charged `f × L / (L + f - 1)` for fragment length `f`). A template no longer than the read is
    read whole. A clipped read is not a whole molecule, so it has no fold-back at the cut.
  - **With `reads`,** exactly that many reads come out, starting only where the fragment fits.
  - Optional parameters are listed under [`native_basic` parameters](#native_basic-parameters).
  - The defaults of `gc_run_bp`, `end_junk_pct`, `foldback_pct` and `duplicate_clip_bp` are chosen,
    not fitted to real reads (#164, #165, #188, #220).

    | Adapter | Models | Library setting |
    |---|---|---|
    | `native_illumina_pcrfree` | HG002 NovaSeq PCR-free fragments | |
    | `native_illumina_capture` | exome fragments and duplicates (`duplicate_rate` 0.16) | |
    | `native_hifi` | HG002 Revio | no `stutter`: since 2026-11-29 the adapter has its own slips |
    | `native_ont` | HG002 ONT R10.4.1 sup | `stutter = { per_unit = 0.002, expand_fraction = 0.6 }` |
    | `native_ont_panel` | R10.4.1 adaptive-sampling panels ([benchmark-long.md](benchmark-long.md)) | an `adaptive` block |

    `native_hifi` slips (`repeat_slip_units_free = 7`) are fitted on HG002 Revio at phase-clean GIAB
    Tier1 hom-ref repeats, also outside packs. Before that,
    `stutter = { per_unit = 0.002, expand_fraction = 0.65 }` matched Revio length errors at the pack
    loci (#65, [benchmark.md](benchmark.md)). PBSIM3 + ccs cannot match them, and PBSIM3 ONT reads
    repeats 1-2 bp short too often.
- **Command adapters:** one TOML file per simulator under `adapters/` (ReSeq2, PBSIM3, ...).
  The file declares the argv template, the outputs to collect, how read origins are recovered and
  the tool's determinism class (`exact`, `sorted_exact`, `none`). Adding a simulator means adding a
  file, not Rust code. Outputs may be gzipped (`.fq.gz`, `.maf.gz`); `tralala-sim` decompresses them.
- **Reads or coverage:** if a tool accepts only one of the two (PBSIM3 takes depth only), set
  `read_len_param` to the `params` key holding its mean read length. `tralala-sim` then converts
  `reads = ceil(coverage × hap_len / bases)` or `coverage = reads × bases / hap_len`, with
  `bases` = read length (single-end) or twice it (paired, one read = one pair), and records
  requested and passed values in `provenance.json` (`reads[].conversions`). Without it, such a job
  stops with an error.
- **Zero-read jobs:** a job for exactly 0 reads or coverage 0 gives no reads and does not run the
  tool (its provenance `argv` is empty; a paired adapter gets an empty R2). With
  `skip_rounded_zero = true` (needs `read_len_param`), a coverage job whose
  `round(coverage × hap_len / bases)` is 0 is skipped too. Only `reseq2.toml` sets it, because small
  stutter jobs make ReSeq2 compute 0 read pairs and crash (SIGFPE). It declares `read_len = "151"`
  (NovaSeq). Shorter-read profiles skip a few more near-zero jobs; longer-read ones can still crash.
  Other adapters run every non-zero job. A tool failure is always an error.
- **Multi-record templates (`[template]`, for `cas9`):** `cas9` libraries send all molecules of a
  haplotype (and all genome-wide off-target molecules) as one multi-record FASTA (`>t0`, `>t1`, ...)
  per job. Command adapters declare `[template]` (`args`, optional `post`, `reads`, `truth`; PBSIM3
  uses `--strategy templ --template {input}`) with `origin.kind` in `maf`, `maf_zmw` or `sam` so
  `tralala-sim` maps every read back to its template record `t<i>`. An adapter without template
  mapping is a hard error for `cas9`.
- **Safety:** argv is rendered without a shell, from run-config values and resolved paths only,
  never from pack strings.
- **Determinism:** a run's provenance records the weakest class among its adapters. The class is
  verified by running twice and comparing bytes: the e2e tests do this for `native_basic`, and
  `make test-external` for PBSIM3 (CLR and HiFi) and ReSeq2. Do the same for a new adapter.
- **Post commands:** `post = [[argv], ...]` runs extra commands in the job directory after the
  tool, in order, with the same placeholders (e.g. `ccs` on PBSIM3 multi-pass output in
  `pbsim3_hifi`). A failing step stops the run and names the command. Provenance records them as
  `post_argv`; each step logs to `tralala.post<i>.std{out,err}.log`.
- **Scratch:** every command (tool, post steps, aligner steps) runs with `TMPDIR` set to
  `tralala.tmp/` inside its own job directory, so concurrent jobs (`threads > 1`) never share
  temporary files: ccs names its scratch BAMs after the input (`thread.0_0.sim.hifi.bam`), the
  same in every job.
- **Header comments:** `tralala-sim` renames reads but keeps SAM-tag tokens (`XX:T:value`) from a
  FASTQ header comment, tab-separated after the new name; other comment text is dropped. This
  carries ccs's `rq` (read quality) from `pbsim3_hifi` (TRGT and other PacBio tools drop HiFi reads
  without it) and native ONT `MM`/`ML`/`MN` methylation tags. `minimap2_hifi` and `minimap2_ont`
  run with `-y`, copying the tags into every alignment record; the other aligners ignore comments.
- **Version probe:** `version_cmd`'s first output line goes into provenance. A probe that fails is
  an error; a tool with no version flag declares `version_cmd = []` and is recorded as "unknown".

## `native_basic` parameters

All are optional and off by default, so older configs give the same reads. A malformed range, or a
parameter without the feature it needs, is an error.

### Reads and fragments

| Param | Effect | Needs |
|---|---|---|
| `fragment_shape` | `normal` (default) or `lognormal`: right-skewed paired template lengths with the same `fragment_mean` / `fragment_sd`, as in real Illumina libraries | |
| `read_len_sd` | single-end read lengths are normal around `read_len` | |
| `end_junk` | probability of a soft-clippable random end | |
| `end_junk_pct` | length of that end, % of the read: integers `min-max`, 1-100, drawn uniformly; default `10-25` | `end_junk` |
| `junk_gc` | G/C share of `end_junk` bases (GC-rich junk after GC-rich repeats) | |
| `foldback` | probability that a single-end read continues as the reverse complement of its own end (ONT fold-back) | |
| `foldback_pct` | length of the returning end, same format; default `50-100` | `foldback` |
| `fold_error` | extra substitution rate on the returning part | |
| `duplicate_rate` | probability, repeated, that a molecule is read again with its own errors, at the same outer coordinates (PCR duplicates for `bwa_mem_markdup` to flag). The read count stays the same, so about this share of reads are duplicates. Haploid jobs only | |
| `duplicate_clip` | probability that a duplicate starts one read with random bases, which aligners soft-clip: same molecule, moved mapped end | |
| `duplicate_clip_bp` | number of those bases: `min-max`, min >= 1, clipped to the read length; default `5-15` | `duplicate_clip` |
| `tags` | SAM tags on every read, e.g. `rq:f:0.999` for HiFi tools | |

With `read_len_sd`, a read never extends past its haplotype window. On windows shorter than
`read_len`, every read is the whole window, and the run prints a `tralala: note:` naming the shortest
one. Set `flank_bp`, or pad `background` intervals, past the read length.

### Substitutions, indels and qualities

| Param | Effect | Needs |
|---|---|---|
| `ins_rate` / `del_rate` | per-base insertion / deletion probability | |
| `del_len` | probabilities of deletion length 1, 2, 3, ... bp, comma-separated, summing to 1 (within 1e-6). Applies to flank, repeat and homopolymer deletions; clipped at the read end. Unset: 1 bp | `del_rate` |
| `ins_len` | the same for insertions: random bases for `ins_rate` / `repeat_ins_rate`, copies of the base for `homopolymer_ins_rate` | `ins_rate` or `homopolymer_ins_rate` |
| `sub_len` | the same for bursts of consecutive substitutions. Bases inside a burst skip their own indel and homopolymer draws; a homopolymer insertion on the first base lands after the burst | `error_rate` or `qual_bins` |
| `homopolymer_min` | shortest homopolymer run with its own deletion rate; default 5 | |
| `homopolymer_del_rate` | per-base deletion probability in those runs, overriding the other rates. One value, or one per run length from `homopolymer_min`, the last for all longer runs | `del_rate` |
| `homopolymer_ins_rate` | per-base probability of copying a base, one value per run length from 1, the last for all longer runs. Not used inside tandem repeats with their own rates | |
| `region_rate_sd` | [0, 2], default 0: lognormal sd of a mean-1 strand-symmetric multiplier shared by all reads over a region (canonical 12-mers, ~512 bp blocks, skipping period 1-2 repeats). Scales flank substitution, indel, homopolymer and lower-bin `qual_bins` rates | |
| `qual_bins` | `phred:share:error` bins, comma-separated: Phred 2-60, shares summing to 1. Replaces `qual` and `error_rate`, which must be unset | |
| `qual_bins_scale` | `"true"` scales the lower-bin shares with `read_rate_*` and `region_rate_sd`; error still rises monotonically when the lower shares exceed 1. Default `"false"` | `qual_bins` and `read_rate_sd`, `read_rate_mix` or `region_rate_sd` |
| `qual_ramp` | [0, 2): scales every bin after the first by `1 + ramp (x - 0.5)` at read fraction x; the first bin takes the rest | `qual_bins` |
| `qual_repeat_mult` | three values in [1, 4] for periods 2, 3 and 4-6: multiplies the lower-bin shares inside exact tandem runs >= 12 bp, by the shortest period covering the base | `qual_bins` |
| `context_sub_motif` | 1-6 bases (e.g. `GGC`), matched in read orientation: the base right after each match may be substituted, so errors pile up on one strand. Applied last. No shipped adapter sets it | `context_sub_rate` |
| `context_sub_rate` | probability of that substitution, [0, 1] | `context_sub_motif` |
| `context_sub_qual` | its Phred quality, 2-60; default 11 | `context_sub_rate` |

### Accuracy differences between reads

| Param | Effect | Needs |
|---|---|---|
| `read_rate_sd` | [0, 3]: lognormal sd of a mean-1 multiplier per read on every error rate and on the lower-bin `qual_bins` rates | |
| `read_rate_mix` | `frac:mult`: with probability `frac` in (0, 1), the multiplier is also times `mult` in (1, 100] | |
| `read_rate_max` | > 0: caps the multiplier after `read_rate_mix` before weights. The configured rates are then pre-cap means, so the mean rate is a little lower | `read_rate_sd` or `read_rate_mix` |
| `read_rate_weights` | `sub,indel,hp`, each [0, 3], default `1,1,1`: how strongly each error type follows the multiplier (`m^w`, rescaled to keep the `w = 1` mean). Above 1 widens the spread across reads, below 1 narrows it | `read_rate_sd` or `read_rate_mix` |

Keep the weights small: with a wide `read_rate_sd`, a few extreme reads set the scale, and at 2.6
almost every substitution lands in them.

### G/C runs (single-end reads)

| Param | Effect | Needs |
|---|---|---|
| `gc_run_bp` | shortest G/C run that counts; default 12 | `gc_run_stall`, `gc_run_ins` or `gc_run_derail` |
| `gc_run_stall` | per-bp probability that the read stops (ONT pore stall) | |
| `gc_run_ins` | extra per-base insertion probability (degraded ONT basecalls in long `GGGGCC` tracts) | |
| `gc_run_derail` | per-base probability that the rest of the read becomes random sequence | |
| `gc_run_ins_after` | bases into each run before `gc_run_ins` and `gc_run_derail` start; default 0 | `gc_run_ins` or `gc_run_derail` |
| `gc_run_read_frac` | (0, 1], default 1: share of reads those two act on; the rest stay clean | `gc_run_ins` or `gc_run_derail` |

### Whole-unit repeat slips

These act on exact tandem runs of period 2-6 and >= 12 bp, counted at their primitive period.

| Param | Effect | Needs |
|---|---|---|
| `repeat_slip_2` / `_3` / `_4plus` | per-read probability that a run of period 2 / 3 / 4-6 loses one unit | |
| `repeat_gain_2` / `_3` / `_4plus` | the same for gaining one unit at the run's end; loss + gain <= 1 per period | |
| `repeat_slip_scale` | `run` (default): the values are per run. `unit`: per unit, so a run of n units changes with `1 - (1 - r)^n` | a slip or gain rate |
| `repeat_slip_units_free` | integer >= 1: the first units of a run never slip | `unit` scale |
| `repeat_slip_units_max` | integer >= 1: a run counts at most this many units | `unit` scale |
| `repeat_slip_multi` | share of slips that move two units, in runs of >= 3 units | a slip or gain rate |
| `repeat_slip_geom` | `g` in [0, 1): a slip moves `1 + Geom(1 - g)` units, capped at `units - 1` for losses and 12 for gains | a slip or gain rate; no `repeat_slip_multi > 0` |
| `repeat_slip_locus_sd` | lognormal sd of a mean-1 multiplier per locus on the slip and gain rates. Keyed on 8 bp of flank on each side, so all reads and both alleles share it | a slip or gain rate |
| `repeat_slip_bias_sd` | >= 0: log-odds sd of a per-locus tilt between loss and gain; their sum is kept | a period with both rates > 0 |
| `repeat_slip_read_weight` | `rate,size`, each [0, 3], default `0,0`: noisy reads slip more often (rates times `m^rate`) and further (`repeat_slip_geom` / `repeat_slip_multi` times `m^size`, capped at 0.85 / 0.95) | `read_rate_sd` or `read_rate_mix`, and a slip or gain rate; for `size > 0` also `repeat_slip_geom` in `(0, 0.85]` or `repeat_slip_multi` in `(0, 0.95]` |

### Scattered indels inside repeats

| Param | Effect | Needs |
|---|---|---|
| `repeat_del_rate` / `repeat_ins_rate` | per-base rates that replace `del_rate` / `ins_rate` inside tandem repeats of period 2-6 and >= 12 bp; homopolymer runs of 3+ are excluded | `del_rate` / `ins_rate` |
| `repeat_indel_scale` | `base` (default), or `run`: the rate is per repeat run, so it does not grow with length. `native_ont` sets `run` | `repeat_del_rate` or `repeat_ins_rate` |
| `repeat_hp_min` | integer >= 2: only homopolymer runs this long are excluded from the repeat rates. Excluded runs shorter than `homopolymer_min` take the flank `del_rate`. Unset: runs of 3+ are excluded. `native_ont` sets 5 | `homopolymer_del_rate`, and `repeat_del_rate` or `repeat_ins_rate` |

### Measured values behind the parameters

- **Whole-unit repeat slips:** real HG002 ONT at HiFi-confirmed reference-length STRs loses 1 unit in
  6.1-6.4 % of reads at period 2, 1.0-1.4 % at period 3 and 0.3-0.4 % at period 4-6 (#258), and
  gains a unit at dinucleotides about as often as it loses one (+1 7.6 % / -1 6.8 % vs HiFi
  1.1 / 1.2 %). Because a slipped read that takes another in-repeat error no longer counts as -1,
  the fitted `repeat_slip_2` sits about 10 % above the target share. Real ONT dinucleotide slips
  grow with length and level off near 20 units (`repeat_slip_units_max`); HiFi dinucleotide slips
  start near 8 units (`repeat_slip_units_free`). `repeat_slip_locus_sd` and `repeat_slip_bias_sd`
  hash the flanks with no RNG draw; `repeat_slip_multi` and `repeat_slip_geom` (> 0) take one extra
  draw per slip.
- **Homopolymers and indel/substitution lengths:** real HG002 Revio HiFi flank deletions grow from
  2.3 per 1e4 bases outside runs to 107 in runs of 8+, and 86 % of flank insertions extend a
  homopolymer. Real ONT drops a base of a (C)8 run in about a fifth of reads (#261); a per-base rate
  grows faster with run length than real data, so fit it to the run lengths that matter. Real HG002
  Revio HiFi flank deletions per 1e4 bases are 7.49 / 0.49 / 0.11 / 0.22 / 0.16 for 1 / 2 / 3 / 4 /
  5+ bp (11.6 % are 2+ bp); insertions are 6.89 / 0.47 / 0.13 / 0.08 / 0.10 (10 % are 2+ bp). Real
  HG002 ONT, HiFi and Illumina flank substitutions cluster within <= 3 bp in 44 % / 50 % / 21 % of
  gaps (`sub_len`).
- **In-repeat scattered indels:** real ONT reads tandem repeats at their true length with few
  scattered indels (#257). With per-base rates, simulated non-unit length errors grow 2-3x with
  period x units, while real HG002 ONT stays flat (0.026 -> 0.015), so `native_ont` sets
  `repeat_indel_scale = "run"`. Without `repeat_hp_min = 5`, 3-bp AAA / TTT runs inside AAAT-type
  period-4 motifs take the flank homopolymer rate, giving 9.0 % period-4 non-unit errors vs 2.7 % in
  real HG002 ONT. `repeat_del_rate`/`repeat_ins_rate` and `repeat_indel_scale` reuse the same draws
  so paired arms stay paired.
- **Per-read and regional error heterogeneity:** real HG002 Revio per-read indel counts near STRs
  have variance / mean 1.57 (vs 0.97 with fixed rates), and 0.5 % of reads carry 5+ events (vs
  0.01 %). Real HG002 ONT's worst-quality fifth of reads has indel variance / mean 5.9 vs 1.4-1.9
  for the rest (`read_rate_mix`), and flank mismatches are 24 % of errors in clean reads vs 52 % in
  the noisiest, with substitution variance / mean 7.1 vs 4.0 at weight 1 (`read_rate_weights`).
  Real ONT pass reads have mean Q >= 10 (<= 10 % error), while an uncapped lognormal tail makes
  reads unalignable (`read_rate_max`, whose `read_rate_weights` normalization uses the clipped
  moments). `region_rate_sd`, `read_rate_weights` and `read_rate_max` take no extra RNG draws.
- **Quality bins and context substitutions:** real HG002 `NovaSeq` PCR-free writes 4 binned
  qualities, with 89 % of flank mismatches on the 2.8 % of bases at Q11 (error 0.10 vs 1.4e-4 at
  Q37); mismatches rise 4x from the first to the last tenth of a read (`qual_ramp`), and Q11 shares
  are 4.4 % / 4.0 % inside period-3 / 4 repeats vs 2.8 % in flanks (unchanged at period 2;
  `qual_repeat_mult`). On real HG002 NovaSeq PCR-free reads, a short-read caller made false het
  calls at 7 STR loci with no HiFi variant, where 5-7 minor reads piled up on one strand at G/C-rich
  contexts (~Q11 vs Q25-37 at true hets), matching the known Illumina error after `GGC`
  (`context_sub_*`).

## Shipped external adapters

Verified with the exact bioconda builds in [`conda/external-tools.yml`](../conda/external-tools.yml).
Set the model or profile paths in the adapter's `params` (or a copy of `adapters/` passed with
`--adapters`).

| Adapter | Tool | Model / profile | Determinism (checked) | Notes |
|---|---|---|---|---|
| `pbsim3_clr` | PBSIM3 3.0.5, single pass | `ERRHMM-SEQUEL.model`, shipped by the package in `$CONDA_PREFIX/data/` (GPL-2.0, sha256 `a37433…297a`) | `exact`: two runs give identical bytes | qualities are all `!` (Phred 0; ERRHMM writes none); reads are clipped to the haplotype; no version flag; needs `gzip` on PATH |
| `pbsim3_ont` | PBSIM3 3.0.5 QSHMM, single pass | `QSHMM-ONT-HQ.model`, shipped by the package in `$CONDA_PREFIX/data/` (GPL-2.0, sha256 `8300ad…2c7f`) | `exact`: two runs give identical bytes | real Phred qualities; calibrated on HG002 R10.4.1 sup (length 18.2 ± 16.2 kb, difference ratio 90:4:6). Flank indels and repeat-length errors are near real, but substitutions are ~8x real: the model tops out at accuracy 0.99 (realized median ~0.978 vs real 0.993; `.planning/research/08-realism.md` §6). Reads are clipped to the haplotype; no version flag |
| `pbsim3_hifi` | PBSIM3 3.0.5 multi-pass (20 passes, calibrated on HG002 Revio) + ccs 6.4.0 (`post`) | same `ERRHMM-SEQUEL.model` | `exact`: PBSIM3 is seeded; ccs has no seed but two runs and `-j 1/2/4` gave identical bytes | HiFi FASTQ with real qualities and ccs's read quality as `rq:f:<rq>` (ccs writes BAM, `samtools fastq -T rq` converts it); origins via `maf_zmw` (ccs `S1/<zmw>/ccs` takes its subreads' MAF span); PBSIM3 needs `samtools` on PATH (it pipes multi-pass SAM to BAM itself); coverage counts templates, so ccs's `--min-rq 0.99` filter delivers less; ccs's version is not recorded |
| `reseq2` | ReSeq2 2.0.3 `illuminaPE` | a `.reseq` profile plus its `.ipf`, e.g. `Hs-Nova-TruSeq` from [schmeing/ReSeq-profiles](https://github.com/schmeing/ReSeq-profiles) | `sorted_exact`: -j 1, 4 and 8 differ in order only | `ipf` is required: without it ReSeq2 would write `<stats>.ipf` next to the profile, outside the job directory (#46) |
| `nanosim` | NanoSim | trained model | `none` (reseeds from the OS) | not run in CI; origins via `nanosim`: aligned and perfect reads take `[pos, pos + middle)` from their name (`middle` is the reference span; parsed right to left, so the record name may hold `_`; clamped to the haplotype), unaligned reads have no origin; chimeric reads (`--chimeric`) are an error |

**ReSeq2 realism, measured 2026-11-15** (HG002-NovaSeq-PCRfree profile, hg38 loci ± 2 kb; numbers are from the
benchmark cluster, not CI):

- *Unflagged PCR duplicates.* ReSeq2 draws a negative-binomial copy count per fragment site and writes the copies
  in a row: 15–19 % of fragments are in an exact-geometry family (8–10 % excess copies), none flagged. Real PCR-free
  WGS (CHM1/CHM13, ERR1341796) has 2.6 % duplicates, all flagged by markdup. Align with `bwa_mem_markdup` so callers
  see flagged duplicates as in a real BAM. `tools/bench.py --reads short-reseq` and prime3 do so from 2026-11-16; sets
  frozen before that (v1, v2, v3) use `bwa_mem`, and v3m is v3 with its ReSeq2 BAMs marked the same way. Coordinate
  markdup also flags distinct pure-repeat pairs that align to one position (sink-parked in-repeat reads); that happens
  in real BAMs too.
- *GC ramp near repeats.* ReSeq2's GC-bias model raises fragment-start density toward GC-rich repeat neighborhoods
  (1.25 × uniform at −200 bp at GC-rich loci vs 1.08 at −2 kb). Locus-crossing fragments run 3–6 % above the local
  density's prediction (real CHM1/CHM13 at the same loci: −2 %), a small pull toward shorter calls at GC-rich
  repeats. `--noBias` removes it but also every other GC effect and the duplicate families; a 10 kb flank does not
  change it. Not corrected; `native_basic` is the arm without GC bias.
- *Fragment-GC inflation at high GC* (measured 2026-11-17, #59). Against real HG002 (observed/expected fragments per
  0.05 GC bin), ReSeq2 gives 1.21–1.43 × at fragment GC 0.60–0.85, where real HG002 gives 1.16 falling to 0.85. Long
  GC-rich expansions (C9orf72, FMR1) come out about 10 % short in the raw sim, but correcting this curve did not fix
  that, so how much it contributes is not settled. Leaving `gc` unset turns off only `tralala-sim`'s thinning, not
  ReSeq2's own curve. Not corrected: the benchmark gate brackets it with four GC variants of a 1000 × cell instead.
- *Split GC-rich codon runs* (measured 2026-11-17, #129), on enclosing reads over the repeat at 13 GC-rich codon
  loci. A run that a read error splits short (< 0.8 × the shorter of the two most common run lengths) occurs 25.5
  times per 10 kb of tract in the sim, against 6.3 in real HG002 (NovaSeq, the profile's own sample) and 22.5 in
  real CHM1/CHM13 (HiSeq X). So the profile is about 4 × noisier than its sample, at the level of the older
  instrument. Not corrected; treat it as a stress test. A caller must not make a second allele from one split read.

The ReSeq profile is a statistical model trained by the ReSeq author on public sequencing data
(ENA PRJEB33197). Its repository has no license file, so `tralala-sim` never commits it; CI downloads
it at a pinned commit and checks its sha256.

**G13 (PBSIM3 passthrough)** passes in `make test-external`: for each haplotype, a direct PBSIM3
run with the recorded argv and seed gives exactly `tralala-sim`'s reads (sequence, quality, order).
Matching MucOneUp read for read is not a goal; see
[`fixtures/parity/README.md`](../fixtures/parity/README.md). **The argv contract (G14)** is
checked everywhere: `fixtures/argv/expected.json` holds every shipped command adapter's argv for one
fixed job (re-bless with `TRALALA_BLESS=1 make test`).

## Aligned BAM output

No simulator writes genome-aligned BAM files, so `tralala-sim` aligns, as MucOneUp does (bwa mem for
Illumina, minimap2 for long reads, then `samtools sort` and `samtools index`). A library names
the aligner per adapter, and the run needs a sample name for the read group:

```toml
[sample]
build = "hg38"
sex   = "XX"
name  = "sim01"                  # @RG SM

[[library]]
kind     = "wgs"
coverage = 30.0
adapters = ["reseq2", "pbsim3_clr"]
align    = { reseq2 = "bwa_mem", pbsim3_clr = "minimap2_hifi" }
```

This writes `reads/L0.reseq2.bam` and `reads/L0.pbsim3_clr.bam`, each with a `.bai`, read group
`ID:L{lib}.{adapter} SM:<name> PL:ILLUMINA|ONT|PACBIO`. Shipped aligners (`adapters/aligners/`):
`bwa_mem`, `bwa_mem_markdup` (bwa_mem plus `samtools fixmate -m | sort | markdup`: duplicates flagged 0x400,
no read removed, as a real short-read pipeline does), `minimap2_sr`, `minimap2_hifi`, `minimap2_ont`,
`minimap2_amplicon` (long-read PCR products: keeps read ends aligned past a repeat insertion); `fake_align` is
test-only. The minimap2 aligners run with `--secondary=no`, so a BAM holds primary and supplementary
records only, as pbmm2 and the real HG002 HiFi and ONT BAMs do (0 secondary records; minimap2's default
adds MAPQ-0 secondaries, e.g. every GOLGA8B paralog read again at GOLGA8A). A new
aligner is a TOML file (config-schema.md §3a).

- **Region mode (default).** All reads come from the locus ± `flank_bp`, so `tralala-sim` aligns
  against the locus ± `align_pad_bp` (default `flank_bp + 10000`), extracted from the run's
  reference FASTA and indexed per job (bwa: under a second; minimap2: in memory). The SAM is then
  lifted to genome coordinates with the genome's full `@SQ` header, so the BAM opens against the
  normal genome FASTA in IGV, TRGT or ExpansionHunter. No genome index is loaded.
- **Genome mode** (`[reference.<build>] align = "genome"`) aligns against the whole genome's
  prebuilt index: bwa's `.bwt` etc. next to the FASTA, or a minimap2 `.mmi` built with the
  aligner's preset (declared as `mmi = ...` or found as `<fasta>.<preset>.mmi` / `<fasta>.mmi`; its
  header is checked). A missing index is an error that prints the build command; `tralala-sim` never
  indexes a whole genome. Use it when off-target mismapping matters (paralogs such as NOTCH2NLC,
  GOLGA8A): region mode cannot place a read outside the region.

  **Short-flank amplicons can mismap.** The DM2_CNBP `emqn_nijmegen_lr_pcr` product keeps only 25 bp
  and 36 bp of genome past the repeat, primers included: too little to anchor a multi-kb CCTG read.
  With 500 to 2000 CCTG units, every expanded-allele read lands on a CCAG tract at hg38
  chr17:81808408 (`GCCAGCCAGCCAGCCC`, one base per unit off CCTG) with MAPQ 0 to 5, under all three
  long-read presets (`minimap2_amplicon`, `minimap2_ont`, `minimap2_hifi`). The normal allele maps to
  chr3 at MAPQ 60, so a caller that reads only the locus sees a homozygous normal genotype. This is
  an aligner limit: real reads would mismap the same way. Use region mode to test the caller apart
  from the aligner.
- **Determinism.** BAM and `.bai` bytes are identical across reruns, thread counts and output
  directories: `tralala-sim` drops the aligner's `@PG` lines (argv with paths and `-t`), samtools
  runs with `--no-PG`, bwa with a fixed `-K`. Provenance has every step's argv and tool versions
  under `reads[].alignment`.

## Threads

`[run] threads` runs one adapter's haplotype jobs on up to `threads` workers at once, merged in job
order, so output bytes never change. Each job's `{threads}` is `threads / workers` (at least 1);
an adapter whose `[seed] thread_sensitive = true` always gets 1. Libraries, adapters and the
alignment stage still run one after another.

## Running the external tests

The real-tool tests in `crates/tralala/tests/external_tools.rs` are `#[ignore]`d, so `make test`
never needs the tools. `make test-external` runs only them; there a missing tool, model or profile
is a **failure**, not a skip. CI runs them in the `external` job.

```sh
micromamba create -f conda/external-tools.yml && micromamba activate tralala-external
export TRALALA_PBSIM3_MODEL=$CONDA_PREFIX/data/ERRHMM-SEQUEL.model
export TRALALA_PBSIM3_ONT_MODEL=$CONDA_PREFIX/data/QSHMM-ONT-HQ.model
export TRALALA_RESEQ2_PROFILE=/path/Hs-Nova-TruSeq.reseq TRALALA_RESEQ2_IPF=/path/Hs-Nova-TruSeq.reseq.ipf
make test-external
```

Each test runs the toy fixture through `tralala-sim simulate` and checks that every read has one
manifest row, that its origin lies on its haplotype and matches the read on the recorded strand,
and that a second run gives the same bytes (HiFi: with `-j 3`; ReSeq2: with `-j 4`, since
`tralala-sim` sorts ReSeq2 reads by name). The HiFi test also requires real qualities with mean
Phred ≥ 20.

`tests/align_tools.rs` runs HD_HTT (copy 1 at 45 CAG) on `fixtures/htt/`, 40 kb of GRCh38 chr4
around HTT, with `native_basic` reads aligned by `bwa_mem` (paired 150 bp) and `minimap2_hifi`
(single-end 1.5 kb). It checks `samtools quickcheck`/`idxstats`, the read group, that every read
is in the BAM, that reads from a flank start at the reference position `truth.json` maps them to
(±5 bp), that reads spanning the repeat carry the +78 bp insertion (45 − 19 CAG), and that a
rerun with `-t 4` into another directory is byte-identical. Needs `bwa`, `minimap2` and `samtools`.

`tests/callers.rs` runs ExpansionHunter on a simulated SCA7 BAM with the emitted catalog and
requires the truth `REPCN`; see [outputs.md](outputs.md). Needs `ExpansionHunter`, `bwa` and `samtools`.

Full specification: [`.planning/design/config-schema.md`](../.planning/design/config-schema.md) §3 and
[`.planning/design/architecture.md`](../.planning/design/architecture.md) §5.
