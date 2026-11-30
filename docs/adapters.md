# Read-simulator adapters

tralala builds the haplotypes and owns ploidy, coverage split, seeds and truth. A read simulator
only ever sees **one haploid FASTA** per call; tralala renames the reads and records where each one
came from.

- **`native_basic`:** built in. Uniform fragments, paired or single-end, substitution errors, fixed
  Phred qualities. Needs no external tool, so it drives the smoke test, CI and golden files.
  With a coverage, the depth equals the coverage like a window cut from a chromosome (#219; before,
  starts were confined to where the fragment fits, giving about L/(L-f) x inside, and a read count
  from the mean read length missed long-read depth by -30 to +45 % near one and two read lengths).
  The job spends a budget of coverage x L read bases: a fragment starts uniformly over the whole
  haplotype and one running off its end is dropped but still spent, so the interior gets the
  coverage and the ends thin; a single-end read on a haplotype shorter than two reads is clipped
  to it instead (charged f x L / (L + f - 1)), and a template no longer than the read is read
  whole. A clipped read is not a whole molecule (no fold-back at the cut). With `reads`, exactly
  that many reads come out, starts over the fit positions.
  Optional params (all default off, so older configs give the same reads): `ins_rate` / `del_rate`
  (per-base indels), `fragment_shape` (`normal`, the default, or `lognormal`: paired template lengths right-skewed with the same `fragment_mean` / `fragment_sd`, as real Illumina libraries; `adapters/native_illumina_pcrfree.toml` fits the HG002 NovaSeq PCR-free profile), `read_len_sd` (single-end read lengths normal around `read_len`; a read never extends past its haplotype window, so on windows shorter than `read_len` every read is the whole window, starting and ending at its edges, and the run prints a `tralala: note:` naming the shortest window: set `flank_bp`, or pad `background` intervals, past the read length), `gc_run_stall` (per-bp stop probability of a single-end read inside G/C runs >= `gc_run_bp` bp; ONT pore stalls), `gc_run_ins` (extra per-base insertion probability inside such G/C runs, single-end reads only: degraded ONT basecalls in long `GGGGCC` tracts), `gc_run_derail` (per-base probability, on the same run bases as `gc_run_ins`, that the basecall derails and the rest of the read becomes uniform random sequence, single-end reads only: real degraded ONT tails after a long `GGGGCC` tract are junk, not motif-like), `gc_run_ins_after` (bases into each such run before `gc_run_ins` and `gc_run_derail` start, default 0: degradation deep inside long tracts while short runs and flank anchors stay clean; needs `gc_run_ins` or `gc_run_derail`), `gc_run_read_frac` (share of reads, in (0, 1], that `gc_run_ins` and `gc_run_derail` act on, default 1: one draw per read, the rest stay clean, as real ONT reads through an expanded tract either degrade or read cleanly; needs `gc_run_ins` or `gc_run_derail`), `gc_run_bp` (shortest such run, default 12; needs `gc_run_stall`, `gc_run_ins` or `gc_run_derail`), `repeat_slip_2` / `repeat_slip_3` / `repeat_slip_4plus` (per-read probability that an exact tandem repeat run of period 2 / 3 / 4-6, >= 12 bp, loses one whole unit, counted at its primitive period; one draw per run; real HG002 ONT at HiFi-confirmed reference-length STRs is -1 unit in 6.1-6.4 % of reads at period 2, 1.0-1.4 % at period 3 and 0.3-0.4 % at period 4-6, #258; a slipped read that also takes another in-repeat error no longer counts as -1, so the fitted `repeat_slip_2` sits about 10 % above the target share) and `repeat_gain_2` / `repeat_gain_3` / `repeat_gain_4plus` (per-read probability that such a run gains one whole unit, repeated at its end; the same draw as the slip, so loss + gain <= 1 per period and unset gains keep the old output: real HG002 ONT gains a unit at dinucleotides about as often as it loses one, +1 7.6 % / -1 6.8 % of reads vs HiFi 1.1 / 1.2 %), `repeat_slip_scale` (`run`, the default: the slip and gain values are per run; `unit`: per unit, so a run of n units changes with 1 - (1 - r)^n; real ONT dinucleotide slips grow with length), `repeat_slip_multi` (share of slip events that move two units instead of one, runs of >= 3 units; one extra draw per slip), `repeat_slip_geom` (in [0, 1), mutually exclusive with `repeat_slip_multi > 0`: geometric continuation probability so a slip moves `1 + Geom(1 - g)` whole units, capped at `units - 1` for losses and 12 units for gains; one extra draw per slip, no draw at 0), `repeat_slip_locus_sd` (lognormal sd of a per-locus multiplier on the slip and gain rates, mean 1, fixed by a hash of 8 bp of flank on each side, not the run, so every read and both alleles of a locus share it whatever their length; no draw), `repeat_slip_bias_sd` (finite >= 0: log-odds sd of a per-locus directional loss vs gain bias keyed by a flank hash while preserving `loss + gain`; no draw; > 0 needs a period with both `repeat_slip_*` and `repeat_gain_*` > 0, the only runs it can tilt) and `repeat_slip_units_max` (integer >= 1, `unit` scale only: a run counts at most this many units, so its change share levels off; real HG002 ONT dinucleotide +-1 shares stop growing near 20 units) and `repeat_slip_units_free` (integer >= 1, `unit` scale only: a run's first this many units never slip, so the change share starts at that length; real HG002 HiFi dinucleotide slips start near 8 units), `repeat_slip_read_weight` (`rate,size` each in [0, 3], default `0,0`, needs `read_rate_sd` or `read_rate_mix` and a slip/gain rate; when `size > 0`, also needs `repeat_slip_geom` in `(0, 0.85]` or `repeat_slip_multi` in `(0, 0.95]`: scales per-read slip/gain rates by `m^rate` and `repeat_slip_geom` / `repeat_slip_multi` by `m^size`, capped at `0.85` / `0.95`, so noisy reads carry more and larger multi-unit slips while clean reads stay clean); each needs a slip or gain rate and `homopolymer_del_rate` (per-base deletion probability inside homopolymer runs of at least `homopolymer_min` bases, default 5, taking precedence over the other rates there; one value, or comma-separated values, one per run length from `homopolymer_min` with the last for all longer runs, e.g. `homopolymer_min = "2"`, `homopolymer_del_rate = "0.0008,0.0015,0.0027"` for runs of 2, 3 and 4+: real HG002 Revio HiFi flank deletions grow from 2.3 per 1e4 bases outside runs to 107 in runs of 8+; `homopolymer_ins_rate` adds a copy of a base with these per-base probabilities by the length of the run it sits in, from 1 (comma-separated, the last for all longer runs; outside tandem repeats with their own rates; no draw when unset): 86 % of real HiFi flank insertions extend a homopolymer; same draws; needs `del_rate`: real ONT drops a base of a (C)8 run in about a fifth of reads, #261; a per-base rate makes the per-read chance grow with run length, real data is flatter, so fit it to the run lengths that matter), `del_len` (comma-separated probabilities, summing to 1 within 1e-6, of deletion length 1, 2, 3, ... bp for every deletion the flank, repeat and homopolymer rates start, removing that many consecutive bases, clipped at the read end; one extra draw per deletion, none when unset, so every deletion is then 1 bp; needs `del_rate`: real HG002 Revio HiFi flank deletions per 1e4 bases are 7.49 / 0.49 / 0.11 / 0.22 / 0.16 for 1 / 2 / 3 / 4 / 5+ bp, so 11.6 % are 2+ bp), `ins_len` (the same for insertion length, random bases for `ins_rate` / `repeat_ins_rate`, copies of the base for `homopolymer_ins_rate`; needs `ins_rate` or `homopolymer_ins_rate`: real HiFi flank insertions are 6.89 / 0.47 / 0.13 / 0.08 / 0.10 per 1e4 bases, 10 % of them 2+ bp), `sub_len` (comma-separated probabilities summing to 1 of substitution burst length 1, 2, 3, ... consecutive substituted bases per substitution event; one extra draw per substitution event, none when unset; a multi-base burst consumes the following bases from the read iterator, skipping their individual del/ins/hp draws, with any `hp_ins` on the initiating base landing after the burst; needs `error_rate` or `qual_bins`: real HG002 ONT, HiFi and Illumina flank substitutions cluster within <= 3 bp in 44 % / 50 % / 21 % of gaps) and `repeat_del_rate` / `repeat_ins_rate` (per-base deletion / insertion probability inside tandem repeats of period 2-6 and >= 12 bp, homopolymer runs of 3+ excluded, instead of `del_rate` / `ins_rate`; same draws, so arms that differ only here stay paired; needs `del_rate` / `ins_rate`: real ONT reads read such repeats at their true length with few scattered indels, #257), `repeat_indel_scale` (`base`, the default: `repeat_del_rate` / `repeat_ins_rate` are per base; `run`: per repeat run, divided by the run's length in bp across its bases, so a run's chance of a scattered indel no longer grows with period x units; same draws; needs `repeat_del_rate` or `repeat_ins_rate`: with per-base rates simulated non-unit length errors grow 2-3x with period x units while real HG002 ONT stays flat, 0.026 -> 0.015; no shipped adapter sets it) and `repeat_hp_min` (integer >= 2: inside tandem repeats, only homopolymer runs of at least this many bases are excluded from the repeat rates and take `homopolymer_del_rate`, shorter runs keep `repeat_del_rate`; default: runs of 3+ are excluded; with `repeat_hp_min` below `homopolymer_min`, runs of a length in between are excluded but get no homopolymer rate, so they take the flank `del_rate`, as runs of 3+ below `homopolymer_min` do when unset; needs `homopolymer_del_rate` and `repeat_del_rate` or `repeat_ins_rate`: the 3-bp AAA / TTT runs inside AAAT-type period-4 motifs otherwise take the flank homopolymer rate, giving simulated period-4 non-unit length errors 9.0 % vs 2.7 % in real HG002 ONT; no shipped adapter sets it), `read_rate_mix` (`frac:mult`: with probability `frac` in (0, 1) a read's rate multiplier is also times `mult` in (1, 100]; one extra draw per read when set; real HG002 ONT's worst-quality fifth of reads carries indel var/mean 5.9 while the rest is 1.4-1.9, a small low-accuracy read fraction a single lognormal cannot give), `region_rate_sd` (in [0, 2], default 0: lognormal sd of a mean-1 strand-symmetric regional multiplier anchored on canonical 12-mers (~512 bp blocks, skipping period 1-2 repeats) applied to flank substitution, indel, homopolymer and `qual_bins` lower-bin rates so overlapping reads on both strands share genomic context error hotspots; no draw), `read_rate_sd` (lognormal sd, in [0, 3], of a per-read multiplier of mean 1 on every error, indel, in-repeat, homopolymer and `qual_bins` lower-bin rate; one draw per read, none when unset or 0: real HG002 Revio reads differ in accuracy, so per-read indel counts near STRs are overdispersed, variance / mean 1.57 against 0.97 with fixed rates, and 0.5 % of reads carry 5+ events against 0.01 %), `read_rate_weights` (`sub,indel,hp`, each in [0, 3], default `1,1,1`: substitutions, flank / in-repeat indels and homopolymer indels follow the per-read multiplier m as m^w times E[m] / E[m^w], so each type keeps its mean rate while its spread across reads grows (w > 1) or shrinks (w < 1); weight 1 is the plain multiplier, so `1,1,1` gives the same output as leaving it unset; no extra draw; needs `read_rate_sd` or `read_rate_mix`: real HG002 ONT flank mismatches are 24 % of the errors in clean reads and 52 % in the noisiest, with substitution variance / mean 7.1 per locus against 4.0 at weight 1; keep weights small, since with a wide `read_rate_sd` E[m^w] is set by a few extreme reads, and at 2.6 almost every substitution lands in them), `read_rate_max` (> 0, finite: the per-read multiplier, after `read_rate_mix`, is clipped at this value before the weights, so no read is noisier than the rates times it; no draw; unset clips nothing; needs `read_rate_sd` or `read_rate_mix`; the `read_rate_weights` normalisation uses the moments of the clipped law, so every weight keeps the capped w = 1 mean; with `read_rate_max`, `error_rate` and the other rates are the pre-clip means, so a read's mean rate is E[min(m, max)] times them, a little below the parameter: real ONT pass reads have mean Q >= 10, about <= 10 % error, while an uncapped lognormal tail makes reads too noisy to align, which then drop out of the measured indel tail), `end_junk` (probability of a soft-clippable random end of `end_junk_pct` of the read), `end_junk_pct` (inclusive integer percent range `min-max`, 1 <= min <= max <= 100, drawn uniformly; default `10-25`; needs `end_junk`), `foldback` (probability that a single-end read continues as the reverse complement of its own last `foldback_pct`, an ONT fold-back), `foldback_pct` (inclusive percent range of the returning end, as `end_junk_pct`; default `50-100`; needs `foldback`), `fold_error` (extra substitution rate on a fold-back's returning part: a degraded turn and return), `junk_gc` (G/C share of `end_junk` bases; GC-rich junk after GC-rich repeats), `duplicate_rate` (probability, repeated, that a molecule is read once more with its own sequencing errors: PCR duplicates at the same outer coordinates for `bwa_mem_markdup` to flag; the read count stays the same, so about this share of reads are duplicates; haploid jobs only; `adapters/native_illumina_capture.toml` uses 0.16, the median of real exomes), `duplicate_clip` (probability that a duplicate copy starts one read with `duplicate_clip_bp` random bases that aligners soft-clip: same molecule, moved mapped outer end; a stress for molecule keys on mapped ends), `duplicate_clip_bp` (inclusive base range `min-max`, min >= 1, clipped to the read length; default `5-15`; needs `duplicate_clip`), `qual_bins` (comma-separated `phred:share:error` bins, Phred 2-60, shares summing to 1: each base draws a bin, is substituted with its probability and written with its quality; replaces `qual` and `error_rate`, which must then be unset; with `qual_bins_scale = "true"` (default `"false"`, needs `qual_bins` and `read_rate_sd`, `read_rate_mix` or `region_rate_sd`), lower-bin shares scale with `read_rate_*` and `region_rate_sd` with monotone error overflow when total lower share exceeds 1; `sub_len` creates same-quality substitution bursts; two draws per base when unburst: real HG002 `NovaSeq` PCR-free writes 4 binned qualities and 89 % of its flank mismatches sit on the 2.8 % of bases at Q11, error 0.10, against 1.4e-4 at Q37) and `qual_ramp` (in [0, 2), needs `qual_bins`: the shares of every bin after the first scale by `1 + ramp (x - 0.5)` at read fraction x, the first bin taking the rest; real mismatches rise 4x from the first to the last tenth of a read) and `qual_repeat_mult` (three values in [1, 4] for periods 2, 3 and 4-6, needs `qual_bins`: the same lower-bin shares times this on bases inside exact tandem runs of >= 12 bp, by the shortest period covering the base; real `NovaSeq` Q11 is 4.4 % / 4.0 % inside period-3 / 4 repeats vs 2.8 % in flanks and unchanged at period 2), `context_sub_motif` / `context_sub_rate` / `context_sub_qual` (strand-specific context substitution: the base right after each occurrence of `context_sub_motif`, 1-6 bases of A/C/G/T such as `GGC`, in the read as sequenced is substituted with probability `context_sub_rate` in [0, 1] and written with Phred `context_sub_qual`, 2-60, default 11; applied after the other errors, on the finished read; motifs match in read orientation, so forward and reverse reads over one genomic position see different contexts and the errors pile up on one strand; motif and rate need each other, the quality needs the rate; an unset or 0 rate draws nothing: on real HG002 NovaSeq PCR-free reads a short-read caller made false het calls at 7 STR loci with no HiFi variant, where the minor base had 5-7 reads almost all on one strand, e.g. 0 forward / 7 reverse, at G/C-rich contexts with ~Q11 qualities against Q25-37 at true het bases, the known Illumina error after `GGC`; no shipped adapter sets it) and `tags`
  (SAM tags on every read, e.g. `rq:f:0.999` for HiFi tools). The shape defaults (`gc_run_bp` 12, `end_junk_pct` 10-25,
  `foldback_pct` 50-100, `duplicate_clip_bp` 5-15) are the values the features shipped with (#164, #165, #188, #220):
  chosen, not fitted to real reads; a fit would set them per adapter. A malformed range or one without its feature is an error. With a WGS library's `stutter` they make
  a calibratable native HiFi model (#65): `adapters/native_hifi.toml` with a WGS library
  `stutter = { per_unit = 0.002, expand_fraction = 0.65 }` matched HG002 Revio spanning-read length errors at the pack
  loci (docs/benchmark.md) where PBSIM3 + ccs cannot. Since 2026-11-29 the adapter carries its own per-unit slips
  (`repeat_slip_units_free = 7`, fitted on HG002 Revio at phase-clean GIAB Tier1 hom-ref repeats, also outside packs), so a wgs
  library over it sets no `stutter`. `adapters/native_ont.toml` with
  `stutter = { per_unit = 0.002, expand_fraction = 0.6 }` does the same for HG002 ONT R10.4.1 sup reads,
  where PBSIM3 ONT reads repeats 1-2 bp short too often. `adapters/native_ont_panel.toml` with a wgs library's
  `adaptive` block models R10.4.1 adaptive-sampling panel reads (docs/benchmark-long.md).
- **Command adapters:** one TOML file per simulator under `adapters/` (ReSeq2, PBSIM3, ...).
  The file declares the argv template, the outputs to collect, how read origins are recovered and
  the tool's determinism class (`exact`, `sorted_exact`, `none`). Adding a simulator means adding a
  file, not Rust code. Outputs may be gzipped (`.fq.gz`, `.maf.gz`); tralala decompresses them.
- **Reads or coverage:** if a tool accepts only one of the two (PBSIM3 takes depth only), set
  `read_len_param` to the `params` key holding its mean read length. tralala then converts
  `reads = ceil(coverage × hap_len / bases)` or `coverage = reads × bases / hap_len`, with
  `bases` = read length (single-end) or twice it (paired, one read = one pair), and records
  requested and passed values in `provenance.json` (`reads[].conversions`). Without it, such a job
  stops with an error.
- **Zero-read jobs:** a job asking for exactly 0 reads or coverage 0 yields no reads and does not
  run the tool (its provenance `argv` is empty; a paired adapter gets an empty R2). An adapter that
  sets `skip_rounded_zero = true` (requires `read_len_param`) also skips a coverage job whose
  `round(coverage × hap_len / bases)` is 0, rounded to nearest as ReSeq2 rounds. Only `reseq2.toml`
  sets it: small stutter variant jobs make ReSeq2 compute 0 read pairs and die (SIGFPE). It declares
  `read_len = "151"` (NovaSeq); a profile with shorter reads only skips a few more near-zero jobs,
  one with longer reads can still hit ReSeq2's 0 (a hard error). Other adapters run every job with a
  non-zero quantity (PBSIM3 at a small depth still emits a read). A tool failure is still an error.
- **Multi-record templates (`[template]`, for `cas9`):** `cas9` libraries send all molecules of a
  haplotype (and all genome-wide off-target molecules) as one multi-record FASTA (`>t0`, `>t1`, ...)
  per job. Command adapters declare `[template]` (`args`, optional `post`, `reads`, `truth`; PBSIM3
  uses `--strategy templ --template {input}`) with `origin.kind` in `maf`, `maf_zmw` or `sam` so
  tralala maps every read back to its template record `t<i>`. An adapter without template mapping is
  a hard error for `cas9`.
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
- **Header comments:** tralala renames reads but keeps SAM-tag tokens (`XX:T:value`) from a
  FASTQ header comment, tab-separated after the new name; other comment text is dropped. This
  carries ccs's `rq` (read quality) from `pbsim3_hifi`: TRGT and other PacBio tools drop HiFi
  reads without it. `minimap2_hifi` runs with `-y`, which copies the tags into every alignment
  record, as pbmm2 does for ccs BAMs; the other aligners ignore comments.
- **Version probe:** `version_cmd`'s first output line goes into provenance. A probe that fails is
  an error; a tool with no version flag declares `version_cmd = []` and is recorded as "unknown".

## Shipped external adapters

Verified with the exact bioconda builds in [`conda/external-tools.yml`](../conda/external-tools.yml).
Set the model or profile paths in the adapter's `params` (or a copy of `adapters/` passed with
`--adapters`).

| Adapter | Tool | Model / profile | Determinism (checked) | Notes |
|---|---|---|---|---|
| `pbsim3_clr` | PBSIM3 3.0.5, single pass | `ERRHMM-SEQUEL.model`, shipped by the package in `$CONDA_PREFIX/data/` (GPL-2.0, sha256 `a37433…297a`) | `exact`: two runs give identical bytes | qualities are all `!` (Phred 0; ERRHMM writes none); reads are clipped to the haplotype; no version flag; needs `gzip` on PATH |
| `pbsim3_ont` | PBSIM3 3.0.5 QSHMM, single pass | `QSHMM-ONT-HQ.model`, shipped by the package in `$CONDA_PREFIX/data/` (GPL-2.0, sha256 `8300ad…2c7f`) | `exact`: two runs give identical bytes | real Phred qualities; calibrated on HG002 R10.4.1 sup: length 18.2 ± 16.2 kb, accuracy 0.99 (the model's ceiling, realised median ~0.978 vs real 0.993) and difference ratio 90:4:6, so flank indels and repeat-length errors are near real but substitutions are ~8x real (`.planning/research/08-realism.md` §6); reads are clipped to the haplotype; no version flag |
| `pbsim3_hifi` | PBSIM3 3.0.5 multi-pass (20 passes, calibrated on HG002 Revio) + ccs 6.4.0 (`post`) | same `ERRHMM-SEQUEL.model` | `exact`: PBSIM3 is seeded; ccs has no seed but two runs and `-j 1/2/4` gave identical bytes | HiFi FASTQ with real qualities and ccs's read quality as `rq:f:<rq>` (ccs writes BAM, `samtools fastq -T rq` converts it); origins via `maf_zmw` (ccs `S1/<zmw>/ccs` takes its subreads' MAF span); PBSIM3 needs `samtools` on PATH (it pipes multi-pass SAM to BAM itself); coverage counts templates, so ccs's `--min-rq 0.99` filter delivers less; ccs's version is not recorded |
| `reseq2` | ReSeq2 2.0.3 `illuminaPE` | a `.reseq` profile plus its `.ipf`, e.g. `Hs-Nova-TruSeq` from [schmeing/ReSeq-profiles](https://github.com/schmeing/ReSeq-profiles) | `sorted_exact`: -j 1, 4 and 8 differ in order only | `ipf` is required: without it ReSeq2 would write `<stats>.ipf` next to the profile, outside the job directory (#46) |
| `nanosim` | NanoSim | trained model | `none` (reseeds from the OS) | not run in CI; origins via `nanosim`: aligned and perfect reads take `[pos, pos + middle)` from their name (`middle` is the reference span; parsed right to left, so the record name may hold `_`; clamped to the haplotype), unaligned reads have no origin; chimeric reads (`--chimeric`) are an error |

**ReSeq2 realism, measured 2026-11-15** (HG002-NovaSeq-PCRfree profile, hg38 loci ± 2 kb; numbers are from the
benchmark cluster, not CI):

- *Unflagged PCR duplicates.* ReSeq2 draws a negative-binomial copy count per fragment site and writes the copies
  in a row: 15–19 % of fragments are in an exact-geometry family (8–10 % excess copies), none flagged. Real PCR-free
  WGS (CHM1/CHM13, ERR1341796) has 2.6 % duplicates, all flagged by markdup. Align with `bwa_mem_markdup` so callers
  see flagged duplicates as in a real BAM. `tools/bench.py --reads short-reseq` and prime3 do so from 2026-11-16; sets
  frozen before that (v1, v2, v3) use `bwa_mem`, and v3m is v3 with its ReSeq2 BAMs marked the same way. Coordinate markdup also flags distinct pure-repeat pairs that align to one
  position (sink-parked in-repeat reads); that happens in real BAMs too.
- *GC ramp near repeats.* ReSeq2's GC-bias model raises fragment-start density toward GC-rich repeat neighbourhoods
  (1.25 × uniform at −200 bp at GC-rich loci vs 1.08 at −2 kb). Locus-crossing fragments run 3–6 % above the local
  density's prediction (real CHM1/CHM13 at the same loci: −2 %), a small pull toward shorter calls at GC-rich
  repeats. `--noBias` removes it but also every other GC effect and the duplicate families; a 10 kb flank does not
  change it. Not corrected; `native_basic` is the arm without GC bias.
- *Fragment-GC inflation at high GC* (measured 2026-11-17, #59). Against real HG002 (observed/expected fragments per
  0.05 GC bin), ReSeq2 gives 1.21–1.43 × at fragment GC 0.60–0.85, where real HG002 gives 1.16 falling to 0.85. Long
  GC-rich expansions (C9orf72, FMR1) come out about 10 % short in the raw sim, but correcting this curve did not fix
  that, so how much it contributes is not settled. Leaving `gc` unset turns off only tralala's thinning, not ReSeq2's
  own curve. Not corrected: the benchmark gate brackets it with four GC variants of a 1000 × cell instead.
- *Split GC-rich codon runs* (measured 2026-11-17, #129), on enclosing reads over the repeat at 13 GC-rich codon
  loci. A run that a read error splits short (< 0.8 × the shorter of the two most common run lengths) occurs 25.5
  times per 10 kb of tract in the sim, against 6.3 in real HG002 (NovaSeq, the profile's own sample) and 22.5 in
  real CHM1/CHM13 (HiSeq X). So the profile is about 4 × noisier than its sample, at the level of the older
  instrument. Not corrected; treat it as stress. Callers must not let one split read make a second allele.

The ReSeq profile is a statistical model trained by the ReSeq author on public sequencing data
(ENA PRJEB33197). Its repository has no licence file, so tralala never commits it; CI downloads it
at a pinned commit and checks its sha256.

**G13 (PBSIM3 passthrough)** passes in `make test-external`: for each haplotype, a direct PBSIM3
run with the recorded argv and seed gives exactly tralala's reads (sequence, quality, order).
Read-level parity with MucOneUp is a non-goal by design; see
[`fixtures/parity/README.md`](../fixtures/parity/README.md). **The argv contract (G14)** is
checked everywhere: `fixtures/argv/expected.json` holds every shipped command adapter's argv for one
fixed job (re-bless with `TRALALA_BLESS=1 make test`).

## Aligned BAM output

No simulator writes genome-aligned BAM files, so tralala aligns, as MucOneUp does (bwa mem for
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

- **Region mode (default).** All reads come from the locus ± `flank_bp`, so tralala aligns
  against the locus ± `align_pad_bp` (default `flank_bp + 10000`), extracted from the run's
  reference FASTA and indexed per job (bwa: under a second; minimap2: in memory). The SAM is then
  lifted to genome coordinates with the genome's full `@SQ` header, so the BAM opens against the
  normal genome FASTA in IGV, TRGT or ExpansionHunter. No genome index is loaded.
- **Genome mode** (`[reference.<build>] align = "genome"`) aligns against the whole genome's
  prebuilt index: bwa's `.bwt` etc. next to the FASTA, or a minimap2 `.mmi` built with the
  aligner's preset (declared as `mmi = ...` or found as `<fasta>.<preset>.mmi` / `<fasta>.mmi`; its
  header is checked). A missing index is an error that prints the build command; tralala never
  indexes a whole genome. Use it when off-target mismapping matters (paralogs such as NOTCH2NLC,
  GOLGA8A): region mode cannot place a read outside the region. Genome mode also exposes a limit of
  short-flank amplicons. The DM2_CNBP `emqn_nijmegen_lr_pcr` product keeps 25 bp and 36 bp of genome
  past the repeat, primers included, which gives too few minimizers to anchor a multi-kb CCTG read.
  With 500 to 2000 CCTG units, every expanded-allele read lands on a CCAG tract at hg38
  chr17:81808408 (`GCCAGCCAGCCAGCCC`, one base per unit off CCTG) with MAPQ 0 to 5. This happens under
  `minimap2_amplicon`, `minimap2_ont` and `minimap2_hifi` alike, while the normal allele maps to chr3
  at MAPQ 60. A caller that reads only the locus then sees a homozygous normal genotype. The reads
  are true amplicon sequence, so a real run aligned to the whole genome would mismap the same way:
  this is an aligner limit, not a simulator artefact. Use region mode to measure the caller apart
  from the aligner.
- **Determinism.** BAM and `.bai` bytes are identical across reruns, thread counts and output
  directories: tralala drops the aligner's `@PG` lines (argv with paths and `-t`), samtools runs
  with `--no-PG`, bwa with a fixed `-K`. Provenance has every step's argv and tool versions under
  `reads[].alignment`.

## Threads

`[run] threads` runs one adapter's haplotype jobs on up to `threads` workers at once, merged in job
order, so output bytes never change. Each job's `{threads}` is `threads / workers` (at least 1);
an adapter whose `[seed] thread_sensitive = true` always gets 1. Libraries, adapters and the
alignment stage still run one after another (ponytail).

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

Each test runs the toy fixture through `tralala simulate` and checks that every read has one
manifest row, that its origin lies on its haplotype and matches the read on the recorded strand,
and that a second run (ReSeq2: with `-j 4`, HiFi: with `-j 3`) is byte-identical. The HiFi test
also requires real qualities with mean Phred ≥ 20.

`tests/align_tools.rs` runs HD_HTT (copy 1 at 45 CAG) on `fixtures/htt/`, 40 kb of GRCh38 chr4
around HTT, with `native_basic` reads aligned by `bwa_mem` (paired 150 bp) and `minimap2_hifi`
(single-end 1.5 kb). It checks `samtools quickcheck`/`idxstats`, the read group, that every read
is in the BAM, that reads from a flank start at the reference position `truth.json` maps them to
(±5 bp), that reads spanning the repeat carry the +78 bp insertion (45 − 19 CAG), and that a
rerun with `-t 4` into another directory is byte-identical. Needs `bwa`, `minimap2` and `samtools`.

`tests/callers.rs` runs ExpansionHunter on a simulated SCA7 BAM with the emitted catalogue and
requires the truth `REPCN`; see [outputs.md](outputs.md). Needs `ExpansionHunter`, `bwa` and `samtools`.

Full specification: [`.planning/design/config-schema.md`](../.planning/design/config-schema.md) §3 and
[`.planning/design/architecture.md`](../.planning/design/architecture.md) §5.
