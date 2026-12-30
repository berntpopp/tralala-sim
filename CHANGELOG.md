# Changelog

All notable changes to this project are documented here. Generated with git-cliff (`cliff.toml`).

## [Unreleased]

## [0.9.1] - 2026-12-30

### Maintenance & Security
- Update Rust lockfile minor/patch dependencies (`flate2 1.2.0`, `thiserror 2.0.27`, `crc32fast 1.5.6`, `hashbrown 0.17.2`, `indexmap 2.15.0`, `zerocopy 0.8.66`; 200-stream RNG digests byte-identical) and GitHub Actions `dtolnay/rust-toolchain` pin.
- Enable GitHub Dependabot vulnerability alerts, automated security updates, secret scanning, and push protection.

## [0.9.0] - 2026-12-30

### Features
- **pedigree (`[pedigree]`):** deterministic multi-member pedigree generator (`pedigree.rs`, `meiosis.rs`, `run/pedigree.rs`) emitting `pedigree_truth.tsv` and per-member directories with IBD flank SNP transmission, distinct per-member read seeds, in-place `SegVal` mutation preserving `FMR1` `AGG` interruptions, post-meiotic full-mutation methylation reprogramming, and `chrX`/`chrY`/autosomal null-allele support (100% SHA-256 bit-identical when `[pedigree]` is omitted).
- **somatic (`sim#88`):** opt-in right-skewed EMG somatic repeat instability (`skew`, `interruption_attenuation`) with data-driven interruption counting across Markov chains, sibling repeat segments, and adjacent linkers (zero extra RNG draws and 100% SHA-256 bit-identical when omitted).
- **gates & critic:** sealed Tier-C trio Mendelian concordance gate (`tools/gate/triomie.py` with 3-platform *de novo* arbitration, `chrX`/`chrY`/PAR rules, `LowerBound`/`SumRidge` non-MIE, and Phred GQ binning), stdlib chromosome-grouped locus-bag critic (`tools/critic.py`, `critic-v1`), and `chr1–18` ONT quality slip-kernel fitter (`tools/fit_slip_kernel.py`).
- **VCFv4.5 interop:** `FORMAT`-first fallback parsing in `tools/bench.py` and `tools/gate/_common.py`, plus `.v45.vcf` caller goldens refreshed alongside `v0.8.0` goldens.

### Bug Fixes & Hardening
- **`realexp.py`:** fail closed (`exit 1`) on zero callable positives (all no-call / all filtered) or sensitivity below floor, and verify `--tag-sha` against git refs / VCF provenance headers (`exit 2` on mismatch).
- **`sample.rs`:** fix `pick_class` silently dropping a 3rd `allele_class` segment absent from base `pack.segments`.
- **Release & privacy hygiene:** add `.planning/ export-ignore` to `.gitattributes`, move `validate_pack.py` to `tools/validate_pack.py` with unit tests, add `.zenodo.json`, distroless container smoke tests, and path-aware docs CI.

### Performance (Bit-Exact)
- **SAM lifting & gzip (`P8`):** borrowed-field zero-alloc `sam::lift` (**2.59×** faster) and chunk-barrier 3-way parallel R1‖R2‖manifest gzip compression (**3.67×** faster) with 100% SHA-256 bit-identity.

## [0.8.0] - 2026-12-29

Minor release renaming the simulator binary to `tralala-sim`, adding bit-exact sparse precomputation and chunked streaming, post-error CpG `MM`/`ML`/`MN` tagging, fail-closed referee gates and real caller golden fixtures, offline slip-kernel fitting, and manuscript bundle export.

### Packaging & Binary Rename (BREAKING)

- Rename simulator binary target from `tralala` to `tralala-sim` across `Cargo.toml`, `Dockerfile`, `Makefile`, `conda/recipe/meta.yaml`, CI/release workflows, SLURM benchmark scripts, and tests.

### Performance (Bit-Exact)

- **core / cli**: add sparse haplotype precomputation (`native_precomp.rs`, 2.06×–2.90× speedup), `P4` bounded chunked streaming (40.8× RSS drop), and bounded sweep parallelism while preserving 100% bit-exact output.

### Features

- **methylation**: stamp post-error CpG `MM`/`ML`/`MN` base-modification tags in native ONT simulation, propagate them through `minimap2_ont -y`, and strip tags on hard-clipped supplementary (`0x800`) alignments.
- **gate / realexp**: add `tools/gate/realexp.py` and the Tier-C real short-read expansion holdout proposal (#64), `tools/gate/wgsdiff.py`, and `tools/gate/gate.sbatch`.
- **tools**: add offline chr1–18 slip-kernel fitter (`tools/fit_slip_kernel.py`) and `results-bundle/v1` exporter (`tools/export_bundle.py`).

### Bug Fixes & Contracts

- **gate / audits**: enforce fail-closed exit codes (`0`/`1`/`2`) across `tools/gate/` and audits, add `_common.py` input hashing and full provenance, reject 0-record calls, empty split catalogs, and empty/missing VCF loci, and parse `STR_FLAGS` and worst `STR_BAND`.
- **contracts**: add real 26-column caller golden fixtures (`fixtures/caller-golden/`) and fail loudly on missing TSV/VCF fields.

### Hygiene & Maintenance

- Split inline `cas9.rs` unit tests into `cas9_tests.rs` to stay within the 700-LOC file budget.
- Scrub private cluster hostnames and local paths across docs, research notes, and benchmark scripts.

## [0.7.1] - 2026-12-29

Patch release combining refit-4 native adapter updates, security/advisory fixes, validation and truth-tracking fixes, CLI/I/O hardening, and bit-exact hot-path optimizations.

### Adapter Refits (OUTPUT-CHANGING)

- `native_hifi` and `native_illumina_pcrfree`: refit-4 parameters validated out-of-sample on real HG002 (#298, #303).
- `native_ont`: refit-4 parameters (`plr33r B`, Tier 2/3 params with whole-unit loss rates refit on #296 counting) validated out-of-sample on 3,000 disjoint loci (#298, #306).

### Bug Fixes & Hardening

- **core**: resolve dependency advisories (`serde`, `serde_json`, `sha2`), fix locus-pack validation (including aligning dot-key rejection across `Pack::validate` and `assay`), SNP/truth/emit/haplotag edge cases, and require two-sided rates when `repeat_slip_bias_sd > 0` (#299, #302).
- **cli / io / external**: harden command execution, origin parsing, path handling, and deterministic I/O; add regression tests across CLI, alignment, and adaptive sampling.
- **tools / ci / packaging**: deduplicate shared gate helpers (`tools/gate/_common.py`), tighten release tag verification (`tralala <version>`), clean `Dockerfile` and `conda/recipe/meta.yaml`, and add `cargo-shear` to CI.

### Performance (Bit-Exact)

- **core / io**: optimize native repeat/rate/context hot paths and streaming I/O with 100% bit-exact output preservation (verified by pinned digests).

## [0.7.0] - 2026-11-30

Simulator realism release for the caller's long-read gates. **OUTPUT-CHANGING** for configs using `native_ont`, `native_hifi`, `native_illumina_pcrfree` or `native_ont_panel` (refits listed below). Gate cells built on an older tree stay comparable only with themselves: rebuild them before comparing callers. The caller's main locus-diverse long-read gate cells (ld250r / ld250sr and their locks) are built on the #296 `native_ont` profile.

### Features

- library: `background_alleles`, designed diploid alleles (copy 1 / copy 2) on background intervals, each copy read at half coverage (#291). Every row is written to `truth.vcf` as a phased record with GT and AL (#293).
- tooling: the paired release gates are now in git under `tools/gate/` (`v2paired`, `ldgate`, `filtdiff`, `gqdiff`, `chgtruth`, `ldcall.sh`), with tests and hard failures on missing calls (#292).
- native params, opt-in. Each is byte-identical to before when unset, and no shipped adapter sets any of them:
  - `repeat_hp_min` and `repeat_indel_scale` (#295);
  - `repeat_slip_geom`, `repeat_slip_bias_sd` and `region_rate_sd` (#294);
  - `sub_len`, `repeat_slip_read_weight` and `qual_bins_scale` (#297).
- native params:
  - `read_rate_sd`, `read_rate_mix`, `read_rate_max` and `read_rate_weights`: per-read error heterogeneity (#286, #290);
  - `qual_bins` and `qual_ramp`: binned Illumina qualities with a positional ramp (#288);
  - whole-unit slip model by length: `repeat_gain_*`, `repeat_slip_scale = "unit"`, `repeat_slip_units_max` / `_free`, `repeat_slip_multi` and `repeat_slip_locus_sd` (#277, #279, #280, #281).
- library:
  - `haplotag` writes HP tags on aligned reads from the simulated copy (#287);
  - `background_slips` (#282);
  - background of up to 100 Mb per library (#283);
  - a note when native long reads exceed their haplotype window (#284).
- config: `[[locus]] paralog_copies` (#273). The `gc = "hifi_revio"` preset (#275).

### Bug Fixes and refits (OUTPUT-CHANGING)

- `native_ont` whole-unit loss rates refit to real HG002 ONT -1 shares at 24,798 train loci (#296): `repeat_slip_2` / `_3` / `_4plus` go from 0.0115 / 0.003 / 0.0018 to 0.0092 / 0.00135 / 0.00072, and the gains are unchanged.
  - Limits: short period-2 repeats are now under real (-1 share 0.062 vs 0.085), and period 4-6 keeps a non-slip -1 floor of about 0.028.
- `native_ont`: refit-2 (indel spectrum, homopolymer tables) and refit-3 (per-read tail) (#285, #286, #289). Per-unit slips by length, capped at 22 units (#277, #279).
- `native_hifi`: per-unit slips fitted on HG002 Revio (#281).
- minimap2 aligners run with `--secondary=no` (#274).

### Earlier entries in this release (#253-#272)


### Features

- adapters: native `repeat_gain_2` / `repeat_gain_3` / `repeat_gain_4plus` (one-unit gains, sharing the `repeat_slip_*` draw), `repeat_slip_scale = "unit"` (per-unit rates, 1 - (1 - r)^n per run), `repeat_slip_multi` (two-unit share) and `repeat_slip_locus_sd` (per-locus lognormal rate multiplier); all unset: byte-identical. `native_ont` is refit on real HG002 ONT R10 sup hom-ref pure repeats by length: period 2 +-1 unit 12.8 / 22.5 / 31.6 % and +-2 2.1 / 5.5 / 8.6 % of reads at 8-12 / 12-20 / 20-30 units, gains as frequent as losses (HiFi 2.1 / 9.4 / 23 %); per-unit r 0.009 / 0.0025 / 0.003, two-unit share 0.2, locus sd 0.5. OUTPUT-CHANGING for `native_ont` cells.
- library: `gc = "hifi_revio"` preset, measured on HG002 PacBio Revio 48x: 20 kb window depth falls from 1.12 at GC 0.31 to 0.80 at 0.49 and 0.51 at 0.64 (chr1-22, 133,887 windows, MAPQ >= 20). Real HiFi GC-rich loci (VWA1, CACNA1A, RILPL1, THAP11) read at half depth while ONT is normal; HiFi cells can now reproduce it. Opt-in; configs without it are byte-identical.
- config: `[[locus]] paralog_copies` (optional) scales the pack's paralog background (`paralogs = true`) by `paralog_copies / default` for a deletion that also spans the paralog: GOLGA8A-B carriers lose one GOLGA8B copy too (`copies = 1`, `paralog_copies = 1`). 0 drops the background. Unset keeps 1.0 and is not serialised (byte-identical).
- config: `[[locus]] copies` (optional) runs a locus with fewer copies than the chrom_class/sex default, e.g. `copies = 1` for a heterozygous deletion carrier of an autosomal region (GOLGA8A-B: 17 % het, PMID:41820575). Each remaining copy reads at coverage / 2 as before, truth holds the remaining copies only (truth.vcf GT `1`, as chrX in XY), and a haplotype spec naming a removed copy is a hard error. Configs without it are byte-identical.
- packs: aFTLD-U_GOLGA8A (held back in #56), the first risk-only pack: association risk, inheritance unknown, curated monoallelic zygosity (`length_model.zygosity_rule`, new in tools/build_pack.py; an STRchive Risk association without inheritance now builds). Interval trimmed to the pure (CTTT)6 run (the leading TT is left flank); GOLGA8B paralog repeat (identical TT(CTTT)6 and +-150 bp flanks) as `paralogs` on hg19/hg38/T2T. Classes in reference orientation (PMID:41820575; STRchive): CT_exp risk (CTTT4 CCTTT3 (CT)17-596 CTTT2; bands normal <= 199 / risk >= 200 total units = >190 CT dimers, flanking units fixed: ponytail), CT_CCCTCT_mixed risk, CCCCT_exp uncertain (one case), benign CCTT_exp (placeholder lengths), CCCTCT_exp and CT_short_CCCT, each with an explicit normal band over its whole range. The alternative rule (>450 bp and >80 % CT) is not a unit band.
- packs: FAME6_TNRC6A and SCA31_BEAN1 (held back in #56), motif-gated motif_replacement packs built by tools/build_pack.py. FAME6: reference (TTTTA)18 (T2T 12); benign (TTTTA)40-120; pathogenic (TTTTA)22 (TTTCA)1100 (TTTTA)40-120 (PMID:29507423, one family; STRchive); the lower TTTCA bound and the suffix size are unreported and marked uncertain (sampling only). SCA31: interval trimmed to the pure (AATAA)12 run (T2T 17; the seed's 14 / STRchive 14.4 counted two 1-bp-shifted units, now right flank); insertion classes in the reference unit phase: pathogenic (AATAG)1-4 (AATGG)110-760 = TAGAA / TGGAA (PMID:19878914; STRchive), benign 1.5-2.0 kb (AATAG)100-160 (AATAA)200-240 without TGGAA; block order and the sequence after the TGGAA block are unreported (provenance marks them uncertain; ponytail). All other generated packs are byte-identical.
- native: `repeat_slip_2` / `repeat_slip_3` / `repeat_slip_4plus`, a per-read probability that a tandem repeat run of period 2 / 3 / 4-6 loses one whole unit (-1 slips, as real ONT shows at HiFi-confirmed reference-length STRs: 6.1-6.4 % / 1.0-1.4 % / 0.3-0.4 % of reads, #258). One draw per run, only when set; older configs without these params are byte-identical. `native_ont` and `native_ont_panel` set 0.070 / 0.012 / 0.004 (fit on a background cell over 846 such loci: sim -1 share then matches real per period).

### Bug Fixes

- adapters: `native_ont` repeat_del_rate = repeat_ins_rate = 0.0005 inside tandem repeats (was the flank 0.001 / 0.001). Non-whole-unit in-repeat length errors at 846 HiFi-confirmed reference-length STRs fall from 2.9-7.5 % to 1.7-6.2 % of reads (real HG002 ONT 1.5-5.4 %; summed per-bin error 0.166 -> 0.077); -1 slip shares unchanged. Changes outputs of configs using `native_ont` (#258).
- library: a wgs library's `coverage` is the autosomal (diploid) depth; each locus copy gets `coverage / 2` (was `coverage / copies`). A chrX locus in an XY sample used to read at the full autosomal depth (a 24-locus ONT panel cell: chrX / autosome read ratio 1.0 in XY), so `--sex auto` depth inference saw XY as XX (caller #76); now half, as real males (0.29-0.61 on a real ONT panel). Diploid loci are byte-identical; X / Y loci in samples with one copy get half the reads, XXX 1.5x.
- adapters: `native_ont_panel` homopolymer_del_rate 0.030 -> 0.015. The 18-25 % panel target was a per-read share pooled over ~3 (C)8 runs; per run it is ~10 % (as HG002 sup, 11 %). Per-read -1 at a single (C)8 run now 11.5 % (was 22 %), 13-14 bp runs 15-18 %; flank deletions 0.83 % (real 0.80 %). Changes outputs of configs using `native_ont_panel` (#261).
- adapters: `native_ont_panel` homopolymer_del_rate 0.030 and `native_ont` 0.015 (runs >= 5 bp), fitted with paired arms on the MODY8_CEL ONT cell (#261). Per-read -1 at a (C)8 run: panel 22 % (real panel cohort 18-25 %, was 7 %); native_ont 10 % (HG002 sup at the CEL run 11.0 %, partly true (C)7; was 0.8 %), and 16-17 % at 13-14 bp runs (HG002 12-17 bp: 16-20 %). Per-base, so longer runs overshoot (panel 13-14 bp ~28 %); flank deletions rise to 0.89 % (panel, real 0.80 %) and 0.16 % (native_ont). Changes outputs of configs using either adapter.

### Features

- native: `homopolymer_del_rate` / `homopolymer_min`, a per-base deletion probability inside homopolymer runs of at least `homopolymer_min` bases (default 5), taking precedence over `del_rate` and `repeat_del_rate` there; same RNG draws (paired arms stay paired); off by default, older configs are byte-identical. Real ONT drops a base of a (C)8 run in 18-25 % of reads, against ~1-7 % in the native models (#261). Adapter values are not fitted yet.

### Features

- native: `repeat_del_rate` / `repeat_ins_rate`, per-base deletion / insertion probabilities inside tandem repeats of period 2-6 (>= 12 bp, homopolymer runs excluded) instead of `del_rate` / `ins_rate`; same RNG draws (paired arms stay paired); off by default, older configs are byte-identical (#257).

### Bug Fixes

- adapters: `native_ont_panel` repeat_del_rate = repeat_ins_rate = 0.001. Real ONT reads read tandem repeats at their true length (HG002 ONT vs HiFi, 60-150 bp: -0.007 % of bp) with few scattered indels (#258); the flank rates inside repeats made a caller undercall 800-1500 u alleles by 1-4 units in every panel sample. Flank rates, tails, clips and spanning unchanged (paired arm). Changes outputs of configs using `native_ont_panel` (#257).

### Bug Fixes

- adapters: `native_ont_panel` error rates fitted on reads clear of the repeat (11 real panel BAMs): error_rate 0.010 -> 0.0087, ins_rate 0.0067 -> 0.0055, del_rate 0.0100 -> 0.0082 (mismatch / ins / del per aligned base 0.89 / 0.53 / 0.81 %, real 0.90 / 0.53 / 0.80 %; were 1.03 / 0.64 / 0.97 %); end_junk 0.07 -> 0.015 (3' clips > 10 % 7.5 %, real 6.8 %). The net deletion excess (-0.28 % of bases, real -0.26 %) is kept: it makes a read's tract short by that share, which callers must correct (#162). Changes outputs of configs using `native_ont_panel`.

### Features

- library: `adaptive.repeat_start_bp`, reads whose first n basecalls are a short tandem repeat cannot be placed by read-until and are ejected as off-target (real ONT panels show no read starting inside an expanded C9orf72 tract, #162). Off by default; older configs are byte-identical.

### Bug Fixes

- adapters: `native_ont_panel` tail refit (#162). The excess one-anchor tails were mostly scorer artefacts and misplaced junk: every real junk tail is a read that crosses the tract but misses the exact far anchor. Real read-end tails are pure or mid, never junk. `gc_run_derail` 0.002 -> off (it made 11.7 junk read-end tails per 4 carrier BAMs, real 0); `gc_run_read_frac` 0.5 -> 0.35 (read-end tails pure / mid / junk 13.7 / 8 / 1, real 16 / 8 / 0); `end_junk` 0.15 -> 0.07 (3' clips > 10 % on reads clear of the tract 8.8 %, real 6.8 %; was 18.3 %). Long-allele spanning is unchanged. Open: reads that start inside an expanded tract and run into the flank (none in 4 real carriers). Changes outputs of configs using `native_ont_panel`.

## [0.6.0] - 2026-11-23

Referee state for caller v0.5.0: `docs/referee.md`.

### Bug Fixes

- adapters: `native_ont_panel` refit with per-read G/C-run degradation (`gc_run_read_frac` 0.5, `gc_run_derail` 0.002, `gc_run_stall` 0.0001, chosen on paired arms): mid-purity one-anchor tails 0.074 -> 0.027-0.030 per read (real 0.013), expanded-read insertions 1.31-1.35 % (real 1.33 %), 4-5 spanning reads per 3 runs at 1034 / 1265 u C9orf72 alleles, at the cost of more motif-pure tails (0.049-0.069 vs real 0.025) (#162). Changes outputs of configs using `native_ont_panel`.

- native: template reads (`cas9` / `amplicon` libraries) with `gc_run_stall` ignored `read_len`: a read that did not stall read its whole template. The stall now acts on the part the read can reach. Changes outputs of template libraries on adapters with `gc_run_stall` (e.g. `native_ont_panel`).

### Features

- native: each molecule's read draws (length, stall, errors, G/C-run degradation, duplicates) and each template's draws (strand, stall, errors) use their own RNG stream (`native/read/{m}`, `native/t/{idx}`); placement and strand stay on `native`. A param that only changes read draws (error or G/C-run rates) now leaves every molecule's placement in place, so adapter arms are paired (common random numbers) instead of independent realizations (#162: same-param arms differed 25 % in spanning reads, 6 % shared templates). Changes the read bases of every native config (same config + seed stays byte-identical); distributions are unchanged.

- native: `gc_run_read_frac`, the share of single-end reads that `gc_run_ins` / `gc_run_derail` act on (one draw per read; default 1 draws nothing, so older configs are byte-identical). A per-base rate on every read cannot keep clean long spanning ONT reads and junk tails together (#162).

- native: `gc_run_derail`, a per-base probability inside G/C runs (from `gc_run_ins_after`) that the rest of a single-end read becomes uniform random sequence: real degraded ONT tails after an expanded C9orf72 tract are junk (GC ~0.47), while `gc_run_ins` alone gives mid-purity tails (#162). Off by default; older configs are byte-identical.

- library: the `gc = "pcr_free"` preset is measured instead of guessed: HG002 NovaSeq PCR-free 30x fragment-GC survival (`tools/gcband.py`, new), whole genome (chr1-22, 282M pairs): a hump to 1.13 at GC 0.65, 0.85 / 0.83 / 0.70 at 0.825 / 0.8625 / 0.8875 and 0.65 for 0.90-0.95, flat above (was a linear fall from 0.7 to 0.5 at 1.0). Changes outputs of configs using `gc = "pcr_free"`.

## [0.5.0] - 2026-11-23

Referee state for caller v0.4.0: `docs/referee.md`.

### Bug Fixes

- native: with a coverage, the job spends a budget of coverage x L read bases per draw, so the depth equals the configured coverage for any read-length spread (was ~1.1x interior from starts confined to fit positions, and -30..+45 % for long reads near one and two read lengths): fragments running off the end are dropped (ends thin), single-end reads on haplotypes shorter than two reads are clipped (no fold-back at the cut); `reads = n` still gives exactly n reads (#219). Changes native coverage outputs: re-simulate cells.

### Features

- adapters: `native_ont_panel` ins_rate 0.0050 -> 0.0067: aligned insertions 0.69 % on normal and 1.30 % on expanded C9orf72 panel reads (real 0.71 % / 1.33 %) (#162). Changes ONT panel outputs.

- library: `background_snps`, homozygous SNVs on `background` haplotypes (TSV chrom pos ref alt). Lets a reference-length catalogue cell carry real-like flank variants, e.g. a half-unit motif extension at a TG locus that makes a caller's edge tie.

- native: `gc_run_ins_after`, the onset (bases into a G/C run) of `gc_run_ins`; default 0 keeps outputs byte-identical. `native_ont_panel` now uses `gc_run_ins` 0.15 from 150 bp: censored reads per read at an expanded C9orf72 tract 0.018 (real 0.025; was 0.078) with normal-allele spanning kept (#162). Changes ONT panel outputs.

- adapters: `native_ont_panel` refit on a size-matched C9orf72 cell (#162): read length normal(7100, 3200) from the real normal panels (the expanded group's short reads were one sample's batch), `gc_run_stall` 0.0005 (real expanded panels keep spanning reads up to 1265 u; 0.002 kept none at >= 426 u) and `gc_run_ins` 0.05 (aligned insertions on expanded reads 1.39 % vs real 1.33 %). Censored reads stay ~3x real (ponytail). Changes ONT panel outputs: re-simulate panel cells.

- native: `gc_run_ins`, an extra per-base insertion probability inside G/C runs >= `gc_run_bp` on single-end reads (degraded ONT basecalls in long `GGGGCC` tracts; real expanded C9orf72 panel reads carry ~2x the insertions of normals and more motif-impure tails). Off by default; older configs are byte-identical (#162).

- `wgs` libraries: optional `background = "<bed>"` simulates native reference reads at chosen genome intervals (haplotypes `background{k}`, at most 10 Mb and 10,000 intervals per library), e.g. off-target sinks for exome and panel runs.
- `wgs` libraries: optional `insert = [[length_bp, weight], ...]`, a piecewise linear insert-length curve multiplied into the thinning weight (capture × gc × insert), so exome and panel cells can shift the adapter's template lengths shorter.
- `wgs` libraries: optional `span_weight = { <segment id or tract> = weight, ... }` multiplies the thinning weight of templates that contain a whole segment instance, or with `tract` the whole locus interval between the flanks (capture × gc × insert × span_weight), e.g. for GC-rich tracts that capture libraries rarely enclose. `capture` and `span_weight` keys naming only `reference` segments are now errors.

## [0.4.0] - 2026-11-19

Referee state for caller v0.3.0: `docs/referee.md`.

### Features

- Benchmark gates and reports: gate 1 like-for-like per stratum, gate 2 (n >= 20, CI reading), gate 5 for expanded alleles, `status.py` clinical-band report, `flagaudit.py`, scoreboard with call cost and provenance.
- Opt-in ReSeq2 GC repair for new cells: `gcheal.py` (in-tract GC damage, #129) and `gcthin.py` (excess fragment ends in GC-rich tracts, #142), chainable per locus with `--reads`.
- Referee audits: `collapse.py`, `irrtruth.py`, `poolsrc.py`, `mccheck.py`.
- Read models: `native_hifi` (HG002 Revio) and `native_ont` (R10.4.1); `bwa_mem_markdup` aligner; random flank SNPs at 1.5/kb; per-haplotype flank deletions; Cas9 stutter.
- Truth: MOSAIC_REPCN / MOSAIC_FRAC; MC scoring and unknown-MC handling.
- Packs: band amendments from GeneReviews and the maintainer, allele-class bands and decoys, risk-zygosity rule (GLS), FRDA GAAGGA class prior, HPRC r2 fits, paralogs for NOTCH2NLC and NUTM2B-AS1.
- Benchmark callers and sets: tralala caller arms, short- and long-read callers, CHM13 twins, HG002 GIAB check, held-out sets.

### Fixes

- Harness audit: no silent passes or drops; CRAM cut keeps mates and supplementaries; catalogue-skipped loci reported apart.
- `pcr_free` stutter preset fitted on HG002; zero-read external jobs; partial EH genotypes as no-calls.

## [0.3.0] - 2026-11-12

### Features

- Amplicon molecule artefacts: PCR stutter (±1 unit, length-dependent, contraction-biased) and chimeras at shared 12-mers, library stage only; manifest column `molecule` (#34).
- `tralala fit-transitions`: fit a repeat segment's chain from unit chains or raw sequences (#11).
- ExpansionHunter per-segment regions for multi-unit chains with exact IUPAC motifs (RUNX2, ARX, CNBP, polyalanine).
- `trgt.bed` carries explicit structures accepted by TRGT v0.5.0 and current TRGT; HiFi reads keep the ccs `rq` tag into BAMs.
- Packs: gnomAD v3.1 STR length distributions for 41 loci (#10) and pathogenic/likely-pathogenic ClinVar records for 39 packs (#9).
- MUC1: unit L per Wenzel 2018, bimodal length model by default with MucOneUp's as class `muconeup_parity`, Olinger 2020 PMID fixed (#1, #3, #19).
- Benchmark harness: LongTR, straglr, strkit and TRGT v0.5.0; hg19, hg38 and T2T results in `docs/benchmark.md`.

### Fixes

- Every adapter command gets its own `TMPDIR` (parallel ccs jobs collided).
- Reverse primer must be unique on the whole haplotype; PCR tie rule asserted (#36).
- `strkit.bed` starts at the VCF padding base.

### Changed

- Read manifests have an 11th column, `molecule`.
- Default MUC1 runs no longer match MucOneUp on unit L or length unless `muconeup_parity` is selected.

## [0.2.0] - 2026-11-12

### Features

- Locus packs: 69 packs, most built by `tools/build_pack.py` from the curated STRchive drafts: pure, interrupted, polyalanine codon, motif-replacement and ordered-segment loci, plus opt-in interruption classes (FMR1 AGG, SCA1, DM1, FRDA).
- Region packs with a `reference` segment kind (#31); per-build `reverse` orientation.
- Structural alleles: `array` segments with allele-class block duplication, and hybrid classes built from `reference` segments (#15, #16; engine only).
- Truth VCF and caller catalogues for ExpansionHunter, TRGT, LongTR, straglr and strkit; per-segment ExpansionHunter regions (#57); patched-build loci listed in `catalogs/skipped.tsv`.
- SNP injection from a file or at random; methylation and somatic length distributions in truth.
- WGS realism: capture and GC read thinning, and paralog background reads (#34).
- `tralala assay`: ORF motif score and PCR-digest SNaPshot modules, matching MucOneUp G15/G16 (#35).
- Adapters: PBSIM3 CLR/ONT/HiFi (multi-pass + ccs), ReSeq2, NanoSim with read-name origins (#25), SAM origins, post commands, gzip I/O.
- Aligned, sorted, indexed BAM per library (region or genome mode).
- `[sweep]` Cartesian child runs; parallel haplotype jobs (`run.threads`), byte-identical for any thread count.
- `tools/bench.py` and `make bench`: ExpansionHunter calls against truth.vcf, with a SLURM wrapper; hg38 results in `docs/benchmark.md`.

### Fixes

- Catalogue primary motif comes from `counted_segments`; symlinked reference paths keep their aligner indexes.
- Somatic components and duplicate copies capped at 1000; relative provenance paths, u64 seed bounds, R1/R2 mate-name check.
- Pack curation fixes (XYLT1, SCA1, FGF14, contraction labels, provenance PMIDs).

## [0.1.0] - 2026-11-10

### Features

- Workspace skeleton: pure `tralala-core` and the `tralala` binary.
- Locus-pack schema `tralala-locus-pack/1` with the ADTKD_MUC1 and HD_HTT packs.
- Conditioned Markov sampler, variant edits with a coordinate map, NativeBasic simulator, command adapters, truth manifest and fingerprinted provenance.

### Maintenance

- Makefile, `scripts/check.sh`, CI and release workflows, container image, bioconda recipe draft.
