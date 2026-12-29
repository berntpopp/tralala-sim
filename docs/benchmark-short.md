# Short-read benchmarks

This page covers the `diverse` caller comparison, the CHM1–CHM13 real-data twin, the v5 sets and the
targeted acceptance cells. The headline table for `diverse` is in
[benchmark.md](benchmark.md#short-read-callers-on-the-diverse-set-2026-11-13).
Only aggregate numbers are here; raw outputs stay on the cluster.

## The set

`tools/diverse.py` writes one sweep per pack, build, sex and coverage, one child per genotype, all fixed by the
packs and its seed (20261113); `strata.tsv` maps every child to its stratum.

```sh
python3 -I tools/diverse.py WORK --fasta hg38=hg38.fa --fasta hg19=hg19.fa --fasta t2t=t2t.fa \
    --reseq-profile HG002-NovaSeq-PCRfree.reseq
scripts/bench-diverse-slurm.sh sim WORK                      # tralala simulate, one array task per sweep
REF_hg38=... REF_hg19=... REF_t2t=... scripts/bench-diverse-slurm.sh call WORK expansionhunter gangstr hipstr strling ehdn scattr
python3 -I tools/callers_short.py table WORK > table.tsv     # caller x arm x build x sex x coverage x stratum x allele bp bin
```

Strata (units of the swept segment, copy 1 at the normal-band midpoint; the module docstring has the rules):
`normal` (copy 2 at the normal maximum), `intermediate` (first band above normal, unless pathogenic),
`exp_in_read` (above normal and ≤ 120 bp), `beyond_2x` / `beyond_5x` (300 / 750 bp), `very_long` (1.5 kb where the
top band allows it), `hom_expanded` (both copies at 300 bp, autosomal biallelic packs), `class` (every allele class,
set explicitly), `somatic` (300 bp copy 2 as 20 components, sd 10 %; HD_HTT, DM1_DMPK, FXS_FMR1, FTDALS1_C9orf72).
XY samples for the X packs (normal, exp_in_read, beyond_2x); 15x and 60x (exp_in_read, beyond_2x, beyond_5x) and
hg19 + T2T (every stratum) for ten packs (SCA7, SCA1, FMR1, C9orf72, HTT, DMPK, FGF14, FXN, GLS, NOP56). Arms: ReSeq2
with the HG002 profile (every sweep) and native_basic (hg38 main set only, control). 202 sweeps, 1,048 genotypes
(ReSeq2: 482 hg38, 68 hg19, 68 T2T; native_basic: 430 hg38), all 71 packs on hg38 (every pack with a repeat
segment). Packs without bands get `normal` from their length
support plus their classes. 2 x 151 bp, 30x unless stated, `flank_bp` 2000, bwa-mem genome mode.

Run 2026-11-13 on BIH HPC: tralala 0.3.0 at d18bc1f (release build on a compute node), harness ce1fba5 and later on
this branch. Simulation: 202 tasks, 4 CPUs / 16 GB, ≤ 1 min each. All callers for one sweep: 2–4 min. Every
`haplotypes.fa` length equals 2 × flank + truth `AL` (1,048 / 1,048). Outputs:
`tralala-bench/sr/diverse/` (`strata.tsv`, `runs/<arm>/<sweep>/calls.<caller>.tsv`), `tralala-bench/sr/table.tsv`.

## Callers

| Caller | Version | License | Install | Notes |
|---|---|---|---|---|
| GangSTR | 2.5.0 | GPL-2.0 | bioconda (`env-sr`) | |
| HipSTR | 0.7 | GPL-2.0 | bioconda (`env-sr`) | |
| STRling | 0.6.0 | MIT | bioconda (`env-sr`) | `strling index` per build → `<fasta>.str` |
| ExpansionHunter Denovo | 0.9.0 | PolyForm Strict 1.0.0 | bioconda (`env-ehdn`, py 3.9) | needs Python < 3.10 deps |
| ScatTR | 0.2.2 | MIT or Apache-2.0 | `cargo install --git github.com/g2lab/scattr --tag 0.2.2` | the release binary needs glibc 2.38 |
| adVNTR | 1.5.0 | BSD-3-Clause | bioconda (`env-advntr`) | + biopython 1.81, muscle 3.8.1551, networkx 1.11 (`fractions.gcd` → `math.gcd`); cascadelake nodes only (TensorFlow SIGILL on haswell/broadwell) |
| danbing-tk | 1.3.2.5 | BSD-3-Clause | bioconda (`env-danbing`) | installed, not run: it genotypes against a pangenome graph built from assemblies, not a catalog |
| ExpansionHunter | 5.0.0 | PolyForm Strict 1.0.0 | bioconda | baseline, as above |

## Conventions (`tools/callers_short.py`)

Every catalog is rewritten from the run's `catalogs/straglr.bed` (pack interval, primary motif, patched loci
already left out):

- **GangSTR**: `chrom start0+1 end period motif` (1-based, closed; GangSTR has no id column, so calls are joined on
  chromosome + `POS`). `REPCN a,b` and `REPCI` → units. GangSTR cannot estimate coverage or insert size from a
  window-only BAM ("Not enough reads ... set insert size distribution manually"), so `--coverage`,
  `--insertmean/--insertsdev` and `--readlength` come from the run's flanks (500–1500 bp each side), `--samp-sex`
  from the sample.
- **HipSTR**: `chrom start0+1 end period copies id`, periods ≤ 9 only (HipSTR's limit; MUC1, PRNP, CSTB, EIF4A3,
  VWA1 are no-calls), `--min-reads 5 --def-stutter-model --max-str-len 2000`, `--haploid-chrs chrX` for XY. Units =
  (`END` − `START` + 1 + `GB`) / period, as for LongTR.
- **STRling** (discovery, no catalog): `extract -g <fasta>.str`, `call`; a call is joined to a locus when it
  overlaps the interval ± 100 bp on the same chromosome and its repeat unit equals the primary motif up to phase,
  strand and multiples (`AGC` ~ `CAG`); units = `allele*_est` × len(unit) / len(primary).
- **ExpansionHunter Denovo** (discovery): `profile`, joined like STRling. Its `het_str_size` is
  (RL + n × RL / (D / 2)) / unit with D = reads × RL / genome length; a window-only BAM makes D ~ 1e-6 and the size
  absurd (693,812,058 for SCA7 15/500), so the harness applies the same formula with the flank depth.
- **ScatTR**: TSV `id contig start0 end motif` (0-based, half-open, as its example). `stats` samples random 100 kb
  autosome windows, which a window-only BAM leaves empty, so `stats.json` is computed from the flanks with ScatTR's
  own recipe (depth cut 0.99; insert size σ 6, cut 0.998) plus one pseudocount per depth bin: ScatTR scores every
  decoy base's depth and a zero bin gives an infinite cost and a panic (`genotype.rs:246`). That panic, also hit
  when a locus has no informative pairs, is a no-call. Default (heterozygous) mode: ScatTR reports the reference
  count as the normal allele, so it is sized on the longer allele only.
- **adVNTR**: one model per locus with `addmodel -c chrom -s start0 -e end -p <first reference unit>` (loci whose
  primary motif is ≥ 10 bp), `genotype -vid 1`, `--haploid` on chrX in XY. RU counts are compared to `al_units`.

Scoring (`callers_short.py table`): truth is `al_units` (interval bp / primary motif length, what an interval
caller counts) for every caller but ExpansionHunter, which keeps truth `REPCN` and its per-segment rows. Tolerant
metrics as in `bench.py` (`within1`, `within10pct`, `signed_err`, `ci_contains` for EH, GangSTR and ScatTR).
STRling, EHdn and ScatTR are sized on the longer allele; for them `detected_expanded` = any call at a locus whose
truth `REPCN` exceeds the pack's normal maximum, `detected_normal` = any call otherwise.

## Results by arm

Detection (ReSeq2, hg38, XX, 30x; calls at expanded loci / truth expanded):

| Stratum | ScatTR | STRling | EHdn |
|---|---|---|---|
| exp_in_read | 41/46 | 13/46 | 0/46 |
| beyond_2x | 58/63 | 42/63 | 45/63 |
| beyond_5x | 58/64 | 43/64 | 44/64 |
| very_long | 53/62 | 44/62 | 45/62 |
| calls in `normal` (false positives) | 51/59 | 10/59 | 4/59 |

ScatTR always proposes an expanded allele (≥ ~50 units on hg38), so its detection is not specific; it is a sizer.

**native_basic vs ReSeq2** (hg38 XX 30x, pooled over strata; exact / ±10 %): EH 199/441, 251/441 vs 195/441, 229/441;
GangSTR 87/403, 117/403 vs 84/403, 108/403; ScatTR ±10 % 107/403 vs 68/403. ReSeq2 costs mostly long-allele sizing
(EH beyond_2x ±10 % 0.57 → 0.35, ScatTR beyond_5x 0.38 → 0.16), short alleles barely move, as in the r58 arm.

**Coverage** (ten packs; ±10 % at 15x / 30x / 60x): EH beyond_2x 3/10, 2/10, 6/10; ScatTR beyond_2x 1/9, 5/9, 4/9,
beyond_5x 1/10, 3/10, 4/10; EHdn beyond_2x 3/9, 4/9, 7/9; GangSTR and HipSTR 0 at every depth beyond the read.
EH exp_in_read is 7/8, 7/8, 8/8 exact; detection by EHdn/STRling of 300+ bp alleles is ≥ 7/9 at 15x.

**Builds** (ten packs): EH, GangSTR, HipSTR and STRling give the same picture on hg19 and T2T as on hg38 (EH on
both: normal 10/11, intermediate 9/11, exp_in_read 7/8 exact). EHdn aborts on 5 of the 10 hg19 sweeps (below).
ScatTR's mean signed error is positive in every hg19 and T2T stratum (+19 to +65 units) on reads that differ only
in the flanks: FXS_FMR1 24/44 is 20/50 on hg38, 20/119 on hg19, 30/121 on T2T (30 = T2T's reference count), with
the same bag of reads (324 vs 324) and the same stats. The shift is inside ScatTR (`define`/`genotype`); not
explained here.

**XY** (ten X packs, one copy): EH 11/11 normal and 8/8 exp_in_read exact (native), 7/8 (ReSeq2); GangSTR 7/10 and
5/8; ScatTR overestimates every haploid allele (+15 to +52 units): it has no ploidy option and models two copies.

**adVNTR** (hg38, 24 genotypes per arm on CJD_PRNP, EPM1_CSTB, RCPS_EIF4A3, HMNR7_VWA1; ADTKD_MUC1 was run
later, see [twin60](#twin60-truth-checked-multi-segment-interruptions-in-place)): exact 4/24 native, 2/24 ReSeq2. Short alleles are right when the model's unit matches the pack's
(CSTB 2/3 and 2/4, PRNP 5/5 for 5/6); every allele beyond a read is a lower bound (CSTB 2/2 for 2/125, PRNP 5/7 for
5/65), RCPS_EIF4A3 is 8/8 for every genotype (10/15 to 10/87, degenerate 20 bp units the model does not recognize)
and HMNR7_VWA1 6/6 for 2/2 (the model's repeat extends past the 20 bp pack interval into similar sequence).

## Short alleles: HipSTR and GangSTR

HipSTR (0.42) and GangSTR (0.52) looked weak on `normal`, well below their published accuracy on real WGS, so
every `normal`, `intermediate` and `exp_in_read` row was checked per locus and per signed error:

- **The stratum holds long alleles.** Its copy 2 is the top of the normal band: > 100 bp in 41 of 78 rows. Split
  by the longer allele (table in benchmark.md), ≤ 100 bp: EH 83/83, GangSTR 73/83, HipSTR 60/83 exact.
- **No offset.** Every called ≤ 100 bp genotype is exact except GangSTR on 93–105 bp alleles (signed −2 to −10 on
  the longer allele only) and the FAME1/FAME8 5-mer replacement loci (±1); none is a whole-unit shift of both
  alleles, as a start/end or phase error would give. HipSTR's `GB` → units conversion matches EH on every call.
- **GangSTR** sees no enclosing read for alleles ≥ 93 bp (`RC` enclosing count 0 for the long allele; the
  manifest has 5 reads spanning SCA2's 31-unit allele, with few flank bases), and its genotype grid ends at the
  longest enclosed allele (SCA4 `GRID=18,27`, truth 31). `--minscore 50`, `--minmatch 3`, and insert sizes trimmed
  to the 1st–99th percentile (sd 148–167 instead of 157–178) changed no call on SCA2, SCA4, SCA12, FRDA, DRPLA, SCA7,
  FRA2A, GLS. `--readlength` (151) and the flank depth (~29x) are right. Caller limit.
- **HipSTR** no-calls are its own sample filters: `FLANK_INDEL_FRAC` (> 15 % of reads with an indel outside the
  STR) and `FLANK_ASSEMBLY_CYCLIC`. On the 65 period ≤ 9 loci, sweep-0000 BAMs: native 45 PASS / 11 / 5, ReSeq2
  37 / 16 / 7, real HG002 30x at the same loci (its own, mostly shorter, alleles) 56 / 3 / 1. In native reads
  (no indel errors) the flank indels are the expansion itself, left-aligned onto the padding base or into the
  impure tract next to the pack interval (SCA7 15/27: 4 reads with `I15@63912685`, one base before HipSTR's
  region). Variants on the 131 ≤ 120 bp genotypes per arm (exact / called): current 67/78 (ReSeq2), 70/88
  (native); regions padded 5 bp 59/75, 66/90; padded + `--max-flank-indel 1` 62/112, 66/121; unpadded +
  `--max-flank-indel 1` 70/104, 70/111. Lifting the filter adds calls but they are mostly the short allele twice
  (SCA7 15/27 → 15/15, DMD 20/33 → 20/20), so HipSTR keeps its defaults (`--def-stutter-model`, which a
  one-locus run needs; `--min-reads 5`) and the pack interval.
- **One ReSeq2 realism gap.** OPMD_PABPN1 has the same genotype as HG002 (10/10 = reference): 0 of 92 real
  reads over chr14:23321400-23321580 carry an indel, 5 of 95 ReSeq2 reads do (native 0/65), enough for HipSTR's
  `FLANK_INDEL_FRAC`. ReSeq2's HG002 profile puts more 1–5 bp indels into this GC-rich flank than the real
  library. Reproducer: `tools/diverse.py` hg38 OPMD_PABPN1 XX 30x sweep 0, `samtools view -F 0xD04` over that window.

ExpansionHunter's 0.86 on `normal` is the same length effect: every ≤ 100 bp locus row is exact (21/21) and 33/35
per-segment rows; the misses are alleles of 117–597 bp (JBS_CBL 156 bp −1, OPDM_FAM193B −4, SCA10 −2, SCA37 −2,
SCA27B 597 bp, SCA8 `ctg` and EP400 at 150 and 117 bp, −1), the 60 bp MUC1 and 20 bp EIF4A3 VNTRs, the
patched DBQD2_XYLT1 (no catalog entry) and OPDM_TBC1D7 (198 bp complex tract). The r58 result (1.00 at
≤ 100 bp) holds.

## Discrepancies

Caller limits (no tralala bug):
- **Read length.** GangSTR and HipSTR need enclosing or spanning reads: both are near 0 beyond 2 × read length and
  GangSTR plateaus at ~30 CAG for every SCA7 allele ≥ 100 (its `RC` shows 0 FRR reads). Fully repetitive pairs of
  long CAG/CTG alleles align (MAPQ 0) to the longest reference CTG tract, chr18 TCF4 (158 of 1,052 alignments for
  SCA7 15/500), as bwa does on real data, so window-bound callers never see them. HipSTR no-calls most alleles > 100 bp.
- **Impure tracts.** GangSTR, HipSTR and ScatTR get one pure primary motif: polyalanine GCN tracts (BPES, RUNX2,
  PHOX2B, HOXA13-I/II/III, PABPN1, ARX, ZIC2) are sized at 19–52 % of truth by ScatTR at 750–1500 bp, and GangSTR returns
  1/1 or a constant on RUNX2, PRNP, EIF4A3, SCA3 (CAA/AAG interruptions), SCA8, REGION_ARX and OPDM_TBC1D7.
- **Discovery tools.** EHdn sees only anchored in-repeat reads: nothing at ≤ 120 bp, and with 2 × 151 bp reads the
  count saturates near a fragment (SCA7 15/500 → 136 units). STRling's estimates are lower bounds beyond ~150 units.
- **ScatTR** assumes a heterozygous expansion with the reference count as the other allele; short or homozygous
  alleles get ~50 (hg38) or more, haploid alleles are overestimated.
- **adVNTR** in Illumina mode reports at most what reads span; `--expansion` was not used.

Window-only simulation (tralala realism, not a truth error): the BAM holds the locus window only, so every
genome-wide statistic a caller derives is wrong. EHdn's depth is ~1e-6 (sizes recomputed above) and on hg19 it
aborts ("Median of an empty array is undefined", 5 of 10 sweeps: loci on chr3, 4, 6, 9 and X): it takes depth
from the first 23 `@SQ` contigs, which in UCSC hg19 order (chr1, chr10–chr19 with randoms, chr2, chr20, chr21)
hold none of those loci's reads.
GangSTR and ScatTR cannot learn insert size or depth. A spike-in with a full background merge (not yet in
`spike.py`) or genome-wide background reads (#60) would remove the need for these workarounds.
Two loci in segmental duplications (NIID_NOTCH2NLC, OPML1_NUTM2B-AS1) have almost no proper pairs in their flanks
(mates align to the paralogs, MAPQ 0–5), as on real data; the flank stats therefore use every local pair.

Catalog limit found (tralala-sim, not truth): **allele classes that delete a literal of a per-segment EH region.**
SCA17_TBP `mid_lost` (copy 2: x = 8, mid = 0, y = 9) leaves CAG×17 where the catalog has
`(CAG)*CAACAGCAA(CAG)*`; EH calls x 11/15 and y 14/32 against truth 8/11 and 9/32 on both arms. `truth.json` is
right; per-segment truth is not observable for such an allele. Reproducer: `tools/diverse.py` hg38
SCA17_TBP XX sweep index 5 (`[{copy = 1, lengths = { y = 32 }}, {copy = 2, class = "mid_lost"}]`), then
`bench.py call`. Possible fix: emit the single-interval EH entry (or flag the segment rows) for runs whose
classes remove a literal.

No coordinate, truth or reversed-build error: on hg38 ExpansionHunter is exact on 46/50 exp_in_read genotypes and
on every XY normal genotype; its remaining short-allele misses are 120 bp alleles one unit short (GDPAG_GLS 21/40,
DMD_DMD 20/40, OPDM4_RILPL1 11/40: spanning reads with ≤ 15 bp of flank are rare), the 20 bp EIF4A3 units and the
SCA17 class above.

## Sim-vs-real twin on CHM1–CHM13 (2026-11-14, issue #59)

`tools/twin.py` writes one run per hg38 pack with CHM1–CHM13's own genotype from the Weisburd 2023 STR truth set
(variant rows give both haplotypes, negative loci the reference twice; pack units = pack reference copies +
truth delta). Of 71 hg38 packs, 19 single-repeat packs have a truth row in the first run (twin59). 18 multi-segment packs were not
mapped then (see twin60 below), and 34 have no row (the truth set lists variant loci and a sample of hom-ref loci, not every locus).
Three replicates per pack, ReSeq2 HG002 4c profile, 40x, XX; the real reads are ERR1341796 (PCR-free 2×151,
bwa-mem on GRCh38 no-alt, duplicates marked), genotyped with each run's own catalog (`bench.py call --real`).

| | ExpansionHunter | GangSTR | HipSTR |
|---|---|---|---|
| sim exact vs truth (57 genotypes) | 56 | 56 | 41 (15 no-calls) |
| real exact vs truth (19 loci) | 15 | 15 | 12 (3 no-calls) |

All three callers disagree with the truth on the real reads by one unit at the same four loci (FECD3_TCF4 16/18
vs 15/18, OPDM1_LRP12 3/8 vs 3/9, SCA10_ATXN10 15/16 vs 16/16, SCA1_ATXN1 29/30 vs 29/31). When every caller
agrees, a truth-set or mapping error is more likely than a caller error. Here the truth set, built partly on the
CHM1 CLR assembly, is wrong. Counting units between exact hg38 flanks in spanning real reads, and reading T2T-CHM13
(one of the two haplotypes), gives the callers' genotype at every locus:

| Locus | Truth (pack units) | Spanning reads, inner bp vs hg38 | Reads | T2T (CHM13) | Wrong haplotype |
|---|---|---|---|---|---|
| FECD3_TCF4 | 15/18 | −27 bp ×9, −21 bp ×9 | 16/18 | 18 (one CCA) | CHM1: 16, not 15 |
| OPDM1_LRP12 | 3/9 | −18 bp ×8, −3 bp ×13 | 3/8 | −3 bp | CHM13: 8, not 9 |
| SCA10_ATXN10 | 16/16 | +5 bp ×7, +10 bp ×5 | 15/16 | 15 | CHM13: 15, not 16 |
| SCA1_ATXN1 | 29/31 | +0 bp ×2, +3 bp ×2 | 29/30 | 30 | CHM13: 30, not 31 |

The mapping is not at fault: the truth row's own repeat counts are off by one before any shift. OPDM1's truth
interval reaches 8 bp past the pack's, but CHM13's −3 bp there is the loss of the CGA interruption left of the
pack interval (`…GACG CCG×9` becomes pure `CCG×10`), so the allele is 8 units by length and 10 pure units by
structure; callers report length. Packs agree with T2T (copies 18 with interruption, 10, 15, 30). Three of the
four rows contradict the truth set's own `NumRepeatsInT2T`; `tools/twin.py` now skips such rows (6 % of the truth
set). FECD3 is MULTI with no T2T count, so that check does not catch it. On the real reads GangSTR calls SCA1 27/27 and
HipSTR calls FTDALS1_C9orf72 8/8 (truth 8/11). HipSTR makes no call on the same three loci in real and simulated reads (EPM1_CSTB, FECD3_TCF4,
SBMA_AR).

Read level (`tools/realism.py`, 19 loci, about 18,000 reads each): MAPQ, indels in and outside the repeat,
repeat-length deviation and in-repeat soft clips pass. Mismatches per flank read (real 53 % with at least one,
sim 22 %), insert size (median 330 vs 375), flank soft clips (14 % vs 4 %) and the GC-depth curve (real higher at
GC < 0.45, lower at ≥ 0.65; sim the reverse) fail. These are differences in the sequencing run, not in the
repeat model: the profile was trained on HG002 NovaSeq, and ERR1341796 is an older run.

Rerun with a ReSeq2 profile trained on ERR1341796 itself (`tools/train-reseq-profile.sh`, chr19–chr22, 3.7 h on
16 cores), same configs and seeds. KS distance on the pooled metric, sim vs real (two replicates):

| Metric | HG002 profile | ERR1341796 profile |
|---|---|---|
| mismatch rate per flank read | 0.31 / 0.32 FAIL | 0.03 / 0.04 pass |
| insert size (median, real 330) | 375, 0.19 FAIL | 328, 0.02 pass |
| flank soft-clip fraction | 0.10 / 0.10 FAIL | 0.02 / 0.02 pass |
| GC-depth bins passing (of 5) | 0 / 0 | 2 / 0 (KS 0.07–0.24, was 0.11–0.42) |
| mismatch rate in repeat | 0.11 / 0.17 FAIL | 0.23 / 0.22 FAIL |
| repeat/flank depth ratio per locus (real 0.90) | 1.07 FAIL | 0.79 FAIL |

The run-specific failures close. Two remain: in-repeat mismatches (the profile's errors are not context-aware
inside repeats), and repeat depth, which sim now puts below real instead of above. The per-locus metrics have
only 19 points, so their gate is noisy. MAPQ, indels and repeat-length deviation still pass.

Callers on the new reads: ExpansionHunter 56/57 exact (57/57 within one unit), GangSTR 51/57 (was 56; SCA1 wrong
in all three replicates, as on the real reads, plus single misses on FTDALS1_C9orf72, HSAN-VIII_PRDM12 and
SCA4_ZFHX3), HipSTR 43/57 (13 no-calls, again all replicates of EPM1_CSTB, FECD3_TCF4 and SBMA_AR, and FTDALS1_C9orf72 in 3
of 3, was 2).
With the matched profile the simulated reads are harder for GangSTR, closer to its real-read result (15/19).

Two causes behind the remaining read-level gaps:
- **In-repeat mismatches came from misplaced interruptions, not the error model.** The twin gave lengths only,
  so the pack grammar put CAA/ATG/TTG/ACC interruptions anywhere, and they aligned to hg38 as mismatches. At
  ATN1, ATXN1 and ZFHX3, 67–100 % of simulated in-repeat reads had a mismatch, against 19–26 % of real reads.
  One-repeat packs now get an explicit chain (the hg38 structure with its longest pure run resized), and the
  pooled in-repeat mismatch KS drops from 0.23 to 0.07 (pass). ATXN2 stays off: the sample does not carry the
  hg38 structure there, and the truth set has counts only.
- **Repeat depth:** the matched profile places fragments like the real run (repeat/flank fragment coverage 0.872
  vs 0.877; the HG002 profile over-covered 100 % GC repeats, 1.16 vs 0.85). The rest of the gap comes at
  alignment, at a few loci (TCF4, GLS, CACNA1A, ATXN1), and is close to the noise floor (two halves of the real
  data alone give KS 0.26).

### twin60: truth-checked, multi-segment, interruptions in place

Rerun with the ERR1341796 profile after three changes to `tools/twin.py`: truth rows that contradict their own T2T
count are skipped (drops OPDM1, SCA10, SCA1, and HTT and SCA17 among multi-segment packs), multi-segment packs map
truth rows by segment bp span (adds DM1, SCA37, SCA3, SCA8; SCA8 scores two segments), and the reference
interruption pattern is kept. 20 packs, 21 scored loci, three replicates.

| | ExpansionHunter | GangSTR | HipSTR |
|---|---|---|---|
| sim exact (genotypes) | 62/63 | 55/60 | 45/60 (13 no-calls) |
| real exact (loci) | 17/21 | 16/20 | 14/20 (3 no-calls) |
| real within one unit | 20/21 | 19/20 | 15/20 |

Real-read misses: FECD3_TCF4 (all callers, the known truth error), SCA8_ATXN8OS (all callers one unit off on
both segments, so probably the truth set again), SCA37_DAB1 (truth 7/17; callers disagree with each other: 7/20,
7/12, 15/15), GangSTR SCA3_ATXN3 (one unit), HipSTR C9orf72 8/8. GangSTR also misses SCA3's long allele in all
three simulated replicates (23/23 for 23/28).

adVNTR on ADTKD_MUC1 (diverse set): `RU count lower bounds: 3/3` with no spanning reads. A 150 bp read
cannot span a VNTR of about 4 kb, so adVNTR reports a lower bound, not a genotype. This is a short-read limit, not a
setup error.

## tralala caller (2026-11-15)

The Rust genotyper `tralala` (berntpopp/tralala at ea1372e, 0.1.0) as `--caller tralala_caller`
(`catalogs/trgt.bed`, `--sex`, tech/assay/PCR auto; CRAM cut to the loci first, it reads BAM only).

Diverse set, ReSeq2 arm, hg38, exact / within 10 % (per allele row of `callers_short.py table`, so `normal`
exact shares differ slightly from the per-genotype figures above):

| Stratum | ExpansionHunter | GangSTR | HipSTR | STRling | ScatTR | tralala |
|---|---|---|---|---|---|---|
| normal | 0.88 / 0.94 | 0.54 / 0.63 | 0.42 / 0.43 | 0.00 / 0.02 | 0.05 / 0.14 | 0.62 / 0.69 |
| intermediate | 0.87 / 0.91 | 0.48 / 0.64 | 0.41 / 0.41 | 0.00 / 0.05 | 0.02 / 0.16 | 0.69 / 0.72 |
| exp_in_read | 0.92 / 0.96 | 0.35 / 0.49 | 0.25 / 0.25 | 0.01 / 0.12 | 0.00 / 0.04 | 0.59 / 0.69 |
| beyond_2x | 0.07 / 0.37 | 0 / 0 | 0 / 0 | 0.01 / 0.08 | 0.01 / 0.30 | 0.01 / 0.33 |
| beyond_5x | 0.07 / 0.07 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.18 | 0.01 / 0.25 |
| very_long | 0.07 / 0.07 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.15 | 0.02 / 0.15 |
| class | 0.31 / 0.31 | 0.04 / 0.17 | 0.04 / 0.04 | 0 / 0 | 0 / 0.12 | 0.17 / 0.38 |

Expansion detection (an expanded allele called above the normal band): 383/389, as GangSTR (ExpansionHunter
385/391); normal genotypes called normal 72/73. Beyond the read length it sizes better than ExpansionHunter
(within 10 % on 0.25 of `beyond_5x`, EH 0.07).

Twin60 (CHM1–CHM13, 20 loci): sim 46/60 exact, real 33/60 (11/20 loci; ExpansionHunter 17/21). The misses
have one pattern: a homozygous or near-normal locus gets a spurious long second allele with low GQ (1–4), no
in-repeat (IRR) reads and a wide CI, e.g. SCA2 22/22 called 22/38, EPM1 3/3 called 3/6, FRAXG 15/16 called 15/31.
That allele seems to come from spanning-pair evidence alone; with it fixed (or GQ-filtered) its exact rate on
normal loci should approach ExpansionHunter's. Not verified.

## Clinical status and gate 5 (expanded alleles, 2026-11-17)

`tools/status.py SET CALLER:TAG ...` reports on the reseq2 arm:

- clinical-band accuracy of the long allele (the pack's `ranges.bands`);
- missed and false pathogenic counts;
- within 10 % and CI-contains-truth on the expanded strata (`exp_in_read`, `beyond_2x`, `beyond_5x`, `very_long`,
  `hom_expanded`). tralala intervals come from the sweep VCF `REPCI`.

Sealed sets print one pooled line. Two kinds of row are handled separately:

- **Benign allele classes** (pack `allele_classes` label `benign`, e.g. FRDA's interrupted GAAGGA allele) are judged by
  label, not count (user decision 2026-11-18). A row is right unless the call lands in the pathogenic band, which also
  counts as a false pathogenic. Only pack-mode calls (`tralala_pack`) are scored here. Catalog-mode callers cannot
  see allele classes, so their rows are counted apart.
- **Skipped loci** (`catalogs/skipped.tsv`, e.g. XYLT1 on a patched build) are counted apart for catalog-mode
  callers and named in the output.

**Gate 5** (user decision 2026-11-17): an expanded call is ok when its clinical band is right and it is either within
10 % of truth or has a CI that contains truth. Exact size is not required, because short reads almost never size long
expansions exactly; it stays the measure elsewhere.

`status.py --gate SET BASE NEW` prints FAIL when an expanded stratum with n >= 20 drops by more than 0.02 and the
baseline lies outside the new 95 % bootstrap CI (gate 2's rule). An empty new run, or no stratum shared with the
baseline, is also a FAIL. The exit code is 0 even on FAIL, like `score.py gates`. Sealed sets print the verdict only.

v4 at caller rung R93 (tralala `c96916b`), ok share of expanded calls:

| Set | tralala | ExpansionHunter |
|---|---|---|
| tune | 319/388 = 0.82 | 198/424 = 0.47 |
| heldout (sealed, pooled) | 329/388 = 0.85 | 211/424 = 0.50 |

ExpansionHunter has more rows because it reports some compound loci once per catalog entry; compare shares.

## v5: GC heal by default (2026-11-18)

A "rung" (R99, R103, ...) is a numbered caller build. v5.0 is the reference from R99, v5.1 from R103
and v5.2 from R108. v4 and every existing cell stay frozen. It is the v4 design
(v3 genotypes, `bwa_mem_markdup`, flank SNPs at 1.5/kb) on fresh seeds: tune base 20261801, and a sealed held-out
seed. It adds one step per reseq2 sweep: `tools/gcheal.py --gc-run` (issue #129, route B of
`docs/proposals/gc-run-damage.md`; user decision), then the cell's own aligner rerun on the healed
FASTQs.

- **What is healed:** only sweeps where a GC run (>= 30 bp, G+C >= 0.8) overlaps the locus tract. That is 389 of 618
  reseq2 sweeps per set, about 1.4k reads redrawn. The rest keep the simulator's BAM.
- **Checks:** rerunning the aligner on unhealed reads reproduces the simulator's BAM records byte for byte (hg38 and
  hg19). So in a healed sweep the heal is the only change.
- **Per-cell switch:** a stress cell can turn the heal off. `HEAL.txt` holds `off`, or the gcheal path and sha that ran. Healed
  sweeps keep their raw reads in `reads/raw/`.

Baselines at caller R99 (tralala `71bc726`):

| Set | gate 1, tralala (EH) intermediate / normal | gate 5 ok, tralala | gate 5 ok, EH | tralala PASS right / wrong, all arms |
|---|---|---|---|---|
| tune | 0.845 (0.817) / 0.862 (0.874) | 326/388 = 0.84 | 206/424 = 0.49 | 375 / 2 |
| heldout (sealed, pooled) | PASS | 330/388 = 0.85 | 205/424 = 0.48 | 374 / 3 |

Gate 1 is the exact share on comparable normal and intermediate genotypes (>= EH - 0.02 or >= 0.80). PASS is FILTER
PASS at GQ >= 15; a PASS call is right when its allele units are exact. The PASS column counts
tralala_caller over both arms of the set (reseq2 and the native_basic short-read control). On v5 tune R99 has 0 wrong
PASS calls on the reseq2 arm (215 right). Its 2 wrong calls are ±1 on the native_basic arm (FXS 24/41 called 24/42 at
GQ 15, GLS 21/40 called 21/39 at GQ 18): the long allele was enclosable but got no enclosing read in either sweep. v4
tune had 7, but on other seeds, so this is not an A/B. The matched A/B is the gcab cell
(`docs/proposals/gc-run-damage.md`): GC-rich wrong PASS 2 -> 0, no right PASS lost.

### v5.1: stutter molecules healed too (2026-11-18)

v5.0 missed ReSeq2's PCR stutter molecules (manifest `molecule = stutter:...`), whose share grows with allele length:
about 65 % of the fragments of a 500-unit TBX1 allele. `gcheal` reads them on their stutter haplotype since #139. v5.1
is the reseq2 arm of v5.0, with the same genotypes and raw reads, healed again with that version (`HEAL.txt` records
its sha). v5.0 stays frozen; v5.1 is the reference for caller rungs from R103 on.

- **R99, v5.0 -> v5.1 (A/B, tralala_caller, reseq2 arm):** PASS calls are unchanged (tune 215 right, 0 wrong). Exact
  calls over all 618 tune rows go 244 -> 245. Gate 5 ok goes 326 -> 324 (tune) and 330 -> 331 (heldout, pooled).
  GC-rich long alleles grow modestly, e.g. the called size of a 500-unit TBX1 allele goes 222 -> 257. The stutter
  damage was real but minor.
- **Most of the GC-rich long-allele undersizing came from the caller.** Its pool of in-repeat (IRR) read pairs dropped
  clean reads that mix several alanine (GCN) codons. This was found by comparing truth IRR pairs with the caller's
  counts, and fixed in R103 (tralala `e21190b`).

| v5.1 | gate 1 verdict, R99 and R103 | gate 5 ok, R99 -> R103 | PASS right / wrong, R103 (reseq2 arm) |
|---|---|---|---|
| tune | PASS | 324 -> 333 / 388 | 215 / 0 |
| heldout (sealed) | PASS | 331 -> 338 / 388 | 217 / 2 |

### v5.2: GC-rich fragment ends thinned (2026-11-18)

ReSeq2 also places about 27 % too many fragment ends inside repeat tracts with G+C >= 0.85 (#142). The measure is
read-start density per bp in the tract over its flanks: 1.19 in the sim, against 0.91 (HG002) and 0.94 (CHM1/CHM13) in
real 30x data. `tools/gcthin.py` drops each fragment (stutter molecules included) with an end in a locus tract whose
G+C, on the base haplotype, is >= 0.85, with p = 0.23 decided per read name. AT-rich and mid-GC tracts sit within the
real spread and are left alone; real AT-rich tracts genuinely over-start (1.3-1.5), which is a caller matter.

v5.2 is v5.1 (tune and the sealed held-out set) with gcthin run on every reseq2 sweep (user decision: two real samples
are enough calibration for a default). It is a new set, so v5.0 and v5.1 stay frozen; v5.2 is the reference for caller
rungs from R108 on.

- **What is thinned:** 269 of 618 sweeps per set have such a tract; about 2.5k fragments are dropped per set. gcthin
  reads the GC-healed FASTQs, and the cell's aligner reruns on the thinned ones. `HEAL.txt` records both tools' shas.
- **Multi-locus sweeps:** both tools take `--reads DIR`, so heal and thin chain one locus after another (each step
  reads the previous step's FASTQs; the manifest is always the sweep's own), then the aligner runs once.
- **Referee audits:**
  - `tools/collapse.py SET BASE NEW` lists het -> hom call changes between two caller tags. LOST = a true het collapsed,
    LOST_EXP = an expansion collapsed to normal, FIXED = a false het removed. Sealed sets print counts only.
  - `tools/irrtruth.py LOCUS SWEEP...` counts the true in-repeat fragments (paired, anchored) of the locus's longest
    haplotype, stutter molecules included, for comparison with a caller's IRR counts.
  - `tools/poolsrc.py SWEEP CAG,GCA,...` traces read pairs with both mates in repeats of a motif family to their source
    locus. It checks for pool leaks in multi-locus BAMs, such as an expanded GCN tract feeding the CAG pool of an
    expanded HTT (2026-11-19).
  - `tools/mccheck.py BASE NEW SET...` scores a caller's MC (per-motif unit counts) at compound loci against the truth
    chains and lists rows whose MC changes between two tags. Short-read scoring ignores MC, but the VCF still ships it.
  - `tools/expcard.py TAG SET...` compares expansions only against ExpansionHunter, per set and motif class: band,
    missed/false pathogenic, median abs/signed error, within 10 %, REPCI, PASS.
  - `tools/colid.py BASE NEW IGNORE SET...` lists the calls.tsv columns that differ between two tags.
  - `tools/thinchk.py BASE NEW SET...` audits a GQ cap: every gq/str_flags change must be a THIN_PM1 ±1 het, capped to
    15 or only flagged.
- **Check:** after thinning, the GC >= 0.85 ratio is 0.96, within the pooled-bin noise (about ±10 %) of the real
  0.91-0.94.
- **Effect (R103, v5.1 -> v5.2 tune):** GC-rich expansions get fewer in-repeat pairs and are sized lower (e.g. the
  called size of a 500-unit TBX1 allele goes 329 -> 248). Gate 5 ok drops 333 -> 315 of 388; PASS right 215 -> 214,
  wrong 0. This is the realistic difficulty, not a caller regression.

### Fragment-GC curve (#154, 2026-11-19)

gcthin fixes fragment ends inside GC-rich tracts, but ReSeq2's coverage of GC-rich fragments as a whole is still too
high. Observed/expected aligned proper-pair fragments per fragment-GC bin, on the same 69 locus windows:

| fragment GC | sim (multi2 x 12, raw) | HG002 NovaSeq | CHM1/CHM13 HiSeq X |
|---|---|---|---|
| 0.70-0.75 | 1.32 | 1.14 | 0.85 |
| 0.75-0.80 | 1.37 | 0.97 | 0.76 |
| 0.80-0.85 | 1.21 | 0.74 | 0.54 |
| 0.85-0.90 | 1.06 | 0.77 | 0.64 |

Real genomes hold almost no fragments at GC >= 0.90 (0-10 in 50 Mb), so that range cannot be calibrated on real data.
`tools/gcbias.py SWEEP OUT [--reads DIR] [--curve hg002|chm] [--ref FASTA]` keeps each fragment with w = real/sim of its GC bin (made
non-increasing, 1 below 0.50; GC >= 0.90 holds the 0.85-0.90 weight), deterministic per read name. It chains after
gcheal like gcthin. Opt-in; existing sets are unchanged.

Baselines on v5.2 (reseq2 arm):

| v5.2 | gate 1 verdict, R103 | gate 5 ok, R103 | gate 5 ok, EH (same run) | PASS right / wrong, R103 |
|---|---|---|---|---|
| tune | PASS | 315 / 388 | 205 / 424 | 214 / 0 |
| heldout (sealed, pooled) | PASS | 317 / 388 | 201 / 424 | 216 / 2 |

## Targeted acceptance cells (2026-11-17/18)

Small cells that each test one failure mode. The generators are cluster scripts (<GATE_HPC> `bin2/`); each takes the v4 tune
30x config of a locus as its template (v4 library, reseq2) and rewrites only the seed, coverage and `locus.0.haplotype`
sweep; seeds are the base plus the config index. Calls are ExpansionHunter plus the caller builds under test. The v4
ReSeq2 reads are 2 x 151 bp, so a read with 12 bp of flank on each side encloses at most 127 bp; the cell designs use
150/unit as their nominal read-length point. Sealed cells (path part `_ho`) report gate lines or pooled counts only.

| Cell | Design | Seeds | Tests |
|---|---|---|---|
| `deep_ho` (sealed) | 9 loci (SCA3, DRPLA, FRAXE, FXS, C9, FRDA, DM1, SCA10, SCA36), long allele = 150/unit + {-4..+6}, 100x and 300x, 3 seeds (594 sweeps) | 20262900+ | high-depth GQ calibration near the read length |
| `deepedge` | open twin of `deep_ho` (same 9 loci and design, fresh seeds) | 20263100+ | sizing vs ExpansionHunter at the read-length edge, per locus and distance |
| `mosfrac` | 5 loci, copy 2 a mosaic of a longer clone at cell fraction 0.05, 0.1, 0.25, 0.5, 0.75 and 1.0 (a germline het), 30x and 100x, 3 seeds (180 sweeps) | 20263300+ | minority clones called as germline hets; truth is the modal genotype (f = 0.5 is a tie) |
| `drplaseeds` | DRPLA only, as `deepedge`, 300x, 10 seeds (110 sweeps) | 20263500+ | resolves 3-seed noise on one deepedge cell |
| `grossedge` | C9 13/{22..26} and FXS 24/{38..44}, 30x, 10 seeds (120 sweeps) | 20263700+ | gross wrong PASS at the read edge (het called hom; unenclosed long sized short) |

Findings that shaped the caller work:

- deepedge: this cell measures flanking/IRR sizing, because almost no long allele is enclosed. At most 127 bp fits, and
  only the hexamer loci's -4 point (126 bp) does. Truth-placement checks found that the simulator's anchored in-repeat
  fragments follow geometry, with no GC-specific dropout. Of their in-repeat mates, 97-100 % map to off-target tracts,
  nearly all in the caller's sink list. Those scripts assumed 150 bp reads; the 1 bp shift does not change the result.
- mosfrac: at 30x a 25 % clone is not separable from a germline het (the caller's mosaic-vs-het log-likelihood gap,
  summed over all fragment classes, is about 3 nats, inside the germline-het range); at 100x it is. ExpansionHunter
  reports the 25 % clone as a het in 10-13 of 15 cases.
- drplaseeds: with 10 seeds the deepedge DRPLA 300x "regression" reversed (exact 66/110 -> 73/110, ExpansionHunter 62/110).
- grossedge: the two gross rows it targets did not recur (0/50 C9 and 0/70 FXS wrong PASS; 95 % upper bounds about
  1 in 17 and 1 in 23); at C9 24-26 units ExpansionHunter's extra exact calls carry 4-7 unit CIs, as wide as its wrong ones.
