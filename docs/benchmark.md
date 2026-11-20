# Benchmark: ExpansionHunter against truth.vcf

`tools/bench.py` checks tralala end to end with a real STR caller. It runs ExpansionHunter on a run's
aligned BAMs with the run's own `catalogs/expansionhunter.json`, joins the calls to `truth.vcf` on the
locus id and compares repeat counts as unphased multisets. TRGT runs only as v0.5.0, the last
release under its BSD-style licence (issue #4, [below](#trgt-v050-hg38-hifi)).

```sh
# local: run dirs or sweep dirs (sweep.tsv) whose library aligns (align = { native_basic = "bwa_mem" })
make bench RUNS=out/sweep REF=/data/ref/hg38.fa        # -> bench.tsv + per-locus summary on stdout

# one pack by hand
python3 -I tools/bench.py config packs/SCA7_ATXN7/pack.json --build hg38 --fasta hg38.fa --align genome --out d/run.toml
tralala simulate d/run.toml --adapters adapters
python3 -I tools/bench.py call d/out --reference hg38.fa --tsv d/calls.tsv
python3 -I tools/bench.py summary */calls.tsv

# SLURM: one array task per pack (tralala, ExpansionHunter, bwa, samtools on PATH)
BENCH_SBATCH="-p short" scripts/bench-slurm.sh WORK hg38.fa hg38 packs/*/pack.json

# long reads: PBSIM3 HiFi + ONT, minimap2 (adapters copy with the PBSIM3 model paths set)
python3 -I tools/bench.py config packs/SCA7_ATXN7/pack.json --build hg38 --fasta hg38.fa --reads long --threads 1 --out d/run.toml
tralala simulate d/run.toml --adapters my-adapters
python3 -I tools/bench.py call d/out --caller longtr --reference hg38.fa --tsv d/calls.longtr.tsv   # or straglr, strkit, trgt (HiFi BAMs only)

# ReSeq2 short reads (+ random flank SNPs); writes d/adapters/ with the profile paths set.
# Default profile: trained on HG002 NovaSeq PCR-free (tools/train-reseq-profile.sh, see "ReSeq2 profile" below)
python3 -I tools/bench.py config packs/SCA7_ATXN7/pack.json --build hg38 --fasta hg38.fa --align genome \
  --reads short-reseq --reseq-profile /models/HG002-NovaSeq-PCRfree-4c.reseq --snps-per-kb 1 --out d/run.toml
tralala simulate d/run.toml --adapters d/adapters
python3 -I tools/bench.py call d/out --reference hg38.fa --tsv d/calls.tsv
python3 -I tools/bench.py summary --by stratum */calls.tsv   # or --by locus (default)
```

### Spike-in into a real background (`call --background`)

```sh
python3 -I tools/bench.py config ... --reads short-reseq --coverage 30 --out d/run.toml   # coverage = BG depth
python3 -I tools/bench.py call d/out --reference hg38.fa --background HG002.30x.bam --tsv d/calls.spike.tsv
```

The method of ExpansionHunter Denovo (Dolzhenko et al. 2020, Methods): simulate around the repeat,
drop the real reads there, merge. `tools/spike.py` takes as windows each truth locus's simulated
span (`truth.json` flank records, i.e. locus ± `flank_bp`) and each paralog interval
(`provenance.json`), removes every background read overlapping a window *by name* (both mates and
supplementary pieces, no orphans), adds the simulated BAM whole, gives every read one read group
(`ID:spike`, `SM` = the `truth.vcf` sample) and writes `bench/<bam>.spike.bam` (sorted, indexed);
plain `call` outputs are kept. The background can be BAM or CRAM (`--reference` decodes it).
Contigs present in both headers must have equal lengths and every window contig must be in both,
otherwise the run stops; extra contigs are fine (an hs38DH background with alts, HLA and decoys
against a no-alt simulation). If the background depth in 5 kb next to a window differs by more than
20 % from the simulated flank depth, a warning names the coverage to pass to `config --coverage`.

Only the background within 10 kb of each window is copied (with mates elsewhere, `samtools view
-P`), not the whole 40 GB genome. That is equivalent for ExpansionHunter 5 in its default seeking
mode: it reads the catalogue region ± `--region-extension-length` (1000 bp) and the catalogue's
`OfftargetRegions` (used only by `RareRepeat` entries), plus mates. tralala's catalogues hold `Repeat`
entries without off-target regions, so EH sees the same reads as on a full merge; a catalogue with
`OfftargetRegions` is a hard error. It stops being equivalent for streaming mode, genome-wide tools
(ExpansionHunter Denovo, which collects IRRs anywhere) or a region extension beyond 10 kb; those
need the full merge (the ponytail in `spike.py`).

`--background-extra BED` widens the subset for callers that rescue mates and sweep sink tracts
(tralala-caller): the BED regions are copied whole (for example the caller's sink BED, chrM and known
pileups such as decoys, rDNA and HSat), plus the background ± 1 kb around every mate outside the
copied regions, for the simulated reads and for the background reads near a locus (two hops). An
expansion's in-repeat reads then align, and their mates land, where bwa puts them in a real genome,
next to real pileups and unrelated pure repeats of the same motif. Without it, a mate-rescue guard or
a sink sweep never meets a pileup on simulated data.

A consequence: with `flank_bp` (2000) larger than EH's extension plus a read, every read EH looks at
comes from the simulation, so EH calls cannot change. Real reads only reach EH when the flank is
shorter than ~1.2 kb or a caller looks further. The real-background effects that remain are reads
from elsewhere mismapped into the window, which the method removes along with the window's own
reads (an EHdn-style limit), and a coverage step at the window edges.

`--reads short-wide` keeps the native simulator but draws real-library template lengths (`native_illumina_pcrfree`:
lognormal, mean 411, sd 177, the HG002 NovaSeq PCR-free profile). Use it, or ReSeq2, whenever a caller sizes alleles
longer than a read from paired inserts: `native_basic`'s 400 ± 50 hides that bias (caller ws-29: EIF4A3 10/10 called
8/8 only under wide fragments). `--reads short-reseq` replaces `native_basic` with ReSeq2 (`align = { reseq2 = "bwa_mem_markdup" }`: ReSeq2's
duplicate families flagged 0x400, as in a real pipeline; sets frozen before 2026-11-16, v1-v3, used `bwa_mem`). It needs
`--reseq-profile P.reseq` with `P.reseq.ipf` next to it; `config` copies `adapters/` to
`<config dir>/adapters/` with `reseq2.toml`'s `params` set to both, and that copy is what `simulate
--adapters` takes (`scripts/bench-slurm.sh` picks it up when present). `--snps-per-kb X`
adds `[emit] snps = { random_per_kb = X, region = "flanks" }`; the default 0 writes the same config as
before. Besides the columns below, `call` writes tolerant metrics against truth `REPCN`, per sorted
allele: `within1` (|call - truth| <= 1), `within5pct` and `within10pct` (<= max(1, 5 % or 10 % of
truth)), `signed_err` (sum of call - truth), `ci_contains` (ExpansionHunter only: both truth alleles
inside `REPCI`; empty for the long-read callers) and `stratum`, the locus's longer truth allele in bp
(`<=100`, `101-150`, `151-300`, `301-1000`, `>1000`; per-segment rows take their locus's stratum).
`summary` adds `within1_rate` and `within10pct_rate` (`NA` for TSVs from an older `bench.py`).

`config` writes an XX sample with copy 1 sampled from the pack and copy 2 swept over the pack's
length bands (each band's min and finite max, plus twice the highest band min). It sweeps the counted,
variable-length repeat segment with the largest max length. Reads are WGS 30x `native_basic`, paired
2 x 150 bp, 400 bp fragments, with `flank_bp = 2000`, aligned by `bwa_mem`. A pack with no length bands
(MUC1, the motif-gated FAME, CANVAS and SCA37 packs, REGION_ARX) is an error and is not benchmarked.

TSV columns: `truth_repcn` (truth `REPCN`), `al_units` (allele bp / primary motif length, i.e. what a
pure `(motif)*` over the whole interval would hold), `eh_repcn`, `eh_repci`, `exact` (sorted counts
equal), `exact_al_units`, `abs_err` (sum of |truth - call| over the sorted alleles).

## Run of 2026-11-12 (hg38, 62 packs, 373 genotypes)

Cluster: BIH HPC, `short` partition, 4 CPUs and 16 GB per task (genome-mode bwa holds the full hg38
index; MaxRSS was about 10 GB). Each task (one pack, 3 to 10 sweep points) took under a minute.
Tools: tralala 0.1.0 (static musl build), ExpansionHunter 5.0.0, bwa 0.7.18, samtools 1.23 (bioconda).
Reference: GRCh38 no-alt analysis set, genome-mode alignment. Raw outputs stay on the cluster, under
`/data/cephfs-1/work/groups/scholl/users/poppb_c/tralala-bench/hg38/` (`summary.tsv`, `all.tsv`,
`<pack>/calls.tsv`, `<pack>/out/sweep-*/bench/`).

Overall, 205 of 373 genotypes were exact (0.55). Grouped by the longer truth allele:

| Loci | Longer allele | Genotypes | Exact |
|---|---|---|---|
| single repeat segment | ≤ 100 bp | 144 | **144 (1.00)** |
| single repeat segment | 101–140 bp | 58 | 52 (0.90) |
| single repeat segment | > 140 bp (longer than a 150 bp read) | 121 | 8 (0.07) |
| multi-segment or mixed motif (RUNX2, XYLT1, CNBP, HTT, TBP, EIF4A3, PRNP, ATXN8OS) | any | 50 | 1 |

When both alleles fit inside a read, ExpansionHunter recovered every truth genotype exactly. That
covers truth.vcf coordinates, `REPCN`, the catalogue interval and the haplotype assembly on every
single-segment hg38 pack. Errors at more than 140 bp are the caller's limit: no read spans the allele,
and EH's estimate from flanking and in-repeat reads comes with a wide `REPCI`, which usually holds the
truth.

Per locus (`Exact`: exact-match rate; `al_units`: match rate against `al_units`; `Mean abs err` in
repeat units):

| Locus | Genotypes | Exact | al_units | Mean abs err |
|---|---|---|---|---|
| ALS_NIPA1 | 4 | 1.00 | 1.00 | 0.0 |
| BPES_FOXL2 | 3 | 1.00 | 1.00 | 0.0 |
| CCD_RUNX2 | 6 | 0.00 | 0.00 | 19.7 |
| CCHS_PHOX2B | 6 | 0.83 | 0.83 | 1.8 |
| CHNG3_MIR7-2 | 3 | 1.00 | 1.00 | 0.0 |
| CJD_PRNP | 4 | 0.00 | 0.75 | 2.2 |
| DBQD2_XYLT1 | 6 | 0.00 | 0.00 | 50.2 |
| DM1_DMPK | 6 | 0.67 | 0.67 | 0.7 |
| DM2_CNBP | 10 | 0.00 | 0.00 | 35.9 |
| DMD_DMD | 6 | 0.50 | 0.50 | 6.8 |
| DRPLA_ATN1 | 6 | 0.83 | 0.83 | 3.7 |
| EDM1-PSACH_COMP | 6 | 1.00 | 1.00 | 0.0 |
| EIEE1_ARX | 4 | 0.75 | 0.75 | 0.8 |
| EPM1_CSTB | 6 | 0.67 | 0.67 | 7.0 |
| FECD3_TCF4 | 6 | 0.50 | 0.50 | 3.5 |
| FRA12A_DIP2B | 10 | 0.30 | 0.30 | 85.3 |
| FRA2A_AFF3 | 6 | 0.50 | 0.50 | 137.8 |
| FRA7A_ZNF713 | 10 | 0.50 | 0.50 | 142.6 |
| FRAXE_AFF2 | 6 | 0.33 | 0.33 | 83.3 |
| FRAXG_BCLAF3 | 6 | 0.50 | 0.50 | 251.3 |
| FRDA_FXN | 6 | 0.67 | 0.67 | 2.3 |
| FTDALS1_C9orf72 | 6 | 0.67 | 0.67 | 1.0 |
| FXS_FMR1 | 8 | 0.38 | 0.38 | 56.1 |
| GDPAG_GLS | 6 | 0.50 | 0.50 | 396.3 |
| HDL2_JPH3 | 6 | 0.83 | 0.83 | 0.5 |
| HD_HTT | 7 | 0.00 | 0.14 | 17.1 |
| HFG_HOXA13-I | 5 | 0.80 | 0.80 | 2.8 |
| HFG_HOXA13-II | 5 | 1.00 | 1.00 | 0.0 |
| HFG_HOXA13-III | 6 | 0.83 | 0.83 | 1.5 |
| HMNR7_VWA1 | 4 | 1.00 | 1.00 | 0.0 |
| HPE5_ZIC2 | 5 | 0.80 | 0.80 | 0.2 |
| HSAN-VIII_PRDM12 | 6 | 1.00 | 1.00 | 0.0 |
| JBS_CBL | 6 | 0.00 | 0.00 | 36.0 |
| NME_NAXE | 6 | 0.50 | 0.50 | 98.7 |
| OPDM1_LRP12 | 8 | 0.38 | 0.38 | 4.8 |
| OPDM2_GIPC1 | 5 | 0.40 | 0.40 | 6.4 |
| OPDM4_RILPL1 | 6 | 0.50 | 0.50 | 20.3 |
| OPDM5_ABCD3 | 6 | 0.50 | 0.50 | 24.8 |
| OPDM_FAM193B | 8 | 0.00 | 0.00 | 74.2 |
| OPMD_PABPN1 | 3 | 1.00 | 1.00 | 0.0 |
| OPML1_NUTM2B-AS1 | 6 | 0.50 | 0.50 | 50.3 |
| PRTS_ARX | 5 | 1.00 | 1.00 | 0.0 |
| RCPS_EIF4A3 | 5 | 0.00 | 0.00 | 12.6 |
| SBMA_AR | 7 | 0.71 | 0.71 | 1.9 |
| SCA10_ATXN10 | 6 | 0.17 | 0.17 | 506.7 |
| SCA12_PPP2R2B | 9 | 0.56 | 0.56 | 3.9 |
| SCA17_TBP | 6 | 0.00 | 0.00 | 10.0 |
| SCA1_ATXN1 | 6 | 0.83 | 0.83 | 0.8 |
| SCA27B_FGF14 | 6 | 0.00 | 0.00 | 223.0 |
| SCA2_ATXN2 | 7 | 1.00 | 1.00 | 0.0 |
| SCA36_NOP56 | 6 | 0.50 | 0.50 | 402.2 |
| SCA3_ATXN3 | 6 | 0.17 | 0.17 | 5.5 |
| SCA4_ZFHX3 | 6 | 0.67 | 0.67 | 2.3 |
| SCA51_THAP11 | 6 | 0.83 | 0.83 | 2.5 |
| SCA6_CACNA1A | 6 | 1.00 | 1.00 | 0.0 |
| SCA7_ATXN7 | 8 | 0.88 | 0.88 | 0.9 |
| SCA8_ATXN8OS | 6 | 0.17 | 0.17 | 28.5 |
| SCA_EP400 | 6 | 0.50 | 0.50 | 5.2 |
| SPD1_HOXD13 | 5 | 1.00 | 1.00 | 0.0 |
| TOF_TBX1 | 5 | 0.80 | 0.80 | 0.6 |
| VACTERLX_ZIC3 | 4 | 1.00 | 1.00 | 0.0 |
| XLID_SOX3 | 8 | 1.00 | 1.00 | 0.0 |

### Discrepancies

Caller limitations (no tralala bug):
- **Alleles longer than the read** (FRA*, GDPAG, SCA10, SCA27B, SCA36, NME, OPDM*, JBS ...): EH
  underestimates. With 150 bp reads this is expected.
- **101–140 bp alleles** (6 genotypes: EIEE1_ARX 34, FRAXE_AFF2 39, HFG_HOXA13-I/III 44, SBMA_AR
  27/38, SCA4_ZFHX3 46): only a few reads span the allele with flank on both sides. In SBMA_AR
  sweep-0005 (27/38), one read from the 27-CAG haplotype spans the repeat (Poisson mean about 5; read
  names and the manifest checked), so EH called 38/38. For the polyalanine loci the primary motif
  is the chain's start unit (GGC for EIEE1_ARX, whose reference is mostly CGC), so every other GCN
  codon is a mismatch to EH. Short alleles are still called exactly, but EH's call at 100+ bp
  becomes a lower bound.

Catalogue limitations: the EH structure is a single `(primary)*` over the whole interval (a ponytail
in [outputs.md](outputs.md)). With mixed segments it cannot match truth `REPCN`. For CNBP, HTT, TBP and
PRNP, `al_units` often matches and `REPCN` (counted segments only) does not. HTT 26/26 was called 28/37,
because the CCG tail is read as impure CAG.

Tralala defects found by this run (catalogue emission, not truth); status after the run:
1. **Primary motif ignores `counted_segments`.** `emit::motifs` takes the first repeat segment
   (or the first `pathogenic` class). CCD_RUNX2 counts `polyA` (GCN), but the catalogue says
   `(CAA)*`, the first unit of the fixed polyQ segment. EH calls are meaningless there, e.g. truth
   13/4, EH 1/28. RCPS_EIF4A3 takes its motif from the weight-0 pathogenic class (unit C), which no
   default allele contains. Fix: take the primary motif from the counted segments, or emit
   per-segment EH regions (the ponytail's upgrade path).
   **Fixed (726ba1b):** the primary motif comes from `counted_segments` when set (CCD_RUNX2 →
   `(GCG)*`). RCPS_EIF4A3 is unchanged: its 20 bp VNTR units fit a single-motif catalogue poorly.
2. **Patched builds yield an unusable catalogue.** DBQD2_XYLT1 on hg38 patches a 15 bp reference
   interval with 256 bp from T2T, so every simulated allele is a 235–270 bp insertion. EH gets a 15 bp
   `(GCC)*` region and calls one allele as 1 unit. truth.vcf is correct (REF = hg38). The catalogue
   should flag or skip patched loci.
   **Fixed (726ba1b):** patched loci are left out of every catalogue and listed in
   `catalogs/skipped.tsv`.
3. **Symlinked FASTA (usability).** tralala canonicalizes the FASTA path, so in genome mode it looks
   for the bwa index next to the symlink's target, not next to the link. A cluster symlink farm
   (`hg38.fa -> ...fna`, `hg38.fa.bwt -> ...fna.gz.bwt`) fails with "no bwa index". The workaround is
   a real FASTA file next to the linked index files.
   **Fixed (e733165):** reference paths are made absolute without resolving symlinks.

## Rerun at 8009c1c + harness a600b42 (hg38, same packs and seeds)

Built on a compute node (`srun -p short`), outputs in `tralala-bench/hg38-8009c1c/`. The harness
now joins per-segment EH VariantIds (`<locus>_<segment>`) to `truth.json` segment units.

| Locus | Before (locus rows exact) | After (segment rows exact) | Remaining misses |
|---|---|---|---|
| HD_HTT | 0/7 | 13/14 | CAG 80 (240 bp, longer than a read): 78 |
| SCA17_TBP | 0/6 | 8/12 | alleles ≥ 45 units of the y tract; one run where the long y allele drags x to 120 |
| SCA8_ATXN8OS | 1/6 | 7/12 | every `ctg` allele ≥ 48 units (≥ 144 bp) |
| CCD_RUNX2 | 0/6 | 0/6 | see below |
| DBQD2_XYLT1 | 0/6 | skipped (`catalogs/skipped.tsv`) | — |

Every per-segment miss is an allele at or beyond the read length. CCD_RUNX2 still fails:
its tracts are multi-state chains, so EH gets one `(GCG)*` over polyQ + spacer + polyA and its
count is the whole interval (error ≈ polyQ length, 41–48). The fix is the ledger's upgrade path,
per-run EH regions for multi-state chains.
**Fixed after this run (not yet re-benchmarked):** multi-unit tracts get IUPAC-motif segment
regions, CCD_RUNX2 `(CAR)*GAG(GCD)*`, REGION_ARX `(BGC)*<gap>(BGC)*`, DM2_CNBP
`(CAGG)*(CAGA)*(CA)*` (see [outputs.md](outputs.md)).


## Run at 4d8f3a0: hg38 rerun, hg19, T2T (ExpansionHunter) and hg38 long reads

Built on a compute node (`srun -p short`, tralala 0.2.0 at 4d8f3a0); same packs, seeds and
settings as above. Outputs in `tralala-bench/{hg38,hg19,t2t}-4d8f3a0/` and `tralala-bench/hg38-lr/`.
References: hg19 is the UCSC `hg19.fa` with its bwa 0.7.17 index from BIH CUBI static data
(`/data/cephfs-1/work/projects/cubit/current/static_data`), T2T is UCSC `hs1.fa.gz`
(T2T-CHM13v2.0, `chr*` names), indexed with `samtools faidx` and `bwa index` in a SLURM job.
Every `truth.vcf` `REF` (62 loci per build, including the reversed ALS_NIPA1 on hg19 and the
patched DBQD2_XYLT1) equals the build's FASTA (pysam fetch).

### ExpansionHunter per build

`Longer allele` groups locus rows by the longer truth allele; per-segment rows (`<locus>_<segment>`,
now emitted for most packs) are counted on their own. DBQD2_XYLT1 (patched, no catalogue entry)
is a no-call on hg19 and hg38.

| Longer allele | hg38 | hg19 | T2T |
|---|---|---|---|
| ≤ 100 bp | 74/75 | 74/75 | 74/75 |
| 101–140 bp | 32/34 | 32/34 | 32/34 |
| 141–1000 bp | 5/96 | 5/96 | 5/90 |
| > 1000 bp | 0/22 | 0/22 | 0/22 |
| per-segment rows | 165/191 | 165/191 | 174/203 |
| all (exact) | 276/418 | 276/418 | 285/424 |
| all (every allele within max(1 unit, 2 %)) | 289/418 | 289/418 | 299/424 |

T2T differs only at DBQD2_XYLT1, which is patched on hg19/hg38 but not on T2T: there it gets
per-segment regions (`internal` 6/6, `body` 3/6, misses are alleles of 109–220 units).

The three builds agree locus by locus (the same alleles, simulated against each build's flanks):
every miss is an allele longer than ~140 bp (EH's read-length limit, as before), except RCPS_EIF4A3
(20 bp VNTR units, 5/5 called 5/6 on all three builds). No coordinate, reversed-build (ALS_NIPA1 on
hg19, 4/4) or patched-locus error on hg19 or T2T.

4d8f3a0's per-segment IUPAC regions, measured on hg38 (before = the 8009c1c rerun):

| Locus | Before | After (segment rows exact) |
|---|---|---|
| CCD_RUNX2 | 0/6 | polyA 6/6, polyQ 6/6 |
| DM2_CNBP | 0/10 | cctg 5/10, tctg 10/10, tg 10/10 |
| CJD_PRNP | 0/4 | body 3/4 (miss: 11 octarepeats = 264 bp, called 10) |
| CCHS_PHOX2B, EIEE1_ARX, HFG_HOXA13-I/III | 5/6, 3/4, 4/5, 5/6 | all exact |
| HD_HTT, SCA17_TBP, SCA8_ATXN8OS | 13/14, 8/12, 7/12 | unchanged |

Every remaining per-segment miss (26 of 191 rows) is a tract of 45+ units, longer than a read.

### Long reads (hg38): LongTR, straglr, strkit

`config --reads long --threads 1`: PBSIM3 3.0.5 HiFi (10 passes + pbccs 6.4.0) and ONT (QSHMM-ONT-HQ),
30x template coverage, `flank_bp = 2000`, minimap2 2.30 `map-hifi`/`map-ont` in region mode. Callers
(bioconda env, not TRGT): LongTR 1.2 (`--min-mean-qual 0`), straglr 1.5.6 (`--genotype_in_size`),
strkit 0.25.0 (pip; `--respect-ref`). SLURM array, 2 CPUs and 6 GB per pack; a pack took 2–5 min,
MaxRSS 1.7 GB. Delivered depth is lower than 30x: reads are clipped to the ~4 kb haplotype and ccs
drops ZMWs under rq 0.99 (SCA7: 27 HiFi and 35 ONT reads for two haplotypes).

Long-read callers report allele length over the catalogue interval, so they are scored on
`al_units` (allele bp / primary motif length), not `REPCN`. For multi-segment loci (HD_HTT,
CCD_RUNX2, DM2_CNBP, CJD_PRNP ...) `REPCN` counts only `counted_segments` and is never matched (exact
0 everywhere), while LongTR's calls equal `al_units` (CCD_RUNX2: truth `REPCN` 13/4, interval units
28/37, LongTR 28/37). `±1u/2%`: every allele within max(1 unit, 2 %) of `al_units`.

| Caller | Reads | ≤ 100 bp | 101–140 bp | 141–1000 bp | > 1000 bp | All (al_units) | All (±1u/2%) |
|---|---|---|---|---|---|---|---|
| LongTR | HiFi | 142/146 | 56/68 | 71/137 | 2/22 | 271/373 | **363/373** |
| LongTR | ONT | 143/146 | 57/68 | 101/137 | 2/22 | 303/373 | 347/373 |
| straglr | HiFi | 50/146 | 23/68 | 33/137 | 1/22 | 107/373 | 247/373 |
| straglr | ONT | 34/146 | 20/68 | 35/137 | 1/22 | 90/373 | 227/373 |
| strkit | HiFi | 109/145 | 15/68 | 25/132 | 0/22 | 149/367 | 249/367 |
| strkit | ONT | 92/145 | 16/68 | 21/132 | 0/22 | 129/367 | 246/367 |
| strkit, BED start − 1 | HiFi | 129/145 | 22/68 | 29/132 | 0/22 | 180/367 | 313/367 |
| strkit, BED start − 1 | ONT | 113/145 | 27/68 | 22/132 | 0/22 | 162/367 | 301/367 |

LongTR recovers short alleles almost exactly and every long one within 2 %; the haplotype
lengths in `haplotypes.fa` equal 2 × flank + truth `AL` (checked on GDPAG_GLS 4080 bp, FRA2A_AFF3,
SCA10_ATXN10 8000 bp), so the truth is consistent with the sequence the reads come from. Above 140 bp
all callers mostly underestimate (LongTR HiFi: 58 under, 16 over; strkit: 105 under, 7 over), more on
HiFi than ONT: a read-error bias of the simulated reads (deletion-heavy PBSIM3 models, ccs), not of
the truth.

Findings (tralala or its interfaces):
1. **ccs temp-file collision with `threads > 1`.** With `[run] threads = 4`, the two `pbsim3_hifi`
   haplotype jobs of a locus run at once; both ccs processes use prefix `sim`, so they write
   `$TMPDIR/thread.0_0.sim.hifi.bam` and one fails (`BAM merge: Cannot open file
   .../thread.0_0.sim.hifi.bam`, SCA7, copy 2). `threads = 1` works. **Fixed:** every command
   runs with `TMPDIR` = `tralala.tmp/` in its own job directory (docs/adapters.md).
2. **strkit misses insertions at the catalogue start.** minimap2 left-aligns a CAG insertion onto
   or before the padding base, outside the BED interval (SCA7 12/60: 5 of 6 inspected 60-unit HiFi reads
   carry their 145–150 bp insertion just before 1-based 63912685, the padding base; the BED starts at
   0-based 63912685). With tralala's `strkit.bed`,
   strkit counts those reads as the 10-unit reference and calls 10/59; with the start moved 1 bp left
   it calls 12/59. LongTR and straglr add flanks themselves and are unaffected. The interval follows
   STRchive, so this is a catalogue/caller interaction. **Fixed:** `strkit.bed` now starts at the
   padding base (start − 1), as STRchive's own strkit catalogue does for most loci; the
   "BED start − 1" rows above are what that catalogue gives. Other catalogues and `truth.vcf`
   are unchanged (docs/outputs.md).
3. **straglr cannot parse tralala read names.** straglr 1.5.6 splits read names on `:`
   (`tre.py rescue_missed_clipped`), so `tll:<fp>:<hap>:<n>` crashes it on loci with clipped reads
   (FRA12A, FRA2A, FRAXE, C9orf72, FMR1). `bench.py` hands straglr a copy with `_` instead. Upstream
   bug; tralala keeps its read names (documented in docs/outputs.md).

Caller limits (no tralala bug): straglr merges alleles closer than `--min_cluster_d` (10 bp) and
reports one allele, and on mixed-motif loci it measures only the primary-motif run (0 on HD_HTT,
CCD_RUNX2, DM2_CNBP). strkit crashes (`ZeroDivisionError`) when no locus has reads (SCA8_ATXN8OS
sweep-0005 HiFi; the empty DBQD2 catalogue is skipped by `bench.py`).

Not covered: ReSeq2 error profiles, long reads on hg19/T2T, genome-mode minimap2, and the seven
packs without length bands.

## TRGT v0.5.0 (hg38 HiFi)

**Licence and version.** Only TRGT **v0.5.0** is run. It is the last release published under the
repository's `LICENSE.txt`, a BSD-3-Clause-Clear-style licence ("Copyright (c) 2020-2021, Pacific
Biosciences of California, Inc. ... Redistribution and use in source and binary forms, with or without
modification, are permitted (subject to the limitations in the disclaimer below) ... NO EXPRESS OR
IMPLIED LICENSES TO ANY PARTY'S PATENT RIGHTS ARE GRANTED BY THIS LICENSE"), with no restriction on
the kind of input data. Checked on GitHub: tag `v0.5.0` (2023-09-18) is commit eb42ed26, which has
`LICENSE.txt` (sha256 `49c67a3e...2899`). Commit 2b523103 ("Code release", 2023-11-02) replaced it with
the Pacific Biosciences Software License Agreement (`LICENSE.md`), which limits use to data from a PacBio
instrument; v0.7.0 (2023-12-11) and every later release come under that licence and are not run here
(see `.planning/research/07-decisions/licensing-parity-release.md` #4). There is no v0.6.0 release.
Installed from the GitHub release asset `trgt-v0.5.0-linux_x86_64.gz` (sha256 `d16deb99...923a`, a
static binary reporting `trgt 0.5.0-a70fa16`) into its own directory on the cluster
(`tralala-bench/env-trgt/`, with the `LICENSE.txt` from eb42ed26 next to it), not from bioconda and
not into the long-read env. The binary's `--help` says "Research Use Only and not for use in
diagnostic procedures"; v0.5.0's README calls it pre-release software for research use.

**Setup.** `bench.py call --caller trgt` on the existing hg38 long-read runs (`hg38-lr`, same
simulations as the LongTR/straglr/strkit table above; HiFi BAMs only, TRGT is a HiFi caller),
`--karyotype XX`, defaults otherwise. SLURM array, 2 CPUs and 4 GB per pack; a pack took 6–31 s,
MaxRSS 160 MB. Outputs in `tralala-bench/hg38-trgt/` (`agg.md`, `<pack>/calls.trgt.tsv`,
`<pack>/sweep-*/bench/`). Two input adaptations are needed and done by `bench.py`:
- **`STRUC=<TR>` needs TRGT ≥ 0.7.0** (changelog: "Users can now define complex repeats by specifying
  motif sequences in the MOTIFS field and setting STRUC to <`locus_name`>"). v0.5.0 panics on
  tralala's `trgt.bed` (`called Option::unwrap() on a None value, src/label/label_with_hmm.rs:8`), drops
  the locus from the VCF and still exits 0. These results used a `bench.py` rewrite to `(m1)n(m2)n...`
  in `MOTIFS` order; tralala now emits an explicit structure itself (finding 1). `bench.py` still
  fails the call on a worker panic.
- **No `rq` tag.** TRGT discards reads without a HiFi `rq` tag, even with `--min-read-quality 0`
  ("Quality filtered 28 out of 28 reads", SCA7). tralala's HiFi BAMs are minimap2 alignments of the
  ccs FASTQ, so they carry none. For these results `bench.py` added `rq:f:0.99`, the pbccs `--min-rq`
  every read passed; it still does for BAMs without `rq` (finding 2).

TRGT reports allele length `AL` (bp over the catalogue interval), scored as `AL` / primary motif length
against `al_units`, like LongTR. LongTR columns repeat the HiFi rows above.

| Longer allele | LongTR al_units | LongTR ±1u/2% | TRGT al_units | TRGT ±1u/2% |
|---|---|---|---|---|
| ≤ 100 bp | 142/146 | 145/146 | 137/146 | 145/146 |
| 101–140 bp | 56/68 | 67/68 | 48/68 | **68/68** |
| 141–1000 bp | 71/137 | 129/137 | 50/137 | 125/137 |
| > 1000 bp | 2/22 | 22/22 | 0/22 | 22/22 |
| all | **271/373** | **363/373** | 235/373 | 360/373 |

Both no-call the six DBQD2_XYLT1 genotypes (patched build, no catalogue entry). Every other genotype
gets a call. TRGT is within 2 % as often as LongTR but exact less often: of its wrong alleles 142 are
under the truth and 2 over (LongTR HiFi: 85 under, 19 over), mostly by one unit (all 9 TRGT misses at
≤ 100 bp are a single allele 1–2 units short, e.g. SCA7 12/27 called 12/26). This is the same
deletion bias of the simulated HiFi reads noted above, which TRGT's size genotyper follows more
closely. Its `ALLR` interval holds both truth allele lengths in 362 of 367 called genotypes; the 5
exceptions are close alleles split or merged (HD_HTT 37/37 called 36/37, SCA_EP400 39/39 called
38/39, SCA8_ATXN8OS 28/29 called 27/28) and the two SCA10 4000/8000 bp alleles (called 0.5 % and 1.7 % short, `ALLR` ending below the truth).
Per locus TRGT beats LongTR on FRA7A_ZNF713 (7/10 vs 5/10), NME_NAXE (5/6 vs 3/6) and DMD_DMD, and
is behind on FRA12A_DIP2B (3/10 vs 9/10), SCA3_ATXN3 (1/6 vs 5/6), SCA12_PPP2R2B and SCA7_ATXN7.
Multi-segment loci (CCD_RUNX2, HD_HTT, DM2_CNBP ...) never match `REPCN` (counted segments only), as for
every long-read caller; CCD_RUNX2 matches `al_units` 6/6.

Findings (tralala or its interfaces):
1. **`trgt.bed` was TRGT ≥ 0.7.0 syntax.** With v0.5.0, the only release whose licence allows
   simulated data, `STRUC=<TR>` crashed per locus without failing the run. Fixed: `trgt.bed` now
   carries the explicit `(motif)n...` structure from the pack segments (docs/outputs.md), which
   v0.5.0 parses and current TRGT ignores. Checked at 5cfb408 (`trgt-check-5cfb408/`): v0.5.0
   accepts the emitted lines for HD_HTT, CCD_RUNX2 (IUPAC `(CAR)nGAG(GCD)n`), DM2_CNBP and SCA7
   with no crash or no-call, and their scores equal the earlier harness-rewrite run exactly.
2. **HiFi BAMs lacked `rq`.** Real HiFi BAMs (ccs BAM, pbmm2) carry `rq`; TRGT and other PacBio
   tools filter on it. Fixed: `pbsim3_hifi` now has ccs write BAM and `samtools fastq -T rq` turn it
   into FASTQ with `rq:f:<rq>` as a header comment, tralala keeps SAM-tag comments, and
   `minimap2_hifi` copies them into the alignment (`-y`); see docs/adapters.md. The other ccs tags
   (`np`, `ec`, ...) are still dropped.

No truth or coordinate issue: for SCA7 23/33 TRGT's `AL` (69,99) equals truth `AL` exactly, so
`trgt.bed` intervals and truth lengths agree; the misses are within `ALLR` and in one direction.

## Read realism: ReSeq2 vs native_basic (2026-11-13, issue #58)

Same 64 hg38 packs and sweeps as above, ExpansionHunter 5.0.0, tralala 0.3.0 (11eedbe), three seeds
(`--seed 1/2/3`), so 1,287 genotypes per arm. Arms: `native_basic` (uniform fragments, substitutions
only, Q30), and `reseq2` 2.0.3 with the `Hs-Nova-TruSeq` profile (errors, qualities, GC and fragment
bias learned from a real NovaSeq run). A third arm, ReSeq2 plus 1 random flank SNP per kb (seed 1
only), changed nothing for EH, which does not phase. Outputs: `tralala-bench/r58-*`.

| Longer allele | n | native exact / ±1 / ±10 % | ReSeq2 exact / ±1 / ±10 % |
|---|---|---|---|
| ≤ 100 bp | 450 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 |
| 101–150 bp | 298 | 0.87 / 0.92 / 0.99 | 0.85 / 0.90 / 0.98 |
| 151–300 bp | 270 | 0.38 / 0.47 / 0.69 | 0.38 / 0.46 / 0.69 |
| 301–1000 bp | 203 | 0.11 / 0.13 / 0.27 | 0.10 / 0.12 / 0.18 |
| > 1000 bp | 66 | 0 / 0 / 0 | 0 / 0 / 0 |

- Realistic sequencing errors barely move exact calls; read length still dominates.
- ReSeq2 hurts long-allele sizing, and mostly at 100 % GC motifs (CGG/CCG/GGC, GGGGCC): per locus
  (alleles > 100 bp), ±10 % got worse in 11 GC-only loci and better in 1 (20 unchanged), vs 12 worse
  and 9 better for the other motifs. That is the learned GC coverage bias, the effect EH's authors saw
  for FMR1 in real PCR WGS. Use ReSeq2 (`--reads short-reseq`) for short-read benchmarks.
- Not modelled yet: genome-wide background reads (#60); PCR/PCR-free stutter and GC presets (#61)
  exist but are provisional and were not used here; the
  sim-vs-real twin comparison (#59) will say how much of the real gap remains.

## Spike-in smoke into HG002 (2026-11-13, issue #60)

`call --background` on the seed-1 ReSeq2 runs of three packs (`r58-reseq`, 30x, `flank_bp` 2000),
background HG002 NovaSeq PCR-free 30x (Google DeepVariant case study, bwa 0.7.17 on hs38DH, 3,366
contigs; md5 checked). ExpansionHunter 5.0.0, samtools 1.23. Outputs: `tralala-bench/spike60/`.
Spiking took 7–9 s per pack of 6–8 BAMs (MaxRSS 32 MB); per window 566–1,251 background records
were removed and 761–1,021 simulated ones added.

| Pack | Genotypes | Plain = spiked (REPCN, REPCI) | `--region-extension-length 3000`: REPCN plain = spiked |
|---|---|---|---|
| SCA7_ATXN7 | 8 | 8/8 | 8/8 (REPCI narrower by 2 units at 12/74) |
| FXS_FMR1 | 8 | 8/8 | 8/8 (REPCI narrower by 1–4 units for alleles ≥ 45) |
| FTDALS1_C9orf72 | 6 | 6/6 | 6/6 (REPCI narrower by 2–4 units at 6/31, 2/62) |

- With the default extension every EH output is identical, as the read-selection argument above
  predicts. With a 3 kb extension EH reaches past the 2 kb window: its `LC` (locus coverage) goes
  from about 20x (plain: no reads outside the window) to 28–32x (spiked), and the CIs of long alleles
  narrow slightly; no repeat count changes.
- Coverage warnings: FXS_FMR1 on chrX, HG002 is XY (14.6x background) while the bench sample is XX at
  30x; SCA7 sweep-0000 had a 40.6x simulated flank against 29.8x. Simulate X loci at the background's
  X depth (or an XY sample) for a matched spike-in.
- Orphans: 3–9 background names per spiked BAM keep one primary mate, all far from the loci (a
  supplementary piece in the padded region pulls its primary's mate in, but not the other primary).
  EH never looks there.

Spike-in is therefore a no-op for EH at the bench defaults; it matters for callers or settings that read
outside the simulated window, and is the base for the genome-wide variant (streaming EH, EHdn).

## Sim-vs-real read realism (`tools/realism.py`, 2026-11-13, issue #59)

`tools/realism.py` compares a real and a simulated BAM/CRAM over the repeat loci of a BED (chrom, start0,
end, name), per locus and pooled. It needs only `samtools` on PATH (text output, no pysam):

```bash
python3 -I tools/realism.py --bed loci.bed --real real.bam --sim run1.bam --sim run2.bam \
    [--real2 other_real.bam] [--reference hg38.fa] [--window 1500] --tsv realism.tsv
```

Each locus is read as repeat ± `--window`, primary alignments only (no duplicates). Several `--sim` files form
one sample and should cover different loci (one run per pack): depths add up. Metrics: read length, insert
size, MAPQ, soft clips, mismatch and indel rate per read on `flank` reads (none within 50 bp of the repeat,
genotype-independent) and inside the repeat (genotype-dependent), a stutter proxy (spanning reads' repeat
length vs the nearer of the locus's two commonest lengths), flank depth, repeat/flank depth ratio, normalized
depth per reference-GC bin (`--reference`), and for targeted data the on-target fraction and the share of reads
starting or ending within 50 bp of the commonest start or end (Cas9 cut sites give fixed ends). Distances
follow pulsar-sim's gates: KS and W1/IQR (≤ 0.10 each) for continuous, JSD (≤ 0.02 bits) for categorical. The
`floor` column is the same distance between two real runs (`--real2`) or two read-name halves of the real data.

HG002 NovaSeq PCR-free 30x (bwa on hs38DH) against the seed-1 `sweep-0000` run of each of the 64 hg38 packs
(`r58-reseq`, 30x XX, `flank_bp` 2000; 45,449 real and 51,272 simulated reads, window 1500 bp), pooled:

| Metric | Real | ReSeq2 | native_basic | ReSeq2 distance (floor) |
|---|---|---|---|---|
| insert size, median | 377 | 514 | 401 | KS 0.42, W1/IQR 0.51 (0.012) |
| flank reads with 0 / 1 / 2 / ≥3 mismatches | .74/.15/.05/.07 | .80/.11/.03/.06 | .86/.13/.01/.00 | KS 0.056 on rate (0.005) |
| flank reads soft-clipped | 4.6 % | 2.4 % | 0.1 % | JSD 0.0026 (0.0000) |
| flank MAPQ 0 / 60 | 1.2 % / 96.0 % | 0.6 % / 97.7 % | 0.5 % / 97.8 % | JSD 0.0044 (0.0001) |
| norm. depth, GC < 0.35 / ≥ 0.65 | 0.97 / 1.01 | 0.99 / 1.01 | 1.00 / 1.00 | KS 0.08 / 0.07 (0.06–0.10 / 0.04–0.05) |
| read length | 151 | 151 | 150 | 0 |
| spanning-read length off the mode | 2.0 % | 3.9 % | – | JSD 0.007 (0.0006) |
| repeat/flank depth ratio, median over loci | 0.96 | 0.82 | 0.82 | genotype-dependent |
| mismatch rate inside the repeat | | | | KS 0.23 (0.014), genotype-dependent |

Ranked genotype-independent gaps (ReSeq2 arm):

1. **Insert size.** The `Hs-Nova-TruSeq` profile gives fragments ~135 bp longer than this NovaSeq PCR-free
   library (median 514 vs 377); per locus the same. This is the largest gap by far and matters for EH (more
   spanning pairs and IRR mates); fit a fragment-length profile to the target library or expose a
   fragment-length override for ReSeq2.
2. **Missing germline variation in the flanks.** Real flank reads carry more single mismatches (15 % vs 11 %):
   HG002's SNPs (~1 per kb) are absent from the simulated haplotypes. The `r58-reseq-snp` arm adds them.
3. **Soft clips and MAPQ 0.** Real data have twice the soft-clipped and MAPQ-0 reads: genome-wide reads
   (paralogs, adapters, chimeras) that a window-only simulation cannot produce; spike-in (#60) carries them.
4. **GC-depth** is near the split-half floor; native_basic is flat (1.00 in every bin), ReSeq2 is closer to real.

ReSeq2 fixes native_basic's error profile (mismatches per read JSD 0.0037 vs 0.042, soft clips, read length).
Caveats: HG002 is XY, the simulated sample XX, so flank depth at chrX loci differs 2x; the three HOXA13 packs
and the two ARX packs share a locus, so their simulated depths add up (2–3x). Genotypes differ (sweep alleles vs
HG002), so `*_in_repeat`, the repeat/flank depth ratio and spanning-read metrics are not like-for-like.
Outputs: `tralala-bench/realism/` (`hg002_illumina_vs_r58_{reseq,native}.tsv`).

### ReSeq2 profile trained on HG002 (default for short-read benchmarks, 2026-11-13)

`tools/train-reseq-profile.sh BAM REF.fa OUT_DIR NAME [CONTIG...]` learns a profile (`NAME.reseq` + `.ipf`)
from a real paired-end BAM: by default chr19–chr22 (GC-rich chr19/chr22, AT-richer chr20/chr21) of the HG002
NovaSeq PCR-free 30x BAM above (51.5 M reads; pairs with both mates on those contigs), ReSeq2 2.0.3
`--statsOnly`, then `--stopAfterEstimation` to fit the `.ipf` (~2.9 h on 16 threads). The profile comes from
a public reference sample's reads: keep it with the data, never commit it. Pass it as
`--reseq-profile .../HG002-NovaSeq-PCRfree-4c.reseq`.

Same 64 packs, seed 1, genotypes and harness as above, only the profile changed: stock `Hs-Nova-TruSeq`,
HG002 on chr20 + chr21 (2c), HG002 on chr19–chr22 (4c). The stock arm rerun with the 2c build (ff4ce21) and
the 4c build (141c2f5) reproduced every realism row of `r58-reseq`, and both reruns give identical EH calls. Pooled, `sweep-0000` per
pack, HG002 real vs sim (distance KS / W1÷IQR or JSD; floor in brackets):

| Metric | Real | Stock | HG002 2c | HG002 4c | Distance stock / 2c / 4c (floor) |
|---|---|---|---|---|---|
| insert size, median | 377 | 514 | 374 | 377 | KS 0.42 / 0.019 / **0.013** (0.012): fail / pass / pass |
| flank mismatch rate | | | | | KS .056 / .049 / .038, W1 .122 / .075 / .099 (.005/.017): fail / pass / pass |
| flank reads soft-clipped | 4.6 % | 2.4 % | 3.6 % | 4.0 % | JSD .0026 / .0005 / .0002 |
| spanning reads off the modal length | 2.0 % | 3.9 % | 3.4 % | 2.8 % | JSD .0071 / .0016 / .0007 (.0006) |
| repeat/flank depth ratio, median over loci | 0.96 | 0.82 | 0.90 | 0.90 | KS .25 / .125 / .14 (genotype-dependent) |
| flank reads with ≥ 1 indel | 2.5 % | 2.1 % | 3.3 % | 3.1 % | JSD .0002 / .0004 / .0002 (all pass) |
| **norm. depth, GC < 0.35** | 0.97 | 0.99 | 0.93 | 0.97 | KS .085 / .148 / .072: fail / fail / **pass** |
| **GC 0.35–0.45** | 0.96 | 0.97 | 0.94 | 0.96 | KS .082 / .086 / .051, W1 .088 / .125 / .080: pass / fail / **pass** |
| **GC 0.45–0.55** | 0.99 | 0.98 | 0.96 | 0.95 | KS .072 / .114 / .147: pass / fail / fail |
| **GC 0.55–0.65** | 1.01 | 0.99 | 1.00 | 0.98 | W1 .136 / .091 / .153: fail / pass / fail |
| **GC ≥ 0.65** | 1.01 | 1.01 | 1.08 | 1.07 | W1 .130 / .272 / .213: fail in all three |
| pooled gates passed | | 16 / 26 | 17 / 26 | **18 / 26** | per-locus failing rows 567 / 536 / 536 |

Genome-wide the library's inserts are broad and right-skewed: real HG002 proper pairs (`samtools stats`, chr20:10–15 Mb,
495,590 pairs) have mean 411, SD 168, median 377, p99 875 bp, and the benchmark's reseq2 BAMs (30 sr/diverse hg38 runs,
2026-11-15) mean 398, SD 164, median 366, p99 846. native_basic (SD 51) overstates spanning-pair evidence and is an
upper bound, not a realism arm.

Insert size, the largest gap, is gone with either HG002 profile (per locus 62 / 17 / 15 fails); flank
errors, soft clips and stutter-like spanning-length noise move to real, 4c closest. GC is the remaining
cost: 4c fixes the AT-rich bins (< 0.45 both pass, real-like depth), but coverage still sags at GC
0.45–0.65 and rises ~7 % at ≥ 0.65, where the stock profile stays nearer real. Summed over the five bins
the KS is .38 (stock), .57 (2c), .48 (4c). ExpansionHunter accuracy is about the same (seed 1, 429
genotypes, exact stock / 2c / 4c): ≤ 100 bp 1.00 / 0.98 / 0.99, 101–150 0.86 / 0.89 / 0.88, 151–300
0.40 / 0.42 / 0.39, 301–1000 0.12 / 0.10 / 0.12, > 1000 0 / 0 / 0; within ±10 %: 1.00/0.99/0.99,
0.97/0.99/0.99, 0.67/0.69/0.69, 0.18/0.18/0.19. The 4c HG002 profile is the default for short-read
benchmarks; on a SLURM cluster run ReSeq2 2.0.3 (bioconda) off ivybridge nodes, where it dies with SIGILL.
Outputs: `tralala-bench/r58-reseq-{hg002-4c,hg002,stockcur,stockmain}`,
`realism/hg002_illumina_vs_r58_reseq_{hg002_4c,hg002,stockcur,stockmain}.tsv`.

Targeted reference for the `cas9` library (PacBio PureTarget repeat expansion panel, public HG002 Revio 48-plex,
20 targets, all reads aligned with minimap2 map-hifi; barcode bc2001 vs bc2002, floor bc2003): 19 % of mapped
reads on target (± 5 kb), 99 % of target reads start and end within 50 bp of the per-target modal cut site,
read length median 4.07 kb, 13 % of spanning HiFi reads off the modal repeat length (stutter plus error). All
replicate distances sit at the replicate floor, so the tool's own noise is small at ~5,000 reads.

Validation of `cas9` `both_ends` (`docs/examples/puretarget_cas9.toml`, `docs/examples/puretarget_cuts_hg38.bed`;
all 20 PureTarget targets exist as hg38 packs, XY, `reads = 6000` → 5,552 mapped primary HiFi reads, `pbsim3_hifi`
+ `ccs` + `minimap2 -ax map-hifi --MD`, `--window 5000`, `bc2001` real vs `bc2002` floor): PacBio's panel BED
records only the short repeat intervals, not the crRNA cut sites, so cut coordinates were taken from the modal
alignment start and end of `bc2001` on-target reads (794–3,574 bp into the flanks), with `off_target_fraction =
0.81` and `off_target_length = { mean = 7208.0, sd = 5569.0 }` fitted to `bc2001`'s 18,304 primary off-target
reads:

| Metric | Real (`bc2001`) | Sim (`cas9` + `pbsim3_hifi`) | Distance (`bc2002` floor) |
|---|---|---|---|
| `on_target_frac` (of `idxstats` mapped; primary) | 18.9 % (23.1 %) | 18.4 % (19.3 %) | – |
| `per_locus_fixed_start_frac` / `fixed_end_frac`, median | 0.995 / 0.994 | 1.000 / 1.000 | KS 0.85 / 0.70 (0.35 / 0.35) |
| on-target `read_length`, median (IQR) | 4,070 bp (546) | 4,073 bp (430) | KS 0.055, W1/IQR 0.135 (0.011 / 0.041) |
| off-target read length, median (mean, IQR) | 5,391 bp (7,208, 6,097) | 7,831 bp (8,191, 6,669) | normal vs right-skewed tail |
| `mapq_repeat` 60+ / `softclipped_repeat` | 100 % / 3.0 % | 100 % / 10.1 % | JSD 0.0000 / 0.0158 (0.0000 / 0.0002) |
| `indel_rate_in_repeat` / `mismatch_rate_in_repeat`, median | 0.0143 / 0 | 0.0152 / 0 | KS 0.164 / 0.141 (0.007 / 0.013) |
| spanning reads at modal repeat length (`0 / 1–2 / 3–5 / ≥6` bp) | .87/.06/.05/.03 | .66/.12/.11/.11 | JSD 0.048 (0.0001) |
| off-target mismatch / indel rate per bp, mean (median) | 3.0e-3 (8.2e-4) / 9.3e-4 (4.9e-4) | 3.3e-4 (7.0e-5) / 4.9e-3 (2.9e-3) | SNPs absent; Sequel vs Revio model |

Remaining gaps: `MoleculeLength` is a symmetric Gaussian (resampled ≥ 100 bp), raising the off-target median over
the right-skewed real distribution; `both_ends` omits the ~0.5 % sheared background around targets; off-target
windows carry no germline SNPs; and `ERRHMM-SEQUEL.model` + 10-pass `ccs` leaves ~5× higher 1-bp indel rates than
Revio chemistry.

## Short-read callers on the diverse set (2026-11-13)

GangSTR 2.5.0, HipSTR 0.7, STRling 0.6.0, ExpansionHunter Denovo 0.9.0, ScatTR 0.2.2 and adVNTR 1.5.0 next to
ExpansionHunter 5.0.0 (`bench.py call --caller ...`, conversions in `tools/callers_short.py`), on the `diverse` set
(`tools/diverse.py`: 71 packs, genotype strata, allele classes, XY, somatic, 15/30/60x, hg19/T2T subset; 1,048
genotypes). Set, installs, licences, conventions, the other arms and the full discussion:
[benchmark-short.md](benchmark-short.md). ReSeq2 HG002 profile, hg38, XX, 30x; each cell is exact / within
max(1 unit, 10 %) / mean signed error in units (no-calls), against `al_units` (EH: truth `REPCN`, per segment). ScatTR, STRling
and EHdn are sized on the longer allele only; adVNTR runs on the four VNTR packs with a model (24 genotypes).

| Genotypes (longer allele) | n | ExpansionHunter | GangSTR | HipSTR | adVNTR | ScatTR | STRling | EHdn |
|---|---|---|---|---|---|---|---|---|
| normal + intermediate + exp_in_read, ≤ 100 bp | 83 | 1.00 / 1.00 / 0.0 (0) | 0.88 / 0.93 / −0.7 (0) | 0.72 / 0.72 / −0.3 (22) | 0.50 / 0.50 / 4.0 | 0.00 / 0.00 / 28.2 (12) | – (83) | – (83) |
| same, 101–150 bp | 73 | 0.90 / 1.00 / −0.2 (0) | 0.14 / 0.38 / −8.7 (0) | 0.13 / 0.13 / −11.0 (48) | 0.00 / 0.50 / −4.5 | 0.01 / 0.10 / 9.5 (6) | 0.01 / 0.14 / −2.5 (42) | 0.00 / 0.00 / 7.0 (67) |
| same, 151–300 bp | 34 | 0.65 / 0.79 / 0.4 (2) | 0.00 / 0.05 / −36.0 (2) | 0.00 / 0.00 / −20.3 (18) | 0.00 / 0.00 / −9.0 | 0.14 / 0.71 / 1.2 (2) | 0.00 / 0.10 / −1.9 (12) | 0.00 / 0.14 / 1.8 (16) |
| beyond_2x (300 bp) | 69 | 0.07 / 0.35 / −11.6 (1) | 0.00 / 0.00 / −63.7 (1) | 0.00 / 0.00 / −74.3 (60) | 0.00 / 0.00 / −14.5 | 0.02 / 0.33 / −5.2 (5) | 0.02 / 0.08 / −24.9 (21) | 0.02 / 0.30 / −11.7 (18) |
| beyond_5x (750 bp) | 70 | 0.07 / 0.07 / −105.5 (1) | 0.00 / 0.00 / −197.1 (1) | 0.00 / 0.00 / −218.3 (47) | 0.00 / 0.00 / −45.8 | 0.00 / 0.16 / −42.7 (6) | 0.00 / 0.00 / −137.2 (21) | 0.00 / 0.00 / −120.2 (20) |
| very_long (1.5 kb) | 68 | 0.07 / 0.07 / −309.4 (1) | 0.00 / 0.00 / −432.7 (1) | 0.00 / 0.00 / −446.4 (47) | 0.00 / 0.00 / −87.3 | 0.00 / 0.15 / −143.5 (9) | 0.00 / 0.00 / −371.5 (18) | 0.00 / 0.00 / −359.2 (17) |
| hom_expanded (AR) | 8 | 0.00 / 0.38 / −7.5 (1) | 0.00 / 0.00 / −76.6 (1) | 0.00 / 0.00 / −90.0 (7) | 0.00 / 0.00 / −26.7 | 0.00 / 0.00 / 29.3 (1) | 0.00 / 0.12 / 29.5 (4) | 0.00 / 0.12 / 20.2 (2) |
| class | 26 | 0.31 / 0.31 / −203.1 (0) | 0.04 / 0.17 / −251.2 (1) | 0.04 / 0.04 / −159.9 (16) | 0.00 / 0.00 / −9.0 | 0.00 / 0.12 / −61.9 (0) | 0.00 / 0.00 / −234.2 (15) | 0.00 / 0.04 / −403.7 (14) |
| somatic | 5 | 0.20 / 0.20 / −20.8 (0) | 0.00 / 0.00 / −52.3 (0) | 0.00 / 0.00 / −38.0 (3) | | 0.00 / 0.75 / −0.3 (1) | 0.00 / 0.00 / −31.5 (0) | 0.25 / 0.25 / −12.5 (0) |

The `normal` stratum puts copy 2 at the top of the normal band, which is above 100 bp for 41 of 78 packs (FRA2A
38 × 3 = 114 bp, SCA27B 199 × 3 = 597 bp), so the three short strata are pooled and split by the longer truth
allele. At ≤ 100 bp every caller that counts the interval agrees with truth whenever it calls: ExpansionHunter
83/83, GangSTR's misses are 93–105 bp alleles (SCA2 31 → 28, SCA4 31 → 24, FRDA 33 → 23; it finds no enclosing
read for them, its search grid stops at the longest enclosed allele) and impure 5-mer loci (FAME1/FAME8 ±1);
HipSTR's 23 misses are 22 no-calls (4 period > 9 by design, 2 in the NUTM2B-AS1 segmental duplication, the rest
`FLANK_INDEL_FRAC`/`FLANK_ASSEMBLY_CYCLIC` at 66–99 bp alleles) and one 99 bp allele called short. No signed
offset (catalogue start/end, motif phase, HipSTR's GB convention) shows up: every called ≤ 100 bp genotype except
those is exact. (`exact` for EH beyond the read comes from fixed per-segment rows.) Detection of expanded alleles (calls at
truth-expanded loci): EHdn 45/63, 44/64, 45/62 at 300 bp / 750 bp / 1.5 kb with 4/59 calls on `normal`; STRling
42/63, 43/64, 44/62 with 10/59; ScatTR calls nearly everything (58/63, 51/59 on `normal`). Every miss beyond the
read is a caller limit: window-bound callers (GangSTR, HipSTR, adVNTR) never see the fully repetitive pairs, which
bwa places on other long tracts (chr18 TCF4 for CAG/CTG); pure catalogue motifs undercount GCN polyalanine tracts.
No truth or coordinate error (every `haplotypes.fa` length = 2 × flank + `AL`; EH exact on 46/50 alleles that fit a
read). Tralala-side findings: genome-wide caller statistics (EHdn depth, GangSTR insert size, ScatTR stats) are
undefined on window-only BAMs and are computed from the flanks by the harness, EHdn aborts on hg19 sweeps whose
locus is not on the first 23 contigs, and per-segment EH regions cannot describe allele classes that delete a
literal (SCA17_TBP `mid_lost`); details and reproducer in [benchmark-short.md](benchmark-short.md#discrepancies).

## Long-read callers on the diverse long-read set (2026-11-14)

LongTR, TRGT, STRdust, TREAT, vamos, tandem-genotypes, STRkit, straglr and NanoRepeat on 542 cases
(`tools/sweep_long.py`, `tools/sweeps/lr-diverse.toml`: WGS HiFi + ONT strata, allele classes, mosaic,
amplicon, Cas9). Tables and discussion: [benchmark-long.md](benchmark-long.md). Headline (WGS ONT, exact /
within max(1 unit, 2 %)): at `expanded`, LongTR 0.94 / 0.98, TREAT 0.96 / 0.98, STRdust 0.79 / 0.98; at 5 kb,
TREAT 0.81 / 0.94, LongTR 0.67 / 0.92. HiFi is lower on exact calls (more in-repeat stutter in the PBSIM3
model, #65). NanoRepeat does not finish 5 kb alleles within 90 min. Most callers fail on amplicon reads (open, #84).

## HiFi length realism and the real-data check (2026-11-15, issue #65)

`tools/realism.py --truth-real/--truth-sim` scores each spanning read's repeat length against the sample's truth
alleles (signed bp error). On the frozen long-read set (63 loci, one genotype each) against HG002 (GIAB TR v1.0.1
Tier1 truth, 47 loci), the share of reads by error is:

| reads | ≤ −6 bp | −5..−3 | −2..−1 | 0 | +1..+2 | +3..+5 | ≥ +6 |
|---|---|---|---|---|---|---|---|
| real HiFi (Revio 48x) | 0.002 | 0.016 | 0.044 | 0.846 | 0.048 | 0.029 | 0.014 |
| simulated HiFi (PBSIM3 + ccs) | 0.036 | 0.119 | 0.051 | 0.721 | 0.023 | 0.038 | 0.012 |
| real ONT (R10.4.1 sup) | 0.008 | 0.027 | 0.036 | 0.840 | 0.045 | 0.038 | 0.007 |
| simulated ONT (PBSIM3 QSHMM) | 0.016 | 0.011 | 0.093 | 0.801 | 0.066 | 0.005 | 0.008 |

Simulated HiFi loses one repeat unit in about 15 % of reads (real: 2 %). Raising PBSIM3's accuracy or ccs's
`--min-rq` shrinks the tail only by also making the flanks far cleaner than real reads, so the consensus step is the
suspect. The native HiFi model (`adapters/native_hifi.toml`: per-base indels 0.0006/0.0006, substitutions 0.0003,
Revio read lengths, plus WGS stutter per_unit 0.002, expand_fraction 0.65) matches real reads: error shares
0.002 / 0.019 / 0.043 / 0.857 / 0.043 / 0.028 / 0.009 (JSD 0.0007 against real, gate 0.02). Simulated ONT reads
repeats 1-2 bp short too often (JSD 0.025, a fail); the native ONT model (`adapters/native_ont.toml`: substitutions
0.003, indels 0.0010/0.0010, 28 kb median reads, WGS stutter per_unit 0.002, expand_fraction 0.6) gives
0.004 / 0.026 / 0.065 / 0.795 / 0.069 / 0.032 / 0.009 (JSD 0.006; 2026-11-15, 12 grid arms). Until then, long-read caller changes are also judged on
real HG002 with `tools/hg002_truth.py` (exact, within-1 and false hets per locus against the GIAB truth). Both the
read span and the truth count variants within 5 bp of the interval: aligners and assemblies left-align an expansion
onto the base before the repeat.
