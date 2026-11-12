# Benchmark: ExpansionHunter against truth.vcf

`tools/bench.py` checks tralala end to end with a real STR caller. It runs ExpansionHunter on a run's
aligned BAMs with the run's own `catalogs/expansionhunter.json`, joins the calls to `truth.vcf` on the
locus id and compares repeat counts as unphased multisets. TRGT is not run (licence, issue #4).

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
```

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

Not covered: hg19/T2T, ReSeq2 error profiles, long-read callers (LongTR, straglr, strkit need
PBSIM3 + minimap2 BAMs), and the seven packs without length bands.
