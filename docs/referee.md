# Referee state

The simulated benchmark state each tralala-sim release used to judge a caller release. The cells live on the cluster
(not in git: they are large, and some derive from real-data calibration); this page pins them so a verdict can be
reproduced. Cluster paths are relative to the group work tree; `W` = `tralala-bench`, `C` = the unmirrored data tree.

## Gate scripts (`tools/gate/`)

The paired release gates are versioned here and tested on tiny synthetic cells (`tools/test_gate.py`: PASS, FAIL,
no-call, missing/empty VCF, dropped locus, `_common.py` provenance mutation, `wgsdiff.py`, and `gate.sbatch` guards).
Every gate prints `# <script> sha256:<script_hash> common:<common_hash> git:<commit>` as its first line (both the entry
script and `_common.py` are hashed, 12 hex chars each), so a verdict names the full code that made it. Exit codes are
fail-closed across `tools/gate/`: `0` = PASS / identical, `1` = FAIL / changed, `2` = invalid input, missing/empty/headerless
calls file, 0 compared rows, or locus mismatch between `BASE` and `CAND`.

- `v2paired.py BASE CAND CELL...`: the one-het v2 / lock cells. Exact one-sided McNemar per cell x metric (Holm), per
  cell x period (Holm) and a per-row catastrophe veto. Exits `0` on `PASS`, `1` on `FAIL`, `2` on invalid/missing input.
- `ldgate.py BASE CAND CELL [CANDCELL] [--flip]`: the locus-diverse ld250 cell (252 catalogue loci, `background_alleles`).
  One vote per locus: net newly wrong minus newly right over its cases, a one-sided sign test over the changed loci, Holm
  0.05 over arm x metric (het2hom, falsehet, len), and a locus-cluster bootstrap of the error-rate change. CANDCELL is an
  A/A run on a SEEDSALT copy. Exits `0` on `PASS`, `1` on `FAIL`, `2` on invalid/missing input.
- `ldcall.sh`: catalogue-mode calls of one ld250 config (env `X CALLER REF TAG`, Slurm array index), written atomically.
- Identity checks between two caller tags over cells (`A B CELL...`): `filtdiff.py` (GT/REPCN changes and FILTER
  transitions), `gqdiff.py` (GQ moves at unchanged calls) and `chgtruth.py` (changed calls judged against `truth.json`:
  closer / further / same). A sweep called by one tag only, an empty calls file, a dropped locus in either tag, or a run
  with no sweep called by both stops them (exit 2), so a missing call set or locus never reads as "0 changed".
- `wgsdiff.py BASE.vcf CAND.vcf`: real/synthetic WGS VCF identity check comparing `GT`, `REPCN`, `FILTER`, `GQ`, and
  locus membership (`only_in_BASE` / `only_in_CAND`). Exits `0` identical, `1` changed, `2` invalid/missing/empty.
- `gate.sbatch`: fail-closed Slurm runner for `BASE_BIN` vs `CAND_BIN` on a split-filtered catalog (`SPLIT=train` `chr1–18`
  by default; `SPLIT=holdout` `chr19–22,X` locked behind `UNLOCK_TIER_C_RELEASE_SCORE=1` with `holdout_audit.log`). Refuses
  an existing `OUT`, hashes both binaries, aborts (exit `2`) if distinct SHAs yield identical binary hashes, and invokes
  `wgsdiff.py`.

## v0.6.0 — judged caller v0.5.0

Caller v0.5.0 = `2e8232c` (code `d79aa42`, tag `it4P119`, the freeze BASE); full `rbase.sh` round vs `it4P117`
(caller main `1573e35`): `rbasegate.sh` guard 0, every cell identical except `catdense` 3 GT changes, all wrong ->
right, 0 right -> wrong (`C/bin2/catgt.py A B CELL...`: reference-ness transitions with FILTER; `gqdiff.py` 0 GQ moves
outside `catdense`). The r1 of that fix (`c036d41`, `it4P118`) was held: 13 of 14 right -> wrong were one (AG)16 locus
called 16/17 PASS at GQ 15. Cells and gates added since v0.5.0:

- **Gate policy** (`rbasegate.sh` header): ABSOLUTE (|median err| <= max(2u, 5 %) or CI contains 0, plus capstep and
  LB) on `gcfam` gcchm rows, `gcfamc2`, `lowdepthd10/15` (flat CHM top); RELATIVE (no significant worsening vs BASE)
  on `gcfam` gchg2 rows and `lowdepthh10/15` (sloped HG002 top, expected ~-10u bias: `c9pow` gchg2 - gcnone -7.5
  [-11, -3]); report-only `lowdepthc10/15` (old steep top), `gcreal219` medians (LB >= 0.95 stays a gate), `lowdepthg`.
- **GC curve**: `pcr_free` preset measured on whole-genome HG002 (`tools/gcband.py`, chr1-22; capped survival ratio
  0.9:0.85:0.95 HG002 0.810 [0.642, 1.105], CHM 1.016 [0.763, 1.368]; the >= 0.95 bin is artefact). The caller's
  `top_slope_ratio` default 1.0 (user decision) assumes the flat CHM top.
- **New cells**: `fmr1pow`, `c9pow` (power cells for long-cap undercall, `c9pow-truth.tsv`), `gcfamc2`, `gcchm2`,
  `lowdepthd10/15`, `lowdepthh10/15`, `lowdepthc10/15`, `straypool2` (FXN mosaic on the full `gaarep` background;
  replaces `straypool` once its BASE read is clean).
- **ONT**: `native_ont_panel` refit on paired arms (per-molecule streams, #249); open: motif-pure one-anchor tails
  2-3x real (#162).

## v0.5.0 — judged caller v0.4.0

Caller v0.4.0 = `e07f97a` (code `1d61206`, tag `it4P111`); its calls equal `it4P110` (frozen main `587b170`) except the
FILTER split NoReads -> NotAssessable (GT/REPCN changed 0 in every cell). The standing round is one command,
`C/bin2/rbase.sh SHA TAG BASE_TAG BASE_SHA` (build, battery via `fameround.sh`, every cell below, then `rbasegate.sh`:
`tools/cellguard.py` on every cell first, ghost affected calls, reference-length calls, TG edge breaks, GC CI,
capture step, stray IRR, replicate CI, tag diff, far-band). `it4P111` on that round: battery PASS-wrong 95 (pack
catalogue) / 3 (caller catalogue), exact 1876 / 1878; tgedge2 false het +1 24. Cells added since v0.4.0: `gaarep`
(GAA/C9 long-allele bias, 13 configs x 20 replicates on a 2.8 Mb background with the ws-36 GC curve), `gcreal219`,
`lowdepthg10/15`, `lowdepth10/15`, `capedge20`, `straypool`, `tgedge`, `tgedge2` (`background_snps`), `tctpool`,
`catdense` v1-v6, `misshet`, `dupcap`, `poolccg`. Set of record changes after v0.4.0:

- **v5.4 tune is the tune set of record** (user decision, 2026-11-19), replacing v5.3, which stays as a continuity
  row. v5.3 dropped gcthin and put ~17 % too many fragment ends inside GC >= 0.85 tracts (read-start density
  tract/flank 1.11 vs 0.91 in real HG002, real three-sample mean 0.95; #142). v5.4 = v5.3 + gcthin (p 0.14) after
  gcbias (`C/bin2/multi53.sh` with `THIN_P=0.14`; gcthin chaining fix #179), at `C/tralala-v5.4/tune` (GC >= 0.85 tract/flank now 0.98, real mean 0.95; tune only, heldout not reprocessed — the fresh sealed v6 set uses the v5.3 processing). Baseline
  caller 7d8875f (`it4P21a`): band 370/389, missed 9, false 0, PASS wrong 0; ExpansionHunter band 322, missed 50.
  GC-polyAla median |err| is 0.15 (0.10 on v5.3): realistic in-tract evidence is scarcer.
- **EIF4A3 policy** (user decision): tune expansions built from unit A (default class, not a biological RCPS allele;
  the real one is class `c_expanded`, #168) are scored as accepted abstains when called inconclusive.
- **v5.3 tune is the tune set of record** (user decision, 2026-11-19), replacing v5.2 tune for verdicts. It is the raw
  v5 tune processed with `gcheal --gc-run` per locus, then `gcbias --curve hg002 --ref` (issue #154; PRs #160, #167),
  at `C/tralala-v5.3/tune`; built by `C/bin2/multi53.sh` (one array task per config). v5.2 tune/heldout stay as
  continuity rows; heldout is not yet reprocessed. Baseline R120 (`it4P14a`) on v5.3 tune, `expcard.py` (band =
  expanded alleles called in the truth's clinical band): tralala band 367/389, missed 11, false 1, median |err| 0.13,
  PASS wrong 0; ExpansionHunter band 324, missed 48, median |err| 0.36 (v5.2: 372/8/0/0.12 vs EH 325/47/0.37). The
  extra misses are in the `other` motif class.
- **Capture-exome cell** `C/tralala-exome3` (referee set for caller ws-13/ws-14; exome is not for clinical use until
  it passes; supersedes `tralala-exome2`). 13 loci (C9orf72, both ARX, HOXA13-I/III, PHOX2B, FAME1_SAMD12,
  RCPS_EIF4A3, FECD3_TCF4, HTT, FMR1, FRAXE, FRAXG), 40 pack-drawn controls each plus expansions (EIF4A3 carriers use
  class `c_expanded`, the CGCA-20nt allele of Favaro 2014 and Hsia 2018; the ClinVar HGVS name disagrees, see the
  comment on #168); ReSeq2 2x151. Targets are RefSeq curated CDS (34.6 Mb; the Twist Exome 2.0 BED is not
  redistributable) plus the C9orf72, TCF4 and FRAXG repeats ±200 bp, which real Twist exomes cover;
  `probes.off_target` is fitted too. Fitted to private real-exome aggregates (not in git): an `insert` curve (#170)
  reshapes ReSeq2's long PCR-free inserts toward exome inserts, a per-locus `span_weight = { tract = w }` (#171)
  removes fragments that contain a whole GC-rich tract (no fragment-GC curve could reproduce the observed loss), and
  per-locus coverage restores the observed depth next to each repeat; reads near the repeat and enclosing/spanning
  reads then match the real medians within about 1.3x at every locus. The fitted values live in `C/bin2/exfit3.py`.
  `background` (#166) adds native reads at ExpansionHunter's four main C9orf72 off-target sinks (chr5:177.37 Mb,
  chrX:53.63 Mb, chrX:154.34 and 154.39 Mb, ±1 kb). Scored by `tools/exscore.py CELL TAG --packs DIR` (per locus: controls wrong /
  inconclusive / no_call; expansions flagged or not). Acceptance (user): wrong + inconclusive <= 2 % of covered
  controls per locus; every capture-detectable carrier flagged; a no-call at an uncovered locus is correct.
- **FAME cell** `C/tralala-fame` (referee set for caller ws-15, motif-gated class detection): FAME1_SAMD12,
  FAME3_MARCHF6, FAME8_RAI1 at 30x ReSeq2 WGS; per locus 4 pack-drawn normals, 4 carriers of the pack's pathogenic
  class (`pathogenic_canonical`, `pathogenic_small_insertion`, `pathogenic`) and 4 benign default-class expansions of
  150-700 units, which length alone cannot tell from carriers. Target: normals and benign expansions unaffected,
  carriers affected.
- **Fresh sealed held-out set v6** `C/tralala-v6.3/heldout` (issue #159; created 2026-11-19): the v3 heldout design
  (all strata) on fresh read seeds, with every repeat length of 5 or more units jittered by a secret seed (±2 units
  below 50, ±15 % at 50 or more), so no tuned caller has seen these genotypes; raw sim `C/tralala-v6/heldout` (sim
  e941956), then the v5.3 processing (`gcheal --gc-run`, `gcbias --curve hg002 --ref`). Generator `C/bin2/v6make.py`;
  the seed is in `C/tralala-v6/SEALED.txt` (mode 600) and is never shared; the read seeds are withheld too. Scored
  once, at the next caller release, counts only. Counts-only reference for caller 7d8875f (`it4P21a`), taken when the
  set was built: tralala band 357/375, missed 7, false 5, median |err| 0.12, PASS wrong 0; ExpansionHunter band 315,
  missed 42. The v5.2 heldout, gated on every rung, becomes a tuning set (`tune2`).
- **Low-quality stress cell** `C/tralala-lowq` (issue #156): the v5 tune reseq2 configs on fresh seeds, simulated with
  a ReSeq2 profile trained on CHM1/CHM13 HiSeq X (ERR1341796, older chemistry, lower base quality; `C/adapters-chm`).
  Baseline 7d8875f: tralala band 368/389, missed 11, false 2, PASS wrong 0; ExpansionHunter band 310. Gate like gcab:
  no new wrong PASS.
- **FAME/motif-gated cells** (caller ws-15) beside `C/tralala-fame`: `tralala-fame2` (SCA37_DAB1 normals, carriers and
  benign long AAAAT expansions; FAME3 carriers with only 5-8 TTCAT units), `tralala-fame3x` (one BAM with FAME1,
  FAME3, FAME8 and SCA37 for MAPQ-0 cross-mapping; a plain default-class minority; 2-5 % pathogenic-class minorities,
  which must never be called affected), `tralala-fame4` (FAME3 short-insertion carriers on a harsh ONT profile,
  `native_ont_panel_stall` (the `native_ont_panel` parameters without `end_junk`: ~1 % substitutions, 0.5 %
  insertions, 1 % deletions, `gc_run_stall` 0.002; cluster copy at `C/ontpanel/adapters`); CANVAS_RFC1 benign, carrier
  and biallelic genotypes on the three arms below plus `native_ont_panel_stall`), `tralala-fame5` (carriers at 15x and
  10x). Arms: ReSeq2 30x, native_hifi 30x, native_ont 30x. Scored by `tools/famescore.py TAG --packs DIR CELL...`: a carrier called
  unaffected is a false negative, a normal, benign or minority genotype called affected a false positive; target 0 of
  each. Multi-locus sweep keys combine as a cartesian product, so each fame3x cross-mapping config holds 81 replicate
  sweeps.
- **ONT panel cells** `C/ontpanel/` (adaptive-sampling panel, `native_ont_panel`, issue #162; PRs #163-#165): C9orf72
  92-1457 units (spanning, single-spanning and censored-only), FMR1 52/58/190/210, HTT 35/37/41, DMPK 48/52.
- **Censored long-read sizes are lower bounds** (caller ws-19, agreed contract): with `LOWER_BOUND_SIZE`, REPCN is the
  CI low (the longest trimmed tail) and must never exceed truth; the extrapolation (`gap_scale`, kept at 1) only widens
  CI high. Simulated censored C9 tails saturate (~200-370 units whatever the truth, stall-limited) and SCA10 tails
  overshoot, so a point estimate "near truth" is not attainable. Cells (panel model, `native_ont_panel`, 6x coverage x
  5 enrichment, 3 seeds unless noted; genotypes written normal/expanded units): `C/tralala-c9ont` (C9 2/300, 5/800, 8/1500), `-c9ont2` (+4/1228, the default
  `native_ont_panel`: `end_junk` 0.15 (#165) + `foldback` 0.04 (#188)), `-c9ont3` (foldback 0.30), `-c9ont4` (`junk_gc` 0.8 + foldback 0.10 +
  `fold_error` 0.15, #191; reproduces the overshoot seen on real carriers, aggregate), `-c9som` (C9 2/1000 and 5/1000, somatic sd 740 over 30
  components), `-dm1fold` (DM1 5/500, 12/1500, 13/1000, foldback 0.3 + fold_error 0.15), `-sca10blk` (ONT/HiFi WGS)
  and `-sca10blkp` (panel) with a cell-local SCA10 pack adding ATCCT (ATTCT600+ATCCT400, the reverse, pure 1500),
  `-motiffold` and `-motiffold2` (read_len 2 kb; RFC1 AAGGG/AAGGG 1000/1000 and 600/1200, FAME1 insertion carriers,
  foldback 0.3 + fold_error 0.15). Gate: censored REPCN <= truth everywhere, `LOWER_BOUND_SIZE` wherever censored,
  statuses unchanged (REPCN = the caller's repeat count per allele). Real-data fits (aggregates, private): fold-backs ~4 % of reads at C9 (~10 % of censored
  expanded reads), no homopolymer run > 5 bp at censored read ends.
- **Capture evidence rule** (caller ws-14): a carrier must stay flagged when its BAM holds >= 2 independent over-normal
  molecules, or 1 at loci whose pack has a population pmf. Count per molecule (identical-position templates and stutter
  siblings are one molecule) and only tract reads reaching min(normal max + 2, smallest pathogenic min) codons; a
  carrier with no such molecule is undetectable and `no_call` is fair (e.g. FMR1 expansions at exome2x100, where no
  read holds >= 30 CGG). Cells: `C/tralala-exthinala` (PHOX2B/PRTS/HOXA13-III carriers at 0.3x/0.5x exome3c depth),
  `C/tralala-exlongnorm` (ABCD3/CBL/LRP12/GIPC1 long normals at band max plus carriers; long normals may never be
  at_risk/carrier/affected).
- **TBC1D7 cells** (packs #184/#187/#190; caller ws-17): `C/tralala-tbc1d7` (prefix copies x CCG body),
  `-tbc1d7p` (`pure_ccg`, no prefix), `-tbc1d7i` (interrupted prefix CCGCTG x3 CCGCCG CCGCTG), `-tbc1d7thin`
  (normals at 8x/15x: weight-0 classes must not be called without direct evidence; target: all 24 samples
  called 4/4 CCG units).
- **Cluster harness notes** (not a set-of-record change): `bin2/lr2zyg.sh` writes `lr2zyg-A-B-<packsroot>` when the
  pack root variable `PK` is set (one shared directory had mixed pack sets across rows); `bin2/fameround.sh` takes
  `DEP=<build job id>` to reuse a running build of the same caller SHA; `excall` needs `[sweep]` configs.

## v0.4.0 — judged caller v0.3.0

Caller v0.3.0 = integration `0895a98`; its calls equal R120 (`20e0176`, tag `it4P14a`). GC tract efficiency
(`gc_dropout.tract_efficiency`) ships off by default; its on-state was judged as `it4P15b` (287fdb4).

Simulator `44acfb4`, harness `8256c36`, packs `d18bc1f+pr115par`, ReSeq2 HG002 profile, hg38 (plus hg19/T2T rows in v5.2).

| Cell | Path (`C/`) | Seeds | Contents |
|---|---|---|---|
| v5.2 tune / heldout | `tralala-v5.2/{tune,heldout}` | v5.2 set seeds (`SEALED.txt`) | single-locus, all packs, GC heal + thin; heldout sealed |
| long | `tralala-long` | per config | long expansions, 72 configs |
| lowdepth | `tralala-lowdepth` | per config | 5x and 8x |
| gcab A/B | `tralala-gcab/{A,B}` | per config | GC-curve variants (the 4-variant GC gate) |
| multi | `tralala-multi`, `-multi52` | 20264001.. (4) | 70 loci per BAM, raw / v5.2 processing |
| multi2 | `tralala-multi2`, `-multi2-52` | 20264101.. (12) | as multi, 12 seeds |
| multi3 | `tralala-multi3`, `-multi3-52` | 20264201.. (12) | GAA design: SCA27B/FRDA expanded both ways |

Referee tools. In git: `tools/collapse.py`, `irrtruth.py`, `poolsrc.py`, `mccheck.py`, `status.py`, `gcheal.py`,
`gcthin.py`, `exscore.py`, `famescore.py`. Cluster-only, archived read-only at `C/bin2/referee-v0.4.0/` with `SHA256SUMS`:

| Tool | sha256 (first 12) | What it checks |
|---|---|---|
| `expcard.py` | 2f5e119b0371 (archived cluster copy) | expansion-only scorecard vs EH; reviewed version in git since #157 |
| `leakbase.py` | 85e881583d2e | multi-locus pool leaks (inflated/zeroed normal loci, HTT paired IRR vs truth) |
| `colid.py` | a28936e21f49 (archived) | calls.tsv column identity; reviewed version in git since #157 |
| `thinchk.py` | ad7baaecf006 (archived) | GQ-cap audit; reviewed version in git since #157 |
| `rungref.sh`, `battery.sh` | b17c222a98f4, 1cf4af4fc8ba | build + call + batteries (gates 1, 2, 5) per caller SHA |
| `cramid.sh` | 8f08d85b0439 | BAM / CRAM 3.0 / CRAM 3.1 byte identity between two caller builds |
| `readerr.py`, `offone.py`, `spantruth.py` | e6d283c52a8b, d99f19819a52, bcce6f1a3608 | read-level realism audits (±1-unit errors, read classes) |

Verdicts against this state: R113–R120 accepted; multi-locus caller wrong PASS 7 → 3, expanded-allele band right
1471/1680 vs ExpansionHunter 1210/1638 (median |err| 0.12 vs 0.45).

### Realism caveats

- **In-tract GC above 0.9.** Fragments lying wholly inside a GC >= 0.9 repeat tract (expanded polyalanine, CGG,
  GGGGCC) get their coverage from ReSeq2's fragment-GC model, learned on real HG002 but with few real fragments at that
  GC: it is an extrapolation. `gcthin` is calibrated on real read-start density (0.91-0.94 in HG002/CHM) only over
  short normal-length tracts. Any caller setting fitted to in-tract efficiency at GC > 0.9 is sim-calibrated until a real
  sample with such an expansion is measured; this is why caller v0.3.0 ships GC tract efficiency off by default.
- **±1-unit read errors.** ReSeq2 adds or drops a whole unit in about 2 % of reads at A-rich pentamers (FAME1, RAI1);
  real data there was too thin (6 reads) to say whether that is high. At GC/CAG 3-mers the ±1 reads come from the
  `pcr_free` stutter preset fitted on HG002, not from read errors.
- **Pool split.** Two same-motif loci both past the read length share pure in-repeat pairs; no read feature separates
  them (SCA27B/FRDA audit), so multi-locus cells test honest uncertainty, not a recoverable split.
