# `tools/` index

All Python scripts use only the standard library and run in isolated mode (`python3 -I`).
Run the tests with `python3 -W error -I -m unittest discover -s tools`.

## Paired release gates (`tools/gate/`)

- `_common.py`: shared helpers. Writes a provenance header (git SHA and the `sha256` of the entry script and `_common.py`) and exits with `2` on invalid input.
- `ldgate.py`, `v2paired.py`: gates that can block a release, using a paired locus vote (`ld250`) and a McNemar test (`onehet66`). Exit codes: `0` PASS, `1` FAIL, `2` invalid.
- `filtdiff.py`, `gqdiff.py`, `chgtruth.py`: compare paired VCF/TSV files and check distance to truth. Missing tags or dropped loci never pass.
- `wgsdiff.py`: checks whether two real or synthetic WGS VCFs are identical. Exit codes: `0` identical, `1` changed, `2` invalid.
- `realexp.py`: sealed Tier-C real short-read expansion holdout gate (`#64`), reporting aggregate clinical status, bounds, and Wilson CIs.
- `triomie.py`: sealed Tier-C trio Mendelian concordance gate (`HG002/3/4`) with overlapping-CI checks, `chrX`/`chrY`/PAR rules, `LowerBound`/`SumRidge` non-MIE handling, 3-platform *de novo* arbitration, and Phred GQ reliability binning.
- `ldcall.sh`, `gate.sbatch`: Slurm runners for atomic calling and the paired real-WGS gate.

## Benchmark scoring and audits

- **Runners and scorers:** `bench.py` (end-to-end caller harness), `score.py` (scoreboard, bootstrap CIs, gates), `callers_long.py` / `callers_short.py` (caller adapters), `gate4.py` (perfect-read pack gate), `heldout.py` (salted held-out copies), `status.py` (clinical-band status and gate 5), `export_bundle.py` (`results-bundle/v1` exporter).
- **Clinical and tag audits:** `flagaudit.py` (FILTER audits and shared `sealed()`), `repcigate.py` (REPCI-only change gate), `pclass.py` (`PARTIAL_CLASS_*` gate), `refscore.py` (reference-length background calls), `tagdiff.py` (row-level diff between tags), `expcard.py` (expansion-only scorecard vs ExpansionHunter), `exscore.py` (capture-exome scorecard), `famescore.py` (FAME motif-gated verdict), `somscore.py` (per-locus truth vs call dump), `zyg.py` (`STR_ZYG` clinical-status scoring).
- **Regression and diagnostic audits:** `capstep.py` (capture ladder monotonicity gate), `cellguard.py` (incomplete-cell guard), `colid.py` (`calls.tsv` column identity), `collapse.py` (`het -> hom` collapse audit), `ghostaff.py` (unsimulated-locus false affected calls), `irrtruth.py` (truth in-repeat fragment counts), `leakbase.py` (multi-locus pool-leak acceptance), `mccheck.py` (compound-locus `MC` audit), `poolsrc.py` (motif-family source attribution), `thinchk.py` (`THIN_PM1` GQ-cap audit).

## Simulation calibration and realism

- **GC and coverage shaping:** `gcband.py` (fragment-GC survival measurement), `gcbias.py` (fragment-GC reweighting), `gcheal.py` (in-tract GC-run damage healing), `gcthin.py` (GC-rich fragment-end thinning).
- **Real-data grounding and sweeps:** `hg002_truth.py` (GIAB HG002 truth scoring), `realism.py` (sim-vs-real BAM comparison), `critic.py` (stdlib-only 12-feature locus-bag realism critic ported from `e1bag2.py`: chromosome-grouped CV, locus bootstrap 95% CI, paired sign-flip tests, `--split sealed_holdout` locked behind `--unlock-sealed-holdout`; `critic-v1` reproduces Refit-4 train-split baselines within `±0.009`), `diverse.py` / `sweep_long.py` (diverse short/long benchmark generators), `spike.py` (real-background spike-in), `twin.py` (CHM1–CHM13 real-genotype twins), `prime3.py` (3'-degradation regression set), `fit_slip_kernel.py` (offline chr1–18 slip-kernel fitter), `train-reseq-profile.sh` (ReSeq2 profile trainer).

## Pack authoring and validation

- **Builders and helpers:** `validate_pack.py` (JSON Schema + semantic pack validator), `band_mass.py` (gnomAD normal-band mass overlay helper), `build_pack.py` (pack generator from drafts), `pack_classes.py`, `pack_codon.py`, `pack_draft.py`, `pack_segments.py`, `pack_seq.py` (segment/class/sequence modules).
- **Smoke checks:** `smoke_packs.py` (multi-build reference smoke simulation).
