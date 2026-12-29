# `tools/` Index

All Python scripts run isolated (`python3 -I`) with standard library only.
Test suite: `python3 -W error -I -m unittest discover -s tools`.

## 1. Paired Release Gates (`tools/gate/`)
- `_common.py`: provenance header (`sha256` of entry script + `_common.py`, git SHA) and fail-closed `exit 2` helpers.
- `ldgate.py`, `v2paired.py`: paired locus-vote (`ld250`) and McNemar (`onehet66`) veto gates (`0` PASS, `1` FAIL, `2` invalid).
- `filtdiff.py`, `gqdiff.py`, `chgtruth.py`: paired VCF/TSV diff and truth-distance checks (fail closed on missing tags or dropped loci).
- `wgsdiff.py`: real/synthetic WGS VCF identity check (`0` identical, `1` changed, `2` invalid).
- `ldcall.sh`, `gate.sbatch`: atomic Slurm call and paired real-WGS gate runners.

## 2. Benchmark Scoring & Audits
- Runners & scorers: `bench.py`, `score.py`, `callers_long.py`, `callers_short.py`, `gate4.py`, `heldout.py`, `status.py`.
- Clinical & tag audits: `flagaudit.py` (shared `sealed()`), `repcigate.py`, `pclass.py`, `refscore.py`, `tagdiff.py`, `expcard.py`, `exscore.py`, `famescore.py`, `somscore.py`, `zyg.py`.
- Regression & diagnostic audits: `capstep.py`, `cellguard.py`, `colid.py`, `collapse.py`, `ghostaff.py`, `irrtruth.py`, `leakbase.py`, `mccheck.py`, `poolsrc.py`, `thinchk.py`.

## 3. Simulation Calibration & Realism
- GC & coverage shaping: `gcband.py`, `gcbias.py`, `gcheal.py`, `gcthin.py`.
- Real-data grounding & sweeps: `hg002_truth.py`, `realism.py`, `diverse.py`, `spike.py`, `sweep_long.py`, `twin.py`, `train-reseq-profile.sh`.

## 4. Pack Authoring & Validation
- Builders & segment/class helpers: `build_pack.py`, `pack_classes.py`, `pack_codon.py`, `pack_draft.py`, `pack_segments.py`, `pack_seq.py`, `prime3.py`.
- Smoke checks: `smoke_packs.py`.
