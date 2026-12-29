# Proposal: gate 2 judges long reads on the native sets

Status: **Decided 2026-11-15 by the maintainer.** The native sets lr2n (HiFi) and lr2o (ONT) gate.
PBSIM3 lr2 is a non-gating stress set. A cell counts only if n >= 20 and the baseline lies outside the
new CI (`tools/score.py gates --stress`). The text below is the original proposal; where it differs,
this decision applies.

## Current wording

- Design (`tralala/docs/specs/2026-11-15-v0.2.0-design.md`, "Tag gates"):
  "2. No stratum, short or long, drops more than 0.02 exact (or within-tolerance) versus v0.1.0."
- `tralala/docs/loop/iter-000/gates.txt`: `gate 2 no cell drops > 0.02 vs baseline` (it0 = 268b11f).
- Agreed reading (`LEDGER.md`, iter-004 entry): "cells count only with n ≥ 20 and it0 outside the new CI;
  sim-HiFi cells re-judged on native-HiFi v2."
- `tools/score.py gates` implements only the plain text: the worst `exact`/`within1` drop over the one `--long`
  file passed (plus `--short`), with no n floor and no CI test.

## Problem

PBSIM3 long reads are biased in exactly what gate 2 measures (repeat length):

- PBSIM3 HiFi (`lr2`, hifi rows): PBSIM3 + ccs loses one repeat unit in ~15 % of reads (real HG002 Revio ~2 %).
  Spanning-read length-error JSD is ≈ .05, computed from the table in `docs/benchmark.md`, "HiFi length realism and
  the real-data check" (#65). Native HiFi (`lr2n`, `adapters/native_hifi.toml` + WGS stutter) matches real: JSD .0007.
- PBSIM3 ONT (`lr2`, ont rows): JSD .025 against real HG002 ONT. Native ONT (`adapters/native_ont.toml`, merged
  2026-11-15): JSD .006.
- Since R10, the gate-2 failures have been in PBSIM3 HiFi `lr2` cells (7 at R9/R10, per `LEDGER.md`). The one
  exception is a short beyond_5x within1 cell (n = 4 genotypes vs it0), which the n ≥ 20 rule drops. No ONT cell
  failed.
- **Example: R13.** One caller change gave opposite signals. The old code had been compensating for PBSIM3's deletion
  tail, so gate 2 as written rewards fitting a simulator artifact.
  - PBSIM3 lr2 HiFi wgs got worse: normal .881 → .825 and expanded .589 → .476 (n = 126 and 124).
  - Native lr2n was neutral: 5 of 1004 genotypes changed (+3 / −2). very_long went .48 → .50; normal (.992) and
    expanded (.968) did not change.
  - Real HG002 did not change from R5 through R20: 46/47 (pad 15) and 45/47 (pad 5) for both techs, 0 false hets.
  - Data (<GATE_HPC>): `<BENCH_ROOT>/tralala-bench/iter004/score/it4R13/lr2.tralala_caller.tsv` vs
    `it4R11/lr2.tralala_caller.tsv`, and `iter004/score/lr2n/`.
  - The lr2n very_long regression (.92 at it3L7 → .48 at R5) was a separate problem, fixed at R20 (.94).
- At R20, lr2n wgs is normal .992, expanded 1.000, very_long .940 (n = 126 / 124 / 50). The it0 baseline on lr2n
  exists: `realism/v2score/lr2n.tsv`, `tralala_caller:it0`, wgs normal .960, expanded .919, very_long .780.

**Can PBSIM3 HiFi be fixed cheaply? No.** Raising PBSIM3's accuracy or ccs `--min-rq` shrinks the deletion tail
only by also making the flanks far cleaner than real reads. The consensus step is the suspect, and
`adapters/native_hifi.toml` records that no accuracy / min_rq / pass_num setting fitted.

## Proposal

1. The gate-2 long-read sets become `lr2n` (HiFi) and, once built, `lr2o`/`lr3o` (ONT). Until the ONT sets exist,
   the PBSIM3 ONT `lr2` cells keep gating (they have not failed).
2. PBSIM3 `lr2` HiFi is relabeled a **stress** set. It is scored and reported every rung, and a large drop goes
   into the ledger as a note, but it does not gate.
3. The agreed reading goes into the gate text: a cell counts only if n ≥ 20 and the it0 value lies outside the
   new rung's 95 % CI.

## Unchanged

Short-read cells (all sets) and their 0.02 threshold; gates 1, 3 and 4; the it0 baseline (268b11f) and seeds;
the held-out (sealed) sets; the real HG002 check, which stays the tie-breaker.

## Edits a maintainer would make

- Design doc, gate 2, new text: "No stratum drops more than 0.02 exact (or within-tolerance) versus v0.1.0,
  counting only cells with n ≥ 20 whose v0.1.0 value lies outside the new 95 % CI. Long-read cells are judged on
  the native simulator sets (lr2n HiFi; lr2o/lr3o ONT once built). PBSIM3 lr2 HiFi is a reported stress set and
  does not gate."
- `tools/score.py` module docstring (lines 20–21, "2 no cell drops more than 0.02 exact or within1 against
  --baseline"): the same reading.
- `LEDGER.md`: a dated entry recording the decision and the rung it applies from.
- `tools/score.py gates` (implemented):
  - Skip cells with n < 20, and cells whose baseline value lies inside the new `exact_ci`/`within1_ci`.
  - Today the `set` column comes from `score.py long --set`, which defaults to "tuning", so current rows cannot be
    filtered by set name. Score each long set with its own `--set` label (lr2n, lr2o, lr2). Pass only the
    gating sets' TSV as `--long`, and add a separate report-only flag that prints the stress sets' drops.
  - Make the caller keying explicit. `gates` matches the caller exactly against "tralala_caller", but rows carry
    "tralala_caller:TAG", and the loop relabels the baseline with sed (as iter004 `scoreR7.sh` does).
  - Change the gate label text to match.

## Risks

- The native models could also be wrong in ways not yet measured. The per-read indel-dispersion KS test fails
  (real reads are more heterogeneous than the model) and indels are placed uniformly, not by sequence context.
  Gating only on them could hide a regression that another error shape would expose. Mitigation: keep PBSIM3
  reported, and keep real HG002 as the tie-breaker.
- cas9 gap: cas9 strata have n < 20 in every HiFi set (PBSIM3 lr2 n = 19; native lr2n n = 1 per stratum, from
  `realism/v2score/lr2n.tsv`), so targeted HiFi is ungated under n ≥ 20 whichever set gates. More cas9 cells are
  being built. lr3n amplicon very_long (n = 7, same file) is ungated for the same reason.
- Until lr2o/lr3o are built and baselined, ONT gating still runs on a set with JSD .025.
