# MucOneUp parity fixtures

Written by `generate.py`, which runs MucOneUp (commit `e85ccdf`) as an oracle; no MucOneUp code
is copied. Checked by `crates/tralala-core/tests/parity.rs`.

| File | Gate | Content |
|---|---|---|
| `g1_variants.tsv` | G1 | every MucOneUp mutation × allowed unit → mutated unit (`apply_changes_to_repeat`) |
| `g8_chains.json` | G8 | 3 fixed chains → `simulate_from_chains` sequence with the 10 kb flanks stripped |
| `g9_pcr.tsv` | G9 | `PCRBiasModel.compute_coverage_split` for presets default, madritsch2025_r10, no_bias |

Regenerate (from the tralala repo root):

```sh
mkdir -p /tmp/mou
git -C /home/bernt-popp/development/MucOneUp archive e85ccdf | tar -x -C /tmp/mou
/home/bernt-popp/development/MucOneUp/.venv/bin/python -I fixtures/parity/generate.py \
  --muconeup /tmp/mou --pack packs/ADTKD_MUC1/pack.json --out fixtures/parity
```

`git archive` pins the exact commit even when the MucOneUp checkout has moved on; the script
asserts that `muc_one_up` was imported from `--muconeup`. It also prints MucOneUp's own
madritsch2025_r10 slopes (ln(n_long/n_short) per 60 bp at 10⁶ reads): −0.05975, −0.05600 and
−0.05203 for 2000–3000, 2700–4700 and 4000–6000 bp.

Limits: G8 compares units only (no flanks, no variants); G9 covers two alleles (MucOneUp's
model is two-allele only) and skips exact .5 ties, where Python rounds half to even.

## G13 (PBSIM3 reads byte-identical to MucOneUp): blocked

No fixture is committed, because no MucOneUp output is comparable to what tralala produces.
Checked against MucOneUp `940f8ee` with bioconda pbsim3 3.0.5 (issue #21):

1. **Multi-pass only.** MucOneUp's PacBio path (`read_simulator/pacbio_pipeline.py:202-269`)
   rejects `pass_num` outside 2..50 (`constants.py:150-154`), so PBSIM3 writes multi-pass
   `{prefix}_0001.sam`/`.bam` subreads that go to `ccs`, never the single-pass `.fq.gz` that
   `pbsim3_hifi` reads. The number of passes changes the `rand()` draws, so even the first read
   differs. Comparable only once tralala reads SAM/BAM and runs `ccs` (issue #22).
2. **One call vs one call per haplotype.** MucOneUp runs PBSIM3 once on the diploid FASTA with one
   seed and `--depth coverage/records` (`pacbio_pipeline.py:252-269`), so haplotype 2's reads depend
   on haplotype 1's draws. tralala calls PBSIM3 once per haplotype with its own derived seed. At
   best the first record could match, and only with tralala's seed forced to MucOneUp's.
3. **Different argv.** MucOneUp passes `--pass-num`, `--accuracy-mean 0.85`, `--length-sd 5000`,
   `--length-min 5000`, `--length-max 30000` (`wrappers/pbsim3_wrapper.py:316-345`, defaults in
   `constants.py:48-71`); `pbsim3_hifi` passes neither the pass number nor the length bounds (see
   `fixtures/argv/expected.json`).
4. **The golden test is amplicon mode.** `tests/e2e/test_legacy_amplicon_golden.py` hashes
   `reads amplicon` output: PBSIM3 `--strategy templ` on a template FASTA with one record per
   read, followed by `ccs` for PacBio. tralala gives a simulator one haploid record per job, so a
   templ-mode adapter cannot express it.

What holds instead: PBSIM3 is byte-reproducible for the same FASTA, argv and seed (two runs, same
`.fq.gz`/`.maf.gz` md5), and `make test-external` checks that `pbsim3_hifi` reads rerun
byte-identically through tralala. If G13 is wanted, the smallest comparable target after #22 is
MucOneUp's `run_pbsim3_simulation` on a one-record FASTA with tralala's seed, compared as
sequence + quality (read names differ by design).
