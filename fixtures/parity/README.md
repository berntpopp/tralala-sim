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
