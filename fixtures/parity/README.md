# MucOneUp parity fixtures

Written by `generate.py`, which runs MucOneUp (commit `e85ccdf`) as an oracle; no MucOneUp code
is copied. Checked by `crates/tralala-core/tests/parity.rs` (G1–G9) and `parity_assay.rs` (G15/G16).

| File | Gate | Content |
|---|---|---|
| `g1_variants.tsv` | G1 | every MucOneUp mutation × allowed unit → mutated unit (`apply_changes_to_repeat`) |
| `g8_chains.json` | G8 | 3 fixed chains → `simulate_from_chains` sequence with the 10 kb flanks stripped |
| `g9_pcr.tsv` | G9 | `PCRBiasModel.compute_coverage_split` for presets default, madritsch2025_r10, no_bias |
| `g15_orf.json` | G15 | `detect_toxic_protein_in_sequence` on peptides after `tests/test_toxic_protein_detector.py`; orfipy ORF calls on 6 random sequences; `run_orf_analysis_standalone` (`analyze orfs`) on 4 haplotypes (2 chains × normal/dupC, 1 kb of the hg38 flank constants each side) |
| `g16_snapshot.json` | G16 | `SnapshotValidator("dupC").validate_complete_workflow` on the same 4 haplotypes; Biopython MwoI site counts on 40 random sequences |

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

## Intentional divergences from MucOneUp

The pack is ported by `.planning/research/tools/port_muconeup.py`, which applies documented
corrections (`.planning/research/07-decisions/muc1.md`). Two change what parity means; the
fixtures are MucOneUp's output and stay unchanged:

- **Unit L** follows Wenzel 2018 Fig. 5 (A at position 49); MucOneUp has G there. G1 applies the
  edits to MucOneUp's L (the pack's L with position 49 set back to G, `muconeup_unit` in
  `parity.rs`), and `unit_l_diverges_from_muconeup_only_at_position_49` pins the difference. G8,
  G15 and G16 use no L. A tralala haplotype containing L differs from MucOneUp's by that base.
- **Length model.** The default is a two-component mixture fitted to the Wenzel 2018 lengths
  (`empirical` pmf). MucOneUp's truncated normal (mean 60, sd 27.5, [20, 130]) is the weight-0
  allele class `muconeup_parity`; select it per haplotype with `class = "muconeup_parity"` in a
  `[[locus.haplotype]]` table for parity runs.

Limits: G8 compares units only (no flanks, no variants); G9 matches MucOneUp on two alleles only
(MucOneUp's model is two-allele only; `g9_pcr_split_many_alleles` checks 3–6 alleles for sum,
determinism and monotonicity instead).

**Known difference (kept, #36): exact .5 ties.** tralala splits by largest remainder with ties to
the lower index; MucOneUp uses Python `round`, which goes half to even. With equal weights and an
odd total (`no_bias`, 101 reads) tralala gives 51/50 in either allele order, MucOneUp 50/51. G9
asserts tralala's rule on those rows. Every other row matches exactly.

Primer search matches MucOneUp: the forward primer and the reverse-complemented reverse primer
must each match exactly once on the whole haplotype, and the reverse site must lie downstream
(tralala also rejects a reverse site overlapping the forward primer, which MucOneUp allows).

## G13 (PBSIM3 passthrough): passes in `make test-external`

**Redefined** (maintainer decision, issue #21). For each haplotype, PBSIM3 is rerun directly with
the argv and seed tralala recorded in `provenance.json` (only `--prefix` moved). tralala's reads
for that haplotype must be the tool's reads in the same order, byte-equal in sequence and quality,
with the manifest's `orig_name` mapping the renamed reads back
(`crates/tralala/tests/external_tools.rs`, `check_passthrough`). This proves tralala neither drops,
reorders nor alters simulator output.

**Non-goal: read-level parity with MucOneUp.** It cannot hold by design, even after `ccs` (#22).
Checked against MucOneUp `940f8ee` with bioconda pbsim3 3.0.5:

1. **One call vs one call per haplotype.** MucOneUp runs PBSIM3 once on the diploid FASTA with one
   seed and `--depth coverage/records` (`pacbio_pipeline.py:252-269`), so haplotype 2's reads depend
   on haplotype 1's draws. tralala calls PBSIM3 once per haplotype with its own derived seed.
2. **Multi-pass only.** MucOneUp's PacBio path rejects `pass_num` outside 2..50
   (`constants.py:150-154`) and sends multi-pass SAM/BAM to `ccs`; `pbsim3_clr` is single pass.
3. **Different argv.** MucOneUp passes `--pass-num`, `--length-sd 5000`, `--length-min 5000`,
   `--length-max 30000` (`wrappers/pbsim3_wrapper.py:316-345`, `constants.py:48-71`).
4. **Its golden test is amplicon mode** (`--strategy templ`, one record per read, then `ccs`),
   which a one-record-per-job adapter cannot express.
