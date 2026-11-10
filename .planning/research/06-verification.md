# 06 — Phase 2 verification (lead)

**Summary**
- Most subagent claims I checked hold up. Two claims were wrong: the MUC1 hg19 coordinates are correct (claim refuted, below), and the brief's TRGT key name was wrong (`ID`, not `TRID`).
- Licences confirmed from primary files: STRchive code MIT and data CC BY 4.0; STRipy GPL-3.0 code with no data terms; TRGT limited to PacBio-instrument data.
- I counted reference alleles independently (`tools/ref_check.py`, 343 locus × build × interval rows). For pure-STR loci, the curators' per-build copy counts match the sequence in 55 of 57 cases. The 2 differences are interruptions already documented.
- STRchive interval and copy-count data are systematically imprecise (boundaries off by 1–5 bp, `ref_copies` ≈ interval/motif length). The research pipeline therefore keeps STRchive verbatim in seeds and corrects it only in overlays.
- The MUC1 port is exact: all 49 converted variant-on-unit edits are identical to MucOneUp's own `apply_changes_to_repeat` output.

## 1. MucOneUp MUC1 assumptions (file 01)
| Claim | Check | Result |
|---|---|---|
| Chain starts at unit "1" | `simulate.py:253` `current_symbol = "1"` | confirmed |
| Terminal block drawn up front, appended without a transition check | `simulate.py:256-267` | confirmed |
| Region in 3 places, per build under `constants` | `config.json:44,49,55,61,569` | confirmed |
| 8 units unreachable, 2 variants unplaceable at random | `tools/validate_pack.py` on the ported pack independently warns for 5C, K, M, O, S, W, aH, bJ, insA_pos54, insG_pos54 | confirmed |
| Terminal block is encoded in the transition table | Only V and X lead into 6/6p, and 6 → 7 → 8 → 9 → END is deterministic | confirmed, so no MUC1-specific grammar code is needed |
| A1 fix: conditioned sampling | Python prototype of exact-length backward sampling on the MUC1 table, 2000 chains, L ∈ {20, 42, 60, 85, 130}: 0 forbidden transitions (MucOneUp: 494), 100% end in "9", 96.9% have V before 6/6p (MucOneUp's own invariant G6 is ≥90%); L = 5 is rejected | confirmed |
| "hg19 VNTR region looks wrong" (A4) | Flank anchors from 04-loci/MUC1.md sit exactly at the region boundaries in hg19 (155160932+30 / 155162030), hg38 and hs1 | **refuted**: hg19 carries a short array (1,068 bp). My own earlier liftover arithmetic was wrong too |
| Variant semantics port | `tools/port_muconeup.py`, 49 conversions; oracle = MucOneUp's `apply_changes_to_repeat` run in its own venv (run, not copied) | 0 mismatches |

## 2. Coordinates and ranges (file 04): three or more loci
| Locus | Build | UCSC sequence | Result |
|---|---|---|---|
| HTT | hg38 / CHM13 | (CAG)19 / (CAG)28 + CAACAG + CCGCCA + (CCG)7 | confirmed; CHM13 reference is intermediate |
| FMR1 | hg38 / CHM13 | 20 units with 1 AGG / 30 units with 2 AGG | confirmed |
| PRNP | hg38 / CHM13 | 4 / 3 octarepeats | confirmed |
| SBMA_AR | hg38 | STRchive [67545316, 67545419) runs on through CAAGAGACTAGCCCCAGG(CAG)6; corrected interval has exactly 22 CAG | confirmed (STRchive error) |
| FRA7A_ZNF713 | CHM13 | 6 bp (2 units) GCGGCG before STRchive's start; corrected 45 bp = 15 units | confirmed |
| NIID_NOTCH2NLC | hg19 | hg19 interval right flank `GATACCC` vs hg38 NOTCH2NLC `GATGCCC` (paralog signature) | partly confirmed; whether the real copy sits on fix patch chr1_jh636052_fix is **unverified** |
| Coordinate convention | all | "chosen body" intervals line up with the sequence only as 0-based half-open | fixed as the convention (requirement R1) |

Ranges: I kept the conflicting values per source (each overlay's `conflicts`) and did not re-adjudicate them; each choice has a recorded reason.

## 3. Licences (file 02)
| Source | Primary evidence | Result |
|---|---|---|
| STRchive code | `LICENSE` at main: "MIT License" | confirmed |
| STRchive data | README: "STRchive by Harriet Dashnow is licensed under CC BY 4.0" | confirmed; redistributable with attribution and a change note |
| STRipy | `gitlab.com/andreassh/stripy-pipeline` `LICENSE`: GPL v3; `stripy.org/terms` → HTTP 404 | confirmed; cross-check only, never bundled |
| TRGT | `LICENSE.md` §3: "only use the Software to process or analyze data generated on a PacBio instrument or otherwise provided to you by PacBio" | confirmed; running TRGT on simulated reads is a licensing question (decision D4) |

## 4. Simulators (file 03)
| Claim | Evidence | Result |
|---|---|---|
| NanoSim ignores `--seed` | `simulator.py:1590-1591` `np.random.seed()` / `random.seed()` with no argument, per worker; `if args.seed:` skips 0 | confirmed |
| PBSIM3 depth is per record | `pbsim3.cpp:705` `len_quota = depth * genome.len` | plausible; I did not trace where `genome.len` is set |

## 5. Independent reference check (`tools/ref_check.py` → `04-loci/ref-check.tsv`)
- For 45 of 82 hg38 loci, STRchive `ref_copies` differs by ≥1 unit from the longest pure run. The cause is mostly interruptions and flank inside the interval, plus GCN polyalanine motifs that the checker cannot match literally (shown as 0).
- Curators' `reference_alleles.copies` for `pure_str` loci: 55 of 57 locus-builds agree with the measured pure run. TCF4 on CHM13 (1 CAC) and FAM193B on CHM13 (2 bp interruption) are documented interruptions.
- Not checked by script: interrupted, complex and VNTR loci (needs a per-locus grammar parser; ponytail, use the pack sampler's reverse "parse reference" step in v0.2).

## 6. Known open items carried into design
- ClinVar repeat variants: missing for most loci (GeneFoundry `clinvar_search_variants` timed out). Some agents used NCBI E-utilities directly.
- The engine-feature vocabulary differs between agents. It is normalised into the pack schema (`repeat_class`, segment kinds, `allele_classes`, `chrom_class`, `ranges.zygosity_rule`).
