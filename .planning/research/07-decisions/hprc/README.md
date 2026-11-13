# Repeat structures from HPRC release 2 assemblies (issues #2, #11, #17)

Research only: no pack was changed. Date: 2026-11-13. One JSON per locus in this directory holds
**aggregate counts only**; per-haplotype sequences and unit chains stay on cluster scratch
(`/data/cephfs-1/scratch/groups/scholl/users/poppb_c/hprc_r2/`) and are never committed.

## Source

- **Data:** Human Pangenome Reference Consortium (HPRC) release 2 haplotype assemblies, public
  open-access bucket `s3://human-pangenomics` (AWS Open Data), read over HTTPS
  (`https://s3-us-west-2.amazonaws.com/human-pangenomics/...`).
- **Indexes** (GitHub `human-pangenomics/hprc_intermediate_assembly`, MIT; both files last changed in
  commit `2a7e3a5b1ca1`, 2025-10-03; repo HEAD at download `bdc282f9b0c3`):
  - `data_tables/assemblies_release2_v1.0.index.csv` (sha256 `9311710555ca61ab...`), 464 haplotypes
    of 232 samples plus GRCh38 and CHM13;
  - `data_tables/annotation/chains/chains_to_grch38_mc_hprc_r2_v1.0.index.csv` (sha256
    `1ebfbc6ef258f2a8...`), minigraph-cactus assembly-to-GRCh38 chains for **462 haplotypes of 231
    samples** (HG002 Q100 and HG06807 have no chain; they are not used).
- **Downloaded:** only the 462 chain files (~2.4 MB each, ~1.1 GB, `curl --limit-rate 2M`, 8 array
  tasks at a time). Assembly windows (~10-20 kb per locus) were fetched by remote `samtools faidx`
  on the bgzipped FASTA (`.fai`/`.gzi`); no whole assembly was downloaded.
- **Citation / licence:** HPRC data are released openly with no access restrictions; cite the HPRC
  (Liao et al. 2023, Nature 617:312-324, release 1) and the release 2 publication (reference to be
  filled in by the maintainer before any pack cites these numbers). Aggregate counts derived here
  would go into packs under CC BY 4.0 with that attribution.

## Method (`.planning/research/tools/hprc_loci.py`, `hprc_r2.sbatch`)

1. `manifest`: join the two indexes on (sample, haplotype).
2. `extract` (per haplotype): lift hg38 anchor points 1-8 kb either side of the pack's hg38 region
   through the chain (highest-scoring chain that lifts at least one anchor on each side); fetch that
   assembly window (+1 kb), orient it to hg38 +; map 1.5 kb hg38 flanks onto it with
   `minimap2 -x asm20`; the repeat is the sequence between the flanks.
3. Decode in the pack's `unit_orientation`: strip fixed end segments (must match exactly), then a
   min-cost tiling with the pack alphabet (known unit cost 0, unknown chunk cost 10; VNTR unknown
   chunks may be up to 6 bp shorter/longer than the units). STRs: up to 12 bp per side are trimmed
   to the first/last whole unit (a flank variant shifts the flank alignment end; `ponytail` in code).
4. `aggregate`: status counts, length histograms, unit / start / end / transition counts,
   structure (run-length) counts, interruption histograms, unknown units with nearest pack unit,
   and `tralala fit-transitions` (build of `b560943`+) on all fully decoded haplotypes (`exact`);
   for VNTRs also `nearest` = exact + haplotypes whose unknown units are all within edit distance 3
   of a pack unit, mapped to that unit. No `--unique`: these are population frequencies.
5. Privacy: structures and unknown-unit sequences seen in fewer than 3 haplotypes are only counted.
6. `selftest`: decodes each pack's hg38 and T2T region; all 16 match the packs' reference-allele
   metadata (MUC1 hg38 is the known broken array, T2T decodes as the clean 45-unit array).

Cluster run: 16 array tasks x 30 haplotypes, ~25 min each, all completed; 3,696 locus records.
**No haplotype was dropped for a contig break, gap, N or unplaceable flank** at any of the 8 loci
(statuses `absent`/`gap`/`flank_unplaced`/`window_too_long` are all 0 except FMR1 `absent`, the
116 haplotypes without an X, i.e. the paternal haplotype of male samples). Collapsed arrays cannot
be detected this way (no read-level QC); outliers are listed below.

## Results and proposals per locus

Probabilities are the `exact` fits unless noted; full tables are in the JSON (`fits`, `pack_chain`).

| Locus | Haplotypes used / 462 | Not used | Pack chain → HPRC fit |
|---|---|---|---|
| ADTKD_MUC1 | 310 exact, 453 nearest | 152 with unknown units (9 not mappable at distance ≤ 3) | 27 → 31 states; see below |
| FXS_FMR1 | 346 | 116 absent (male non-X) | CGG→AGG 0.0635 → 0.0653 |
| SCA1_ATXN1 | 462 | 0 | CTG→ATG 0.0759 → 0.0650 |
| SCA2_ATXN2 | 461 | 1 unknown unit | CTG→TTG 0.0656 → 0.0870 |
| EPM1_CSTB | 462 | 0 | unchanged (one unit) |
| RCPS_EIF4A3 | 454 decoded | 8 unknown unit | not fitted (3 repeat segments) |
| CJD_PRNP | 421 | 41 `fixed_mismatch` | R2→R2 0.40 → 0.499; end_states + R2 |
| SCA27B_FGF14 | 398 | 35 unknown units, 29 untileable | unchanged (GAA only) |

**ADTKD_MUC1 (#2).**
- Lengths are bimodal: 43-45 units (160 of 310) and 79-83 units (63); range 32-115.
- The refit adds K, M, O and W as reachable states. Of the 8 unreachable units, 4 are now
  observed; 5C, S, aH and bJ are still not seen.
- New transitions include 5→X, 5→G, X→6, X→C, X→F, C→V and B→G (37 in total). Seven pack
  transitions are not seen in HPRC (6p→8, A→Q, A→V, B→P, C→A, F→C, V→D). Keep them by refitting
  on HPRC + Wenzel, or with `--pseudocount`.
- Candidate new units are single SNVs of a pack unit, seen in at least 8 haplotypes:
  - 6+C53G (24 haplotypes)
  - X+C41T (12), X+C30A (11), X+C23T (10), X+G24A (8)
  - 7+C13T (10)
  - B+C59A (9), C+C17T (9), E+G33A (8), D+G42A (8)

  Before naming any of them, map them to the Vrbacká alphabet (`muc1.md` #2). The JSON lists all
  27 unknown units seen in at least 3 haplotypes.
- Do **not** add the 59, 61 and 62 bp X/C/D variants (13 + 4 + 3 + 3 haplotypes). They change the
  C7 homopolymer length, and one is the dupC frameshift. These are most likely HiFi homopolymer
  assembly errors, so they show the limit of this method.
- The 54 bp chunks are tiling artifacts around small deletions.
- Proposal: replace the chain with the HPRC fit (`exact`, or `nearest` for more data). Keep the
  Wenzel structures as a second allele class. Consider an empirical length pmf from
  `length_units_hist`; Wenzel's mixture means of 45.4 and 77.5 units agree.

**FXS_FMR1 (#11, #17).**
- AGG count per allele: 0 (11), 1 (74), 2 (249), 3 (11), 4 (1).
- Top structures: `CGG9 AGG CGG9 AGG CGG9` 106, `CGG10 AGG CGG9 AGG CGG9` 88, then a long tail
  (`structures`).
- A first-order chain only matches the overall AGG rate. It cannot place AGGs every 9-10 units
  (#11 already asks for state expansion).
- Proposal: an empirical length pmf in place of `uniform 5..44`, with mode 29-30 and a range of
  16-59. Also either structure-level allele classes from the top patterns, or a higher-order chain.
- Ancestry-stratified frequencies (#17) need the HPRC sample metadata. Not done.

**SCA1_ATXN1.**
- ATG count per allele: 0 (7), 1 (126), 2 (318), 3 (11).
- Top structures: `CTG15 ATG CTG ATG CTG12` 80, `CTG16 ATG CTG11` 66.
- Proposal: update the transition table. The current empirical length pmf is close: HPRC mode 30,
  range 19-36.

**SCA2_ATXN2.**
- `CTG8 TTG CTG4 TTG CTG8` 276 (60 %), `CTG8 TTG CTG13` 103, `CTG8 TTG CTG5 TTG CTG8` 42.
- The hg38 reference structure `CTG9 TTG CTG13` is seen 3 times.
- Length: 22 units in 382 haplotypes (83 %), 23 in 62.
- Proposal: update the table, and add the two-TTG structure as the reference-allele note.

**EPM1_CSTB.**
- 2 copies: 212, 3 copies: 248. This is 0.46/0.54, against 0.32/0.68 in the pack.
- One haplotype with 5 copies, and one with 47 copies, which is in the expanded range. That one is
  unverified; it may be a real carrier or an assembly artifact.
- Proposal: pmf {2: 0.46, 3: 0.54}. Leave the expanded allele to allele classes.

**RCPS_EIF4A3.**
- Copies: 7 (118), 8 (143), 9 (74), 10 (49); range 2-12.
- `B A B A5` 126, `B A B A4` 104 (the hg38 structure), `B A B A6` 73.
- At least 60 haplotypes lack the leading `B A B` (e.g. `B A4` 14, `A B A5` 6). The pack's fixed
  2-unit suffix cannot express them.
- Unit C occurs (20 units, 2 haplotypes with long C runs).
- One unknown unit: A+G5T (`CCTCTCTGTGCCGCTGCCGA`, 5 haplotypes).
- Proposal: an empirical body length pmf (total minus 3). Review the suffix/body/prefix split.

**CJD_PRNP.**
- `R22 R3` 417, `R2 R3` 3, one `R2 R2`.
- 41 haplotypes (8.9 %) have a 99 bp array whose last 24 bp is an R3/R4 hybrid
  (`CCCCATGG…GGGGTCAA`), i.e. a 24 bp deletion across the R3/R4 junction. The fixed `r4` segment
  cannot represent it.
- Before modelling it, check against the literature on the 1-OPRD polymorphism; the frequency
  looks high.
- Proposal: chain R2→{R2 0.5, R3 0.5}, and length pmf {2: 4/421, 3: 417/421}.

**SCA27B_FGF14 (#11).**
- Length is bimodal: 8-9 units (178 of 398), then 14-28. 15 haplotypes have 59-193 units.
- Interruption units, counted as haplotypes carrying them: GAG 23, GCA 7, GGA 5, AAA 3, AAG 3,
  AGA 3.
- 29 arrays are not a multiple of 3 (e.g. GAAA).
- Proposal: an empirical length pmf in place of `uniform 6..199`. Under the #11 decision
  (interruptions only with population data), GAG and GCA now have counts and could become units.

Not covered: CEL/MODY8, PLIN4/MRUPAV and TYMS/CPUM have no pack in `packs/`. HTT and RFC1 (#17)
were not run, but adding a pack path to `hprc_r2.sbatch` covers them. Ancestry stratification was
not done.

## Applied (2026-11-13, maintainer-approved)

Through overlays, `pack_merge.py` and `make packs` (cluster); provenance cites this README, the per-locus
JSON and the release 2 indexes at commit `2a7e3a5b1ca1`. New builder overlay fields:
`motifs.population_chain` (replaces a repeat segment's reference-fitted chain) and
`motifs.population_structure` (a note next to every build's reference allele).

| Pack | Change |
|---|---|
| SCA1_ATXN1 | chain = HPRC fit (CTG→ATG 0.0650) |
| SCA2_ATXN2 | chain = HPRC fit (CTG→TTG 0.0870); reference alleles note `(CTG)8 TTG (CTG)4 TTG (CTG)8` (276 of 462) |
| FXS_FMR1 | body pmf from the 342 X haplotypes in the normal band 5-44 (4 longer dropped); 9 weighted classes `hprc_*` = the commonest structures (251 of 346 alleles, 72.5 %), weight = count / 346; the default allele (reference-fitted first-order chain + pmf) takes 27.5 % |
| SCA27B_FGF14 | body pmf from the 398 pure-GAA haplotypes (all inside 6-199) |
| EPM1_CSTB | body pmf {2: 212/460, 3: 248/460} (the 5- and 47-unit haplotypes dropped) |
| CJD_PRNP | chain R2→{R2 0.5, R3 0.5}, end R3; body pmf {2: 4/421, 3: 417/421} |

FMR1 check (500 simulated alleles, seeds 1-250, hg38): AGG count per allele 0 / 1 / 2 / 3 / 4+ =
0.044 / 0.132 / 0.748 / 0.056 / 0.020, against HPRC 0.032 / 0.214 / 0.720 / 0.032 / 0.003. The default
allele's first-order chain under-produces one-AGG alleles and over-produces 3+.

Not modelled: the PRNP 24-bp R3/R4 deletion (41 haplotypes); it is unverified, pending a literature
check. Not applied: the MUC1 refit (#2). Side effect: the opt-in FMR1 classes `zero_AGG`..`three_AGG`
take their remaining-length block from the new base pmf (16-41 instead of 5-44).
A config that gives FMR1 explicit `lengths` or `chain` should also give `class = "default"` (or the
class it means), since the weighted classes are drawn otherwise.

## Reproduce (cluster)

```sh
python3 -I hprc_loci.py manifest assemblies_release2_v1.0.index.csv chains_to_grch38_mc_hprc_r2_v1.0.index.csv > $SC/manifest.tsv
sbatch --array=0-15%8 hprc_r2.sbatch                     # writes $SC/run/part*.jsonl
cat $SC/run/part*.jsonl | python3 -I hprc_loci.py aggregate --out OUT --work $SC/work --tralala BIN packs/<ID>/pack.json...
```
