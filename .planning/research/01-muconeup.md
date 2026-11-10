# 01 - MucOneUp analysis (Subagent A)

**Summary (read this first)**
- Source: MucOneUp 0.51.0, commit e85ccdf (`/home/bernt-popp/development/MucOneUp`), about 21.6k lines of Python in `muc_one_up/`. Only the abstract of the preprint (doi 10.64898/2026.05.08.723876, bioRxiv, 2026-05-12) was reachable. The full text was not, so everything below comes from the code and `docs/`.
- The core is small and mostly generic: a weighted Markov chain over unit symbols, flank + body + flank assembly, 1-based unit edits, and SNP injection. MUC1 is hard-coded in about 10 places: the start unit "1", the end block V->6/6p->7->8->9, the right flank being added only after "9", the forbidden symbols, the hg19/hg38 enums, the capture region and penalty defaults, the toxic motif, and the diploid-only assumptions.
- Verified bug: the forced end block is spliced onto the body without checking the transition table. In 2000 seeded 60-unit haplotypes there were 494 transitions that `probabilities` does not allow (B->V 216, C->V 79, E->V 61 ...). Eight defined units (5C, K, M, O, S, W, aH, bJ) can never be generated, so two catalogued variants (insG_pos54 on bJ, insA_pos54 on aH) can only be placed through a structure file.
- The best design to carry over is the **molecule pipeline** (`read_simulator/molecules.py`, `molecule_pipeline.py`, `read_truth.py`). The simulator builds the template molecules itself (fragments, amplicons, PCR artefacts, stutter) with exact truth, and an external tool only sequences the templates. This is principle 4 of the brief, already working. The older paths (NanoSim split, Illumina capture penalty applied after alignment, source tracking rebuilt from read names and BAMs) should not be carried over.
- Byte parity with MucOneUp is impossible for anything random: it uses CPython's Mersenne Twister with `random.choices`/`gauss`/`sample`, and numpy for stochastic PCR. Parity tests must use the RNG-free paths: fixed chains, variant application, SNP application, PCR split, ORF/toxic score, SNaPshot, and pbsim3 output for identical template files and seed. Seeded random runs are checked with statistical and structural invariants instead.
- Recommendation: the Markov engine, grammar, length model, edits, SNPs, diploid seeding, PCR bias, molecules and truth become core. Assays, toxic protein, capture models and read profiles become locus-pack or adapter data. Drop the SNP coordinate back-translation heuristics, the duplicated region and seed keys, the provenance try/except scaffolding, the numpy dependency and the second CLI entry points.

---

## 0. Sources and access

| Source | Status |
|---|---|
| Preprint doi 10.64898/2026.05.08.723876 | `doi.org` redirects to `biorxiv.org/lookup/...`. Only the abstract was readable: Markov-chain repeat generation, diploid variant placement, Illumina/ONT/PacBio reads, SNaPshot, "exploratory frameshift analysis", 6 tool-platform combinations x 13 frameshift variants. The methods and numbers were **not accessible**. |
| `docs/guides/*.md` | Used for calibration numbers (capture penalty, toxic motif). |
| Code, tests, `config.json`, `CHANGELOG.md`, `CLAUDE.md` | Read directly. Line numbers refer to commit e85ccdf. |

Ponytail audit: the `ponytail:ponytail-audit` skill loaded and I followed its checklist by hand against the repo (map, bug/risk/scale/test/speed/lean, a concrete case per finding). Its findings are merged into section 4. Assumed load: one researcher running batch simulations on one workstation, not a service.

---

## 1. Generic engine vs MUC1 assumptions

| # | Assumption | Where | Generic replacement in tralala |
|---|---|---|---|
| M1 | Every chain starts at unit "1" | `simulate.py:253` | Grammar `prefix` (fixed list) or start distribution in the locus pack |
| M2 | Symbols {6, 6p, 9, END} are forbidden in the body | `simulate.py:76` | Derived from the grammar: suffix states are excluded from the body |
| M3 | End block: V row restricted to {6,6p}, then the table until "9", max 8 units; fallback `[6\|6p,7,8,9]` when V has no row | `simulate.py:88-116`, `101-104` | Grammar `suffix` (fixed or sampled sub-chain) with a declared terminal state |
| M4 | The body stops at `target - len(end block)`; the block counts toward the target length | `simulate.py:256-267` | Same rule, stated in the grammar spec |
| M5 | The right flank is appended only if the chain ends in "9", with a debug log otherwise | `assembly.py:52` | Always append the suffix flank; a chain that does not end in the terminal state is a hard error |
| M6 | VNTR bounds assume the chain ends in "9" | `simulation_statistics.py:97` | Bounds come from the coordinate map, which tralala records directly |
| M7 | Minimum length 10 is hard-coded in 3 places | `simulate.py:212`, `cli/config.py:64,74`; schema `config.py` (length_model min 10) | Per-pack `length_model.min` |
| M8 | Assemblies are an enum `hg19`/`hg38` with hg38 as default everywhere (about 15 sites) | `config.py:124`, `simulate.py:134,247`, `mutate.py:125`, `cli/commands/simulate.py:53`, `config.py:642` | Per-pack `builds{}` map; T2T-CHM13 is just another key |
| M9 | One locus per config: `constants.<build>.{left,right,vntr_region}` | `config.json:40-50` | `locus_pack.builds.<build>.{flank5,flank3,region}` |
| M10 | The VNTR region is written 3 times: `constants.*.vntr_region`, `reference_genomes.*.vntr_region`, `read_simulation.vntr_region_hg19/hg38` | `config.json:44,49,55,61,569-570` | One field |
| M11 | hg38 MUC1 region hard-coded as the default | `read_simulator/vntr_efficiency.py:25-30` | No default; required from the pack |
| M12 | Capture penalty 0.39 (from 1,043 CerKiD Twist v2 exomes) and VNTR:flank ratio 1.4 (from 20 exomes) as code defaults | `stages/alignment.py:105,279`; `config.json:573`; `docs/guides/vntr-capture-efficiency.md:28-51` | Capture-model parameters in the pack or assay profile, with provenance |
| M13 | Sample BAM/BED keys are named by assembly (`sample_bam_hg19`, `sample_bam_hg38`) | `type_defs.py:137-138`, `config.py:328-345` | Keyed map |
| M14 | Toxic motif `RCHLGPGHQAGPGLHR`, key residues R,C,H, expected 10 repeats, weights 0.6/0.4, cutoff 0.5, all also code defaults | `toxic_protein_detector.py:150-157`, `config.json:631-645` | Protein-consequence module in the MUC1 pack |
| M15 | ORF selection by amino-acid prefix (e.g. `MTSSV`, the MUC1 N-terminus) | `cli/analysis.py:371`, `cli/commands/analyze.py:56-58` | Pack: `protein.orf_prefix` |
| M16 | The frameshift and "toxic" logic has no explicit frameshift model. It finds ORFs on both strands of the whole haplotype and scores the translated variable region against the motif. | `cli/analysis.py:304-416` | Pack module, optional |
| M17 | SNaPshot: dupC-only config, MwoI digest, 7C primer, fluorophore map, mutant pattern `GCCCCCCCCAGC` | `config.json:582-630`, `analysis/snapshot_validator.py` | Assay module in the MUC1 pack |
| M18 | Amplicon primers (Wenzel 2018, PMID 29520014) as a single global `amplicon_params` | `config.json:540-551` | Pack `assays.amplicon[]` (several per locus allowed) |
| M19 | Diploid only: random SNP haplotype choice is "all\|1\|2"; NanoSim split requires exactly 2 sequences; amplicons allow at most 2; chimera partner only when n=2; PCR split is 2-allele | `snp_integrator.py:186-195`, `cli/commands/simulate.py:118`, `utils/diploid_handler.py:131-135`, `amplicon_common.py:97`, `molecules.py:275`, `pcr_bias.py:120-140` | N haplotypes (ploidy is a parameter); PCR split generalised to N alleles via softmax of yields |
| M20 | The left flank contains the MUC1 exon 1 start; mutation offsets are measured from `len(left)` | `mutate.py:127,185` | Same mechanism, generic |
| M21 | Variant catalog positions are 1-based within a 60-bp unit; the `end` field is ignored for `insert` | `config.json:197-502`, `mutate.py:323-328` | Pack variant catalog (see section 2.3 for semantics) |
| M22 | PCR preset `madritsch2025_r10` is calibrated on MUC1 amplicons (-0.056 log-ratio per 60-bp unit) | `read_simulator/pcr_bias.py:33-42` | Pack or assay-profile preset |
| M23 | Read profiles are calibrated on MUC1 data (PRJEB92208) | `muc_one_up/data/read_profiles/*.json` | Adapter or read-profile data, not core |
| M24 | `molecules.py` strand convention is documented as "motif 1 -> motif 9" | `read_simulator/molecules.py:11-14` | Generic: source orientation of the haplotype |

Unit sequences: 36 units, all 60 bp (`config.json:2-39`). Units L, R, S follow Vrbacká et al. 2025 (`tests/test_mutate.py:720-725`, CHANGELOG 0.50.1).

---

## 2. Functional specification

### 2.1 Haplotype generation (Markov)
- **Inputs:** `repeats` {symbol: DNA}, `probabilities` {from: {to: weight > 0}} (weights need not sum to 1, `random.choices` normalises them), target length, RNG.
- **Algorithm** (`simulate.py:209-283`):
  1. Reject a target below 10.
  2. Draw the end block first. If V's row has 6 and/or 6p, start with V, draw 6 or 6p from V's weights restricted to those two, then follow the table (END excluded) until 9. Stuck or longer than 8 units is an error. Without that row, use a uniform 6/6p followed by 7, 8, 9.
  3. The body starts at "1". After each unit, if the count equals `target - len(block)`, append the block and stop. Otherwise draw the next unit from the current row with {6,6p,9,END} removed. An empty row is an error.
  4. Assemble left flank + units (+ right flank if the last unit is 9).
- **Outputs:** sequence plus a chain of (symbol, mutated flag) units. The chain length equals the target exactly.
- **Edge cases:** the junction from the body to V is not checked (bug A1 in section 4). The fallback block is drawn uniformly with no weights. `num_haplotypes >= 1`. `fixed_lengths` must match `num_haplotypes`.
- **Config validation:** transition targets must exist in `repeats` (`config.py:571-582`). There is no check that every reachable state has a row (that only fails at run time) and no reachability check (bug A2).

### 2.2 Length model
- `distribution` must be "normal" (schema enum). Draws are `round(gauss(mean, (max-min)/4))`, rejected until they fall in [min, max], at most 10,000 tries (`distribution.py:43-60`). `median_repeats` is never read. Defaults: 20/130/mean 60.
- CLI `--fixed-lengths`: one value or one per haplotype; `a-b` ranges. Without `--simulate-series`, one random value is picked from each range. With `--simulate-series N`, each range is stepped by N with the end point always included, and the run takes the Cartesian product over haplotypes (`cli/config.py:40-91,248-277`). All iterations share **one** RNG stream (`cli/commands/simulate.py:159,191-204`), so iteration k depends on iterations 1..k-1.
- `--input-structure` file: lines `hap_id<TAB>1-2-...-9`. A trailing `m` on a symbol marks it as mutated. An optional `# Mutation Applied: NAME (Targets: [(h,r),...])` comment is parsed with `ast.literal_eval` (`io.py:19-187`). The chain's start and end are not validated.

### 2.3 Variant application
- **Catalog entry:** `allowed_repeats` (symbols), `changes[]` of {type, start, end, sequence}, optional `strict_mode` (default **false**), `type` (real/synthetic), `citation` (`config.py:258-295`).
- **Targets:** (haplotype, repeat) pairs, both 1-based. Taken from `--mutation-targets` or the structure-file comment; otherwise one random allowed position over all haplotypes (`cli/mutations.py:47-89`). Duplicate targets are an error (`mutate.py:163-168`). Out-of-range indices are an error.
- **Unit coordinates:** start = len(left flank) + sum of current unit lengths before the target. Unit lengths are tracked per haplotype, so length-changing edits on earlier units shift later ones correctly (`mutate.py:152-158,185-186,236`).
- **Target not in allowed_repeats:** strict mode raises an error. Non-strict mode silently replaces the unit with a random allowed symbol, consuming RNG and logging a warning (`mutate.py:190-220`).
- **Change semantics** (positions are 1-based within the *current* unit and are applied in order, so later changes see the new length; `mutate.py:304-353`):

| type | Effect | Bounds |
|---|---|---|
| insert | insert `sequence` **before** position `start` (`end` ignored); start = len+1 appends | 1 <= start <= len+1 |
| delete | remove [start, end] inclusive | 1 <= start <= end <= len |
| replace | replace [start, end] with `sequence` (any length) | same |
| delete_insert | keep `start` and `end`, delete the bases strictly between them, insert `sequence` after `start` | start < end |

  `delete_insert` is not HGVS delins: `delinsAT` (54,56) deletes only base 55. tralala should model this as HGVS-style `{pos, ref_len, alt}` and convert the MUC1 catalog. The tests at `tests/test_mutate.py:691-717` give the HGVS expectations to convert against.
- **Output:** a mutated flag on the unit, plus a map haplotype -> [(repeat index, mutated unit sequence)] written to `*.mutated_unit.fa`.
- **Dual mode** (`--mutation-name normal,dupC`): the first name must be "normal". Normal haplotypes have any structure-file mutation markers stripped. The mutated copy gets the second variant. Output is `*.normal.simulated.fa` plus `*.mut.simulated.fa`, and structure and stats files per variant (`cli/config.py:331-339`, `cli/mutations.py:132-164`, `cli/outputs.py:293-347`).

### 2.4 SNP injection
- **File input:** TSV `hap(1-based) pos(0-based) ref alt`, ACGT only. Ref == alt only warns (`snp_integrator.py:33-127`).
- **Random generation:** density per kb, region `all | constants_only | vntr_only` (default constants_only), haplotypes `all | 1 | 2`. The expected count is len(region) x rate, rounded stochastically. Positions are sampled without replacement; alt is uniform over the 3 other bases (`snp_integrator.py:154-270`). The SNPs are written to `--random-snp-output-file`, numbered per iteration in series mode (`cli/commands/simulate.py:185-190`).
- **Application:** each SNP is skipped with a warning if the haplotype or position is out of range or the ref base does not match (`snp_integrator.py:273-350`). A failure is therefore silent apart from the log.
- **Order with variants:** in single mode SNPs are applied *after* the variant on the mutated sequence. With a SNP file plus a variant, SNPs are applied to a pre-variant copy, then their coordinates are translated onto the mutated sequence. Dual mode does the same for the mut copy. The translation (`cli/outputs.py:46-227`) rebuilds per-unit lengths heuristically (longest common prefix/suffix scoring) and drops SNPs that fall in deleted bases. This is about 180 lines that exist only because the variant step does not emit a coordinate map (finding A6).

### 2.5 Diploid read simulation and coverage balancing
| Path | Diploid handling | Seeds | Where |
|---|---|---|---|
| Illumina (ReSeq + Wessim2-style fragments) | Both haplotypes in one FASTA, one fragment pool. Fragments are picked uniformly over probe (pblat PSL) hits, so balance depends on probe hits per haplotype. | one `read_simulation.seed` for replaceN, illuminaPE, the fragments, and `seqToIllumina` chunk i = seed+i | `stages/fragment_preparation.py:73-188`, `fragment_simulation.py:388-430`, `wrappers/reseq_wrapper.py:42-46,72-85,140-205` |
| ONT NanoSim | **Split**: one FASTA per haplotype, each at coverage desired/2/correction_factor (0.325), then merged | hap1 = seed, hap2 = seed+1 | `utils/diploid_handler.py:47-100,155-342`, `ont_pipeline.py:34-43` |
| PacBio WGS (pbsim3 + ccs) | One pbsim3 call on the multi-FASTA with `--depth` = coverage/num_sequences (pbsim depth is per sequence, so this is balanced) | pbsim one seed; ccs is not seedable (seed+hap is passed and ignored) | `pacbio_pipeline.py:251-270`, `wrappers/ccs_wrapper.py:161-175` |
| Amplicon (PacBio/ONT, pbsim3 template mode) | Extract an amplicon per haplotype, split counts by PCR bias, N template copies per allele | molecule RNG = seed; per-stage seeds via sha256(seed:stage) | `amplicon_common.py:60-180`, `molecule_pipeline.py:150-161` |
| ONT fragments (pbsim3 template mode) | Log-normal fragment lengths. The haplotype is chosen with weight len+L-1 and the start uniform in [-(L-1), len), so every base of every allele is covered evenly regardless of allele length | as above | `molecules.py:300-330`, `ont_fragment_pipeline.py` |

The last row is the generic, correct solution. It is the template for tralala's own fragment and amplicon layer.

### 2.6 PCR length bias
- E(L) = e_max x exp(-alpha x L). Deterministic mode: allele fractions are proportional to (1+E)^cycles, n1 = round(total x frac1), n2 = total - n1. Stochastic mode: a Galton-Watson process with 1000 starting molecules per allele and binomial growth per cycle; cycles must be <= 54 (int64 overflow) (`pcr_bias.py:120-173`).
- Presets: `default` (0.95, 5e-5, 25), `madritsch2025_r10` (0.95, 9.27e-5, 25), `no_bias` (`pcr_bias.py:25-50`). `denaturation_time` is accepted and recorded but unused.
- Each allele is forced to get at least 1 read, so total >= 2 is required (`amplicon_common.py:126-141`). Only 2 alleles are supported.

### 2.7 Capture efficiency (Illumina only)
- Applied **after** bwa alignment, in reference coordinates. Read names of templates touching the VNTR BED are collected, those templates are kept at fraction `penalty_factor` (samtools `--subsample`, hashed by name so mates share their fate), templates touching the non-VNTR BED (capture BED minus VNTR, or ±10 kb flanks) are kept, everything else is dropped, and the parts are merged and indexed (`vntr_efficiency.py:115-188`, `wrappers/samtools_coverage.py:97-181`). Penalty must be in [0.1, 1].
- It is followed by downsampling (`downsample_mode: vntr`): (1) the whole BAM is downsampled so the non-VNTR BED reaches the target coverage, then (2) the VNTR templates are downsampled to non-VNTR x `vntr_to_flanking_ratio` (1.4), with seed+1 (`stages/alignment.py:179-330`).
- **Conflict:** the docs validate penalty 0.39 against a VNTR/flank ratio of about 3.5 (`docs/guides/vntr-capture-efficiency.md:57-82`), while the shipped config then forces 1.4 (CHANGELOG 0.51.0: 204.2x vs 150.7x). With the shipped config the 0.39 step changes the final result only when the ratio after penalty is already below 1.4 (inferred). Both values are recorded here. tralala should keep a single capture model, with values carried in the pack and their provenance stated.

### 2.8 Read profiles, molecule model and truth
- **Read profile JSON** (`read_profiles.py:1-300`): `schema_version, name, platform, calibration, description, provenance, config_overrides, molecules, fragments, errors`. A profile is identified by name or path. Its sha256 is recorded in `config.read_model`, and a mismatch on reload is a hard error.
- **MoleculeModel** (`molecules.py:84-154`): forward_frac, smear (beta-placed junction deletion keeping between min_keep and 0.95 of the molecule), chimera (homologous-fraction junction between the 2 haplotypes), concatemer (amplicon x2), off-target (log-normal pieces from flanks outside the amplicon, never crossing an interval end), and stutter (pmf per `base+len|strand` with an interpolation/extrapolation fallback, `stutter.py`). Rates are validated and the defaults do nothing.
- **Empirical error channel** (`empirical_errors.py`): per-base mismatch/insertion/deletion outside homopolymers, indel-length pmfs, per-strand rates, a log-normal per-read multiplier, and Phred qualities from the error rate x q_scale. This is a **native read simulator already**, worth porting to Rust as the first native adapter.
- **Truth** (`read_truth.py:100-142`): each read is renamed `{base}_h{hap}_m{id:07d}`. The gzipped TSV has columns read_id, hap, molecule_id, kind, strand, src_start, src_end, n_hp_edits, edits (`pos:base:true>new`), detail. A read that cannot be traced is a hard error. Frame inconsistency: for amplicon molecules src_start/src_end are amplicon-relative `(0, len)`, while for fragments and off-target pieces they are haplotype coordinates (`molecules.py:280` vs `:324-329`). tralala should use haplotype coordinates for every kind.
- **Legacy source tracking** (`source_tracking.py`, `stages/source_manifest.py`, `parsers/*`): reconstructs read origin from simulator-specific read names and BAMs plus a companion `simulation_stats.json`, then annotates reads with repeat units, mutations and SNPs from a coordinate map. This is a second truth system (drop it; see section 4).

### 2.9 ORF / frameshift / toxic-protein scoring
- **ORFs:** orfipy on both strands, starts ATG, stops TAA/TAG/TGA, min length aa x 3. The translation uses its own codon table, stops at the first stop codon, and turns unknown codons into X. ORFs are optionally filtered by aa prefix (`cli/analysis.py:304-375`, `translate.py:51-151`).
- **Flanks:** the left and right DNA flanks are translated in 3 frames, and peptide prefixes and suffixes matching the actual ORFs are stripped (`cli/analysis.py:163-288`, about 125 lines of heuristics).
- **Score:** sliding windows of motif length with Hamming identity >= 0.8 count as repeats. repeat_score = mean identity x min(count, 10)/10. Composition similarity = 1 - Σ|f - f_ref| / Σ f_ref over R, C, H, where the reference is the motif x 10 and the result is clamped at >= 0. overall = 0.6 x repeat + 0.4 x composition; toxic if overall > 0.5 (`toxic_protein_detector.py:64-267`). Output is `*.orf_stats.json` per ORF header.
- The docstring for `composition_similarity` says "wild-type" but the function is called with the toxic reference (`:121-143` vs `:246-252`). The biological correctness of the motif is (unverified) here.

### 2.10 SNaPshot simulation
- **PCR:** exact-match sites for the forward primer and the reverse-complemented reverse primer. Every forward<reverse pair inside the size range is a product. Products are classified mutant, normal or other by substring pattern, sorted mutant-first and then **truncated to max_products** (`snapshot_validator.py:64-156`).
- **Digest:** Bio.Restriction enzyme search; products with no site survive (`:178-271`).
- **Extension:** first exact primer match, the next base maps to a dye/colour (`:274-370`). The workflow reports a detected/not-detected summary (`:422-503`). Assay data only.

### 2.11 Provenance and fingerprint
- `simulation_stats.json` holds software version, `sha256:` of the RFC 8785 canonical JSON of the config, seed, ISO timestamps, duration and sanitised argv (`provenance.py:264-376`). The fingerprint drops the whole `tools` section and the keys in `PATH_KEYS`, which include **`model_file`, `training_data_path`, `reseq_model`, `sample_bam_*`** (`config_fingerprint.py:41-63,145`). Any error yields an `error:...` string instead of failing.
- When no seed is given, one is drawn from SystemRandom and written into `config["seed"]` (`cli/config.py:140-147`), so the fingerprint includes the seed.

### 2.12 Batch and series modes
- `simulate`: series via a Cartesian product (2.2).
- `reads illumina|ont|pacbio|amplicon` and `analyze orfs|stats|snapshot-validate|vntr-stats` take several FASTAs. Output names are derived from the input stems, and duplicate stems are rejected (`cli/outputs.py:243-269`, `cli/commands/reads.py:27-108`).
- `analyze vntr-stats` estimates a transition table from a TSV of chains (`analysis/vntr_statistics.py`). This is useful as a tralala `fit-transitions` tool for building packs.

---

## 3. Keep / plugin / drop

| Feature | Decision | Justification |
|---|---|---|
| Weighted Markov body + prefix/suffix grammar | **core** (fix A1) | Generic; it is principle 2 of the brief. The junction must be conditioned on reaching the suffix (backward-feasible sampling, or rejection with a bounded retry count) |
| Assembly flank+units+flank, unit coordinate map | **core** | The coordinate map should be a first-class output; that removes the heuristics behind A6 |
| Length model (normal, truncated) | **core**, add `empirical` pmf and `fixed` | `median_repeats` is dead. Packs need empirical allele distributions |
| Fixed lengths, ranges, series (Cartesian) | **core** | Benchmark sweeps. Use one derived seed per iteration (`sha256(seed:iter)`) instead of a shared stream |
| Structure-file input (chains + markers) | **core**, new format | Replace the comment parsed with `ast.literal_eval` by a TSV/JSON truth file |
| Variant catalog with 1-based unit edits, allowed units, duplicates rejected | **core**; strict by default | Convert to HGVS-like `{pos, ref, alt}`; drop silent random conversion or make it explicit |
| Dual wildtype/variant output | **core** (generalised as "emit the WT twin") | Paired negative controls are central to benchmarking |
| SNP file + random SNPs | **core**; regions from grammar segments; N haplotypes | Apply SNPs and variants in one coordinate-mapped pass and drop the back-translation (A6) |
| Diploid split + per-haplotype seeds | **core** (tralala owns it) | Every simulator gets one haploid sequence at a fixed per-haplotype depth; seed = f(run seed, hap, stage) |
| NanoSim correction factor 0.325 | **adapter config** | Model-specific fudge factor; belongs in the NanoSim adapter entry |
| PCR length bias (deterministic/stochastic) | **core**, N alleles | Locus-agnostic. Presets go into packs/assay profiles. Replace numpy with the tralala RNG. Drop `denaturation_time` |
| Amplicon extraction by primers | **core** mechanism, primers in pack | Add mismatch tolerance or explicit failure semantics when a SNP hits a primer site (inferred need) |
| Molecule model (smear/chimera/concatemer/off-target/stutter) | **core** | Generic library artefacts with exact truth; chimera generalised to N haplotypes |
| Empirical error channel | **native adapter** (Rust, first native simulator) | Pure, seedable, calibrated; fits the adapter trait |
| pbsim3 template / wgs, NanoSim, ReSeq, ccs | **adapter** (command templates) | Section 6 |
| Illumina Wessim2 probe capture via pblat + sample BAM | **adapter/plugin** (optional) | Heavy (sample BAM, pblat, faToTwoBit). A simple haplotype-space capture model in core covers most needs |
| Capture penalty applied after alignment in reference coordinates | **drop**; replace with a haplotype-space capture weight per grammar segment, applied when fragments are sampled | Needs alignment, uses MUC1 defaults, duplicates the 1.4 downsampling, and truth is lost when reads are removed after simulation |
| Ratio downsampling (`vntr` mode) | **drop** (same reason) | Reached instead through a per-segment depth target at fragment sampling |
| Read profiles (versioned JSON + sha256) | **core format**, profile data in packs/adapters | Good provenance pattern |
| Truth manifest from molecules | **core** | One truth system, haplotype coordinates for all kinds |
| Legacy source tracking (name parsers, coordinate map from stats JSON) | **drop** | Second truth system; brittle (depends on read-name formats) |
| ORF + toxic score | **MUC1 pack plugin** (protein-consequence module) | Locus-specific; keep the scoring formula as a pack-level module spec |
| SNaPshot | **MUC1 pack assay plugin** | Locus-specific |
| `analyze vntr-stats` (fit transitions) | **core tool** (pack-building) | Generic |
| Provenance + RFC 8785 fingerprint | **core**, simplified | Hash the canonical pack + run config including model-file *content hashes*; fail hard instead of returning `error:` strings |
| Auto-migration of old config formats (flat constants, reference_genomes) | **drop** | No legacy users in tralala |
| `MUCONEUP_ENABLE_PROVENANCE` flag, ImportError fallbacks, try/except on every field | **drop** | Bloat (A9) |

---

## 4. Ponytail audit, merged (what not to carry over)

What this repo does: a Python CLI that builds diploid MUC1 VNTR haplotypes from a weighted Markov chain, places catalogued variants and SNPs, and drives external read simulators with truth tracking. Assumed load: a single user running batch jobs.

**Must fix (do not port the behaviour)**

| # | Finding | Evidence | Concrete case | tralala fix |
|---|---|---|---|---|
| A1 | The forced end block creates transitions the model forbids | `simulate.py:256-267` (body stops at `target-len(block)` and appends V regardless of the last body state) | Seeded run (`random.Random(1)`, 2000 x 60 units, shipped config): 494 forbidden transitions, B->V 216, C->V 79, E->V 61, G->V 60, D->V 57 | Sample the body conditioned on reaching the suffix start in exactly k steps (backward DP over k x states; cheap for <= 200 units) |
| A2 | 8 units cannot be generated and their variants cannot be placed randomly | `config.json:2-39` vs `66-189` | 5C, K, M, O, S, W, aH, bJ have no incoming transition; `--mutation-name insG_pos54` without targets always fails with "No repeats match" (`cli/mutations.py:82-86`) | Pack validation: warn on unreachable units and error when a catalog variant has no reachable allowed unit |
| A3 | A chain that does not end in "9" silently loses the right flank | `assembly.py:52-55` (debug log only) | A structure file ending in "8" gives a haplotype with no 3' flank, so later primer/VNTR-bound steps fail far from the cause | Grammar check: hard error |
| A4 | The hg19 VNTR region looks inconsistent with hg38 (unverified) | `config.json:44,49` | hg38 spans 3,753 bp; hg19 `155160963-155162030` spans 1,068 bp, although the start offset (27,524) predicts an end near 155,164,715 | Re-derive per build with provenance (Subagent for the MUC1 pack) |
| A5 | The fingerprint ignores error-model files | `config_fingerprint.py:41-63` | Swapping `ERRHMM-SEQUEL.model` for another model keeps the same `sha256:` | Hash file contents, not paths |

**Should fix (do not carry over)**

| # | Finding | Evidence | Fix |
|---|---|---|---|
| A6 | About 180 lines of heuristic SNP back-translation across indels (LCP/LCS scoring) | `cli/outputs.py:30-227` | Emit a coordinate map from the edit step; apply SNPs in WT coordinates and lift them over exactly |
| A7 | Silent random unit conversion is the default (`strict_mode=false`) | `mutate.py:139,190-220` | Strict by default; conversion only as an explicit option |
| A8 | Seed spread across about 8 keys (top-level, read_simulation, nanosim_params, pacbio_params, ont_amplicon_params, ont_fragment_params, vntr_capture_efficiency, downsample_seed) with an implicit 42 fallback | `stages/alignment.py:98-101,174-176`, `cli/commands/reads.py:140-147,412-418` | One run seed; derive every stream with `stage_seed`-style hashing (`molecule_pipeline.py:150-161`, the one good pattern) |
| A9 | Provenance scaffolding: env flag, ImportError fallback, try/except around each field, `error:` sentinel strings | `provenance.py:44-66,264-376`; `config_fingerprint.py:206-245` | Plain functions that fail loudly |
| A10 | Two truth systems (source tracking vs molecule truth) and legacy plus truth-tracked amplicon paths kept in parallel | `read_simulator/source_tracking.py` (638 lines), `parsers/*`, `amplicon_pipeline.py:187-233,286+` | One molecule-based path |
| A11 | Region and assembly duplication (3 copies of the VNTR region, assembly-suffixed keys) | M10, M13 | One field per build |
| A12 | Capture penalty and ratio downsampling stacked; the docs (ratio about 3.5) and config (1.4) disagree | section 2.7 | One haplotype-space capture model |
| A13 | Flank peptide stripping heuristics (about 125 lines) | `cli/analysis.py:163-288` | The pack declares the protein coordinates (CDS start in the 5' flank), and the variable region is cut by coordinates |
| A14 | Extra entry points: `toxic_protein_detector.main`, `simulation_statistics.__main__` demo, `read_simulation.py:228` | lines cited | Only one CLI |
| A15 | numpy is used for one stochastic PCR loop | `pcr_bias.py:158-160` | Binomial from the core RNG |
| A16 | Dead fields: `median_repeats`, `denaturation_time`; second codon table next to Biopython's | `config.py:247`, `pcr_bias.py:68`, `translate.py:51` | Delete |
| A17 | Hard 60 s timeouts on reseq/samtools/bwa index | `wrappers/reseq_wrapper.py:46,85`, `samtools_coverage.py:59,207,210`, `samtools_core.py:45,52`, `bwa_wrapper.py:65` | Timeouts configurable per adapter; default none |
| A18 | Illumina fragment loop silently drops fragments clipped below `min_fragment`, so fewer than `read_number` pairs are produced | `fragment_simulation.py:388-419` | Count and report the shortfall, or resample |
| A19 | Truth coordinates differ by molecule kind | `molecules.py:280` vs `:324-329` | Haplotype coordinates everywhere |
| A20 | SNaPshot keeps mutant products first and then truncates, so the product list is biased | `snapshot_validator.py:126-141` | Truncate before classifying, or report the totals |

Smaller items left out: about 6 (docstring and code disagreements, e.g. `docs/getting-started/concepts.md:60` shows a chain that skips 4-5-C, which the table requires).
Verdict: the engine is sound; fix A1 first in the tralala design. Lean: the read_simulator alone is 12.3k lines. I estimate tralala can drop about 3-4k lines' worth of behaviour (A6, A9, A10, A13, A14) (inferred), and the numpy dependency.

---

## 5. Golden and parity test candidates

Rule: random outputs cannot match byte for byte (CPython MT19937 + `choices`/`gauss`/`sample`/`betavariate` vs a Rust RNG). Port the RNG-free cases exactly and the random cases as invariants.

| # | Test (file:line) | Input / seed | Observable to match in tralala | Kind |
|---|---|---|---|---|
| G1 | `tests/test_mutate.py:691-717` `test_shipped_published_variants_match_hgvs` | Shipped units; flanks "LL"/"RR"; target (1,1) | The mutated unit equals the HGVS expectation for dupC, insCCCC, insG, insG_pos58 (X, B), insG_pos54 (bJ), insA_pos54 (aH), insC_pos23 (A, E), ins16bp (C), del18_31 (X), dupA (X, C) | exact |
| G2 | `tests/test_mutate.py:669-686` | `*_benign` catalog entries | Length change % 3 == 0 | exact |
| G3 | `tests/test_mutate.py:395-487` | Several length-changing edits applied in ascending vs descending target order | Identical final sequence | exact |
| G4 | `tests/test_mutate.py:529-617` | Sequential edits on the same/next repeat; `_repeat_lengths` tracking | `LLWBCDZRR`, `LLAGAAATCCCRR`, lengths [5,4] | exact |
| G5 | `tests/test_mutate.py:620-664` | Multi-op change with growth then replace; shrink then out of bounds | `AXYZWATT`, `LLAXYZWATTRR`; error on shrink | exact |
| G6 | `tests/test_simulate.py:405-424` | Shipped config, `Random(179)`, 300 x 40 units | len == 40, ends 8-9, >= 90% have V before 6/6p, at least one 6p->8 | invariant. Add: **no forbidden transitions** (fails today, A1) |
| G7 | `tests/test_simulate.py:426-439` | Tables that cannot reach 9 | Error naming the stuck state | exact (error class) |
| G8 | `tests/test_simulate.py:148-235` (`simulate_from_chains`) | Fixed chains | Sequence = flank + concatenated units + flank | exact |
| G9 | `tests/read_simulator/test_pcr_bias.py:14-47,166-176` | Deterministic split, presets | 500/500 for equal lengths; swapping alleles mirrors the split; totals preserved; madritsch slope -0.056 ± 0.006 per 60 bp | exact |
| G10 | `tests/read_simulator/test_molecules.py:248-290` | Fragment sampler | Haplotype balance, uniform coverage along the source, equal depth for alleles of different length | invariant |
| G11 | `tests/read_simulator/test_molecules.py:31-120` | Stutter tables | pmf validation, full-run deletion, case kept, N runs untouched | exact |
| G12 | `tests/read_simulator/test_read_truth.py:61-110` | MAF and FASTQ fixtures | Unique ids, a hard error on an untraceable read or a duplicate MAF read | exact |
| G13 | `tests/e2e/test_legacy_amplicon_golden.py:55-58,90` | `simulate --seed 42 --fixed-lengths 40 --mutation-name dupC --mutation-targets 1,20`, then `reads amplicon --platform ont\|pacbio --coverage 100 --seed 42` | md5 ONT `8e69141acbc40cf353c50d67bbd15336`, HiFi `20a1c81018a5158ae8fb2240799ddce4`. **Adapter parity**: feed tralala's pbsim3 adapter MucOneUp's exact template FASTA and seed; reads must be byte-identical | exact (adapter) |
| G14 | `tests/read_simulator/test_legacy_amplicon_identity.py:273-278` | Fake pbsim3 | Exact template FASTAs and argv recorded per platform; this is the command-template contract | exact (argv) |
| G15 | `tests/test_toxic_protein_detector.py:25-290,363` | Synthetic peptides | Repeat count, identity, composition, overall score and flag; independent of record order | exact (float tolerance) |
| G16 | `tests/test_snapshot_validator_integration.py:27-150` | `simulate --mutation-name normal,dupC --mutation-targets 1,20 --fixed-lengths 27 --seed 42` | Mutant: detected, at least 1 Black peak, "DETECTED" in summary; normal: not detected | invariant (MUC1 pack) |
| G17 | `tests/test_snp_integrator.py` (apply/parse) | TSV fixtures | Ref mismatch skipped, bounds, 1-based haplotype / 0-based position | exact |
| G18 | `tests/test_config_fingerprint.py` | Configs with reordered keys | Same hash for reordered keys, different for changed values | invariant (the hash value itself will differ: new schema) |

---

## 6. External tools (adapter design input)

All tools are configured as command strings (e.g. `mamba run -n env_x tool`), split with shlex when they contain spaces, and run without a shell (`read_simulator/command_utils.py:12-80`, `config.json:503-513`).

| Tool | Invocation (behaviour) | Seed | Haploid? / diploid split | Inputs -> outputs |
|---|---|---|---|---|
| ReSeq2 `replaceN` | `-r in.fa -R out.fa` | `--seed` | whole multi-FASTA | FASTA -> FASTA without N |
| ReSeq2 `illuminaPE` | `-r fa -s model --stopAfterEstimation --writeSysError out.fq` | `--seed` | whole | systematic-error profile |
| ReSeq2 `seqToIllumina` | `-j threads -s model -i fragments.fa -o reads.fq`; fragment headers carry `id 1;len;tendencies;rates` | `--seed` (+i per chunk for legacy ReSeq 1.x) | fragments chosen by MucOneUp | interleaved FASTQ, split into R1/R2 by MucOneUp with name checks |
| faToTwoBit, pblat | 2bit of the haplotypes; pblat of sample-BAM-derived probe reads, min score/identity 95 | none | whole | PSL probe hits |
| samtools | collate/fasta of the sample BAM; depth `-a -r/-b`; view `-L/-N/-U`; `--subsample` with seed; merge; sort; index | `--subsample-seed` (`utils/samtools.py`) | n/a | BAM ops |
| bwa mem | `mem -t -R @RG ref r1 r2` piped into `samtools sort` | none | n/a | BAM |
| NanoSim `simulator.py genome` | `-rg ref -c model -o prefix -t threads -x coverage --fastq` (+ min/max length options) | `--seed` | **haploid per call**; MucOneUp splits and uses seed/seed+1, coverage/2/0.325 | FASTQ (read names encode source) |
| minimap2 | `-ax map-ont\|map-hifi -t -R @RG` piped into samtools view `-F` and sort | none | n/a | BAM |
| pbsim3 wgs | `--strategy wgs --method errhmm\|qshmm --errhmm\|--qshmm model --genome fa --depth d --pass-num n --accuracy-mean --length-*` | `--seed` | one call on the multi-FASTA; depth = coverage/n_seq (per sequence) | SAM/BAM per sequence (`prefix_000k`), MAF |
| pbsim3 templ | `--strategy templ --template templates.fa --pass-num n --accuracy-mean [--difference-ratio --id-prefix]` | `--seed` | templates built by MucOneUp (all haplotypes in one file) | FASTQ (pass 1) or BAM (pass >= 2) + MAF read->template |
| ccs | `--min-passes --min-rq --num-threads` | **not seedable** | per haplotype BAM | HiFi BAM -> FASTQ |

Adapter implications: (a) the template-mode contract (tralala writes a molecule FASTA, the tool returns reads plus a read->template map) covers pbsim3 and the native empirical channel and keeps truth exact. (b) Whole-genome modes need a declared depth semantic per tool: NanoSim depth scales with length, pbsim3 depth is per sequence. (c) The adapter spec must flag unseedable tools (ccs) so provenance records them as non-reproducible steps. (d) There is no stable read-name contract across tools, which is why template mode with a returned map is preferred.

---

## 7. Not verified
- Preprint methods, figures and benchmark numbers: full text inaccessible.
- The hg19 VNTR coordinates (A4) and whether the hg19 flanks match GRCh37.
- Biological correctness of the toxic motif `RCHLGPGHQAGPGLHR` and of SNaPshot primer positions (taken from config and docs only).
- Calibration claims (penalty 0.39 from 1,043 exomes, ratio 1.4 from 20 exomes, NanoSim factor 0.325) are taken from code comments and docs; I did not re-check them.
- No external tool was run; the golden md5s (G13) were not reproduced here.
