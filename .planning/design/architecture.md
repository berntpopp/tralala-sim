# tralala architecture (v0.1 design)

**Summary**
- Two crates. `tralala-core` is pure: no file or process I/O, deterministic, no locus code. `tralala` is the binary: CLI, file I/O, external simulators.
- One formalism. A locus pack defines a region as ordered **segments**: `fixed`, `choice`, or `repeat`, where a repeat is a Markov chain over a unit alphabet. Allele-level **classes** replace segments for motif-replacement and insertion alleles. A pure STR is a one-state self-loop.
- Repeat chains are sampled **conditioned on exact length and end state** (backward DP). This fixes MucOneUp's end-block bug A1 and needs no locus-specific end logic.
- Builds (hg19, hg38, T2T-CHM13, any other) are data: a FASTA path in the run config, and a coordinate block per pack. Flanks always come from the reference.
- Simulators see one haploid FASTA each. tralala owns ploidy, sex-dependent copy number, mosaic fractions, coverage split, PCR bias, seeds, read renaming and truth.
- Output: haplotype FASTA, structure truth JSON with a coordinate map, reads, a per-read manifest, and provenance with a fingerprint.

## 1. Crates and modules

```
tralala-core (lib, pure)                      tralala (bin)
├── pack      types, serde, validate()        ├── main     lexopt CLI: validate | simulate | version
├── config    run config types, validate()    ├── io       FASTA(+.fai) reader, FASTA/FASTQ/TSV/JSON writers
├── rng       seed derivation + ChaCha8 +     ├── run      orchestration (below)
│             hand-rolled distributions       └── external CommandAdapter: argv render, spawn, normalise
├── grammar   segment/class sampling,
│             conditioned Markov sampler
├── allele    variant edits + coordinate map
├── sample    genotype: copies, classes, fractions
├── library   coverage split, PCR length bias
├── truth     structure truth, read manifest types
├── adapter   ReadSimulator trait, CommandTemplate model (data), NativeBasic simulator
└── fingerprint  canonical JSON + SHA-256
```

Rules:
- core takes byte slices and structs and returns structs. It does not read files, call `std::process`, read the clock or depend on threads.
- Every random draw goes through `rng::Stream`, derived from (master seed, stream path).
- No locus names appear in code. A test greps the source for `MUC1|HTT|FMR1` and fails on a hit.

## 2. Data flow

```
run.toml ──┐
packs/*.json ──► validate (schema rules + semantic rules; packs/config/adapters) ──► fingerprint
reference FASTA(.fai) per build ──┘                │
                                                   ▼
 1. resolve sample      build, sex → copy number per locus (chrom_class); haplotype specs from config,
                        missing fields sampled; mosaic components carry fractions
 2. sample structure    per haplotype: allele class → segment list → per repeat segment a length L
                        (config or length model) → unit chain via the conditioned sampler
 3. apply variants      unit-level edits in order → mutated sequence + coordinate map
                        (haplotype base ↔ segment/unit/offset ↔ reference coordinate in the flanks)
 4. assemble            flank5 (reference) + segments + flank3 → haplotype FASTA record (patches lie inside the
                        replaced interval, so they document the corrected reference and change no bytes)
 5. library             wgs: quantity_i = coverage × fraction_i × (per-copy share);
                        amplicon: primers from the pack → amplicon per haplotype → PCR weight
                        w_i ∝ fraction_i·(1+E(len_i))^cycles → read counts
 6. reads               per (adapter, haplotype): seed_i = H(master, "reads", adapter, hap, replicate)
                        → adapter.simulate(one haploid FASTA, quantity, seed) → normalise
 7. truth               rename reads tll:{run8}:{hap}:{n}; map origins through the coordinate map →
                        manifest rows (units, variants overlapped, spans_repeat)
 8. provenance          versions, argv, determinism class, input SHA-256s, seeds, fingerprint
```

Each step is a pure function except 4, which reads the reference, and 6, which runs processes. The binary runs haplotypes and adapters in parallel with `std::thread::scope`. Output order is fixed by haplotype and adapter index, so threads never change bytes.

## 3. Conditioned Markov sampler (core of principle 2)

Given transitions `T`, start weights `π`, end states `E` and an exact unit count `L`:
1. Backward table: `B[1][s] = [s ∈ E]` and `B[n][s] = Σ_t T[s][t]·B[n−1][t]`. The cost is O(L·edges), about 10⁴ operations for MUC1 at L = 130.
2. Draw `s₁ ∝ π[s]·B[L][s]`. Draw `s_{k+1} ∝ T[s_k][t]·B[L−k][t]`.
3. If `Σ π·B[L] = 0`, return `Error::NoChainOfLength{segment, L}`.

This gives a chain drawn exactly from the Markov distribution, conditioned on its length and its end state. No forbidden transitions are possible. In the prototype on the real MUC1 table (2000 chains): 0 forbidden transitions, 100% end in "9", 96.9% have V before 6/6p.
- **Pure STR:** `T = {CAG: {CAG: 1}}`, so the sampler returns L copies.
- **Interruptions:** extra states, for example ATXN1 CAT, FMR1 AGG, SCA2 CAA.
- **Position rules that a first-order chain cannot express** (FMR1 "AGG every 9–10") are written either as explicit `choice` and `fixed` segments or as a higher-order state encoding (states `CGG_1..CGG_10`).

ponytail: first-order chains only. Higher order is done by expanding states in the pack, never in the engine.

## 4. Variants and the coordinate map

- **Edit form:** an edit is `{start (1-based in the current unit), del_len, ins}`, applied in order. The MucOneUp catalogue converts to this form exactly; 49 variant-on-unit pairs were checked against MucOneUp's own function.
- **Placement:** a variant goes on `(haplotype, segment, unit index)`.
  - Placement is strict by default: if the target unit is not in `allowed_units`, the run errors.
  - `allowed_indices` expresses position rules such as CEL's proximal repeats.
  - Duplicate targets are errors.
- **Coordinate map:** step 3 emits one record per haplotype segment and unit: `[hap_start, hap_end) → (segment, unit index, unit symbol, edited?)`. Flanks map back to reference coordinates.
  - SNPs are placed through the map after assembly, as flank or unit targets, so the twin gets the same ones (`crate::snp`, docs/outputs.md).
  - The read manifest is computed from this map, so there is no back-translation heuristic (removes MucOneUp finding A6).
- **Pathogenicity classes:** `variant_rules` such as MUC1's net +1 (mod 3) indel, together with `ranges.bands` and `zygosity_rule`, label each haplotype and genotype in the truth file. The labels never influence sampling.

## 5. Adapter trait

```rust
pub struct HaploidJob<'a> { pub fasta: &'a [u8], pub record: &'a str, pub quantity: Quantity,
                            pub seed: u64, pub threads: u32, pub params: &'a BTreeMap<String, String> }
pub enum Quantity { Coverage(f64), Reads(u64) }
pub enum Determinism { Exact, SortedExact, None }
pub enum Origin { NameRegex(String), Maf, Sam, HaplotypeOnly }
pub struct SimReads { pub r1: Vec<FastqRecord>, pub r2: Option<Vec<FastqRecord>>,
                      pub origins: Vec<ReadOrigin>, pub determinism: Determinism,
                      pub tool_version: String, pub argv: Vec<String> }
pub trait ReadSimulator { fn id(&self) -> &str;
                          fn simulate(&self, job: &HaploidJob) -> Result<SimReads, SimError>; }
```

- **`NativeBasic`** lives in core. It produces uniform fragments from one haplotype, in paired or single-end mode, with a substitution rate and fixed Phred qualities, and records the true origin of every read. It makes the binary work end-to-end with no external tool, so it covers the smoke test, CI and goldens.
- **`CommandAdapter`** lives in the binary and is built from a TOML file (config-schema.md §3). It renders argv without a shell, from run-config values and resolved paths only, never from pack strings. It runs the tool, collects outputs by glob, normalises them to FASTQ, and recovers origins as declared. A new simulator is a TOML file, not Rust code.
- The trait is in core, so a future native Rust simulator (for example the port of MucOneUp's empirical error channel) implements it directly.

## 6. Determinism and provenance

- **Seed derivation:** `seed(path) = u64_le(SHA-256("tralala/1\0" ‖ master_le ‖ path))`. Example path: `reads/pbsim3/hap2/rep0`. Each stream is a fresh ChaCha8 generator. Distributions are hand-rolled and pinned by test vectors.
- **Fingerprint:** SHA-256 over the canonical JSON (sorted keys, no whitespace) of {the resolved run config, the content of every pack, every adapter TOML}, plus the SHA-256 of the extracted reference region and of every model file named in adapter params. The seed is part of the run config. Errors fail the run; there is no `error:` sentinel (removes MucOneUp finding A9).
- **Determinism class:** adapters declare their class. A run's provenance records the weakest class it used (verified by double runs in the e2e and `make test-external` tests). NanoSim is `None`.

## 7. Outputs (run directory)

| File | Content |
|---|---|
| `haplotypes.fa` | one record per haplotype: `{locus}.{hap}` |
| `truth.json` | per haplotype: class, segments, unit chain, lengths per segment, variants placed, labels (band, rule), coordinate map, mosaic fraction |
| `reads/L{lib}.{adapter}.R1.fastq[.R2]` (`.fastq.gz` with `[run] gzip = true`) | renamed reads, concatenated in haplotype order |
| `reads/{adapter}.manifest.tsv` | read_id, hap, orig_name, hap_start, hap_end, strand, first_unit, last_unit, variants, spans_repeat, molecule (amplicon artefact or `.`) |
| `provenance.json` | tralala version, fingerprint, seeds by stream, inputs with SHA-256, adapter argv, version and determinism, timings |

ponytail: outputs are written uncompressed; gzipped adapter outputs (`.fq.gz`, `.maf.gz`) are read with flate2 + miniz_oxide (ADR 0008). Write `.gz` when files get large. Truth VCF and caller catalogues (ExpansionHunter, TRGT, LongTR, straglr, strkit) are written by every run (docs/outputs.md).

## 8. Builds

- **Run config:** `[reference.<build>] fasta = ".."` plus an optional `chrom_alias` map (`chr1` ↔ `1`). A `.fai` file is required, read with std only. The engine fetches `[start0 − flank, end + flank)` by seeking.
- **Pack:** a `builds.<build>` block holds the coordinates, the reference allele description and optional `patches`, for loci that are missing or truncated in that build (XYLT1 in hg19/hg38). Patches must lie inside the locus interval, which the sampled segments replace, so they record what the build lacks (and the pack's fixed segments supply it); they never alter flanks.
- A build that a pack lacks is a validation error for runs that select that build. Nothing falls back to liftover.

## 9. What is deliberately not here

See ponytail-ledger.md: molecule artefacts, methylation read tags, multi-locus haplotype regions and BAM input. Capture, GC and paralog reads are a WGS library stage in haplotype space (issue #34, config-schema.md §1).
