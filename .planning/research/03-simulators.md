# 03 — Read simulators, adapter interface, what tralala owns

**Summary**
1. No simulator in the survey gives truthful diploid tandem-repeat data by itself. Most take one haploid FASTA. The ones that "support ploidy" (wgsim, DWGSIM, NEAT, Mason) do it by adding their own random mutations, which tralala must switch off.
2. **NanoSim's `--seed` does not make runs reproducible.** `simulation()` reseeds `random` and `numpy` from OS entropy before it forks each worker (`src/simulator.py:1590-1591`), even with `-t 1`. Also, `if args.seed:` (lines 2235-2237) ignores seed 0. tralala must mark NanoSim runs non-deterministic.
3. PBSIM3 applies `--depth` to **each FASTA record** (`len_quota = depth*genome.len`, `pbsim.cpp:705`). It also names reads `S{rec}_{n}`, so two separate runs produce the same names. Seeding (`srand`/`rand`) is reproducible on one libc and single-threaded.
4. ReSeq2 seeds each block deterministically (`Simulator.cpp:2380, 2552`). But `illuminaPE` with `-j>1` appends reads to the output in whatever order the threads finish (`Simulator.cpp:212-223`). Fix this with `-j 1`, or sort by read name afterwards (inferred). `seqToIllumina` writes blocks in order (`Simulator.cpp:178-190`) and keeps the read IDs the caller gives it, so it is the best fit for a truth-tracked Illumina adapter.
5. Seed 0 or -1 means "random" in wgsim, DWGSIM, squigulator, NanoSim and InSilicoSeq. Derived seeds must therefore fall in a per-tool `[seed_min, seed_max]` range.
6. Because tralala runs **one invocation per haplotype**, it always knows which haplotype a read came from. Only position and strand have to be recovered: from the read name, from MAF/SAM output, or not at all.
7. Minimal trait: `simulate(&HaploidJob) -> SimOutput`. One generic `CommandAdapter` reads a TOML template. ReSeq2, NanoSim and PBSIM3 are written out in full in §3.3.
8. tralala must own these, because no tool does them correctly: splitting coverage across haplotypes, deriving per-haplotype seeds, length-dependent PCR/amplicon and capture bias, rewriting read names, merging outputs, and the truth manifest.

---

## 1. Simulator comparison

Dates are the latest push and release from the GitHub API (`gh api repos/<r>`, queried 2026-11-10) unless noted otherwise. "Byte-identical" means: same seed, same thread count, same binary and same platform.

| Tool | Platforms | Input | Outputs + truth | Seed / determinism | Ploidy / haploid assumption | Quantity control | Maintenance | Licence | Minimal invocation |
|---|---|---|---|---|---|---|---|---|---|
| **ReSeq2** 2.0.4 (local `/home/bernt-popp/development/ReSeq2`) | Illumina PE | FASTA + `.reseq` profile learned from a BAM (`-s`), optional `.ipf` (`-p`) | R1/R2 FASTQ. The read name encodes `ReseqRead{block}_{n}[_allele{a}]:{start}:{ref}:{end}:{tile}:1337:1337 {CIGAR} E{errors}` (`Simulator.cpp:601-628`). `seqToIllumina` keeps the caller's ID: `@{id} {cigar} E{n}` (`docs/user-guide/error-model.md:34-36`) | `--seed`. With no seed it uses `TrueRandom()` (`cli/cli_common.cpp:39-49`). Per-block seeds come from `block_seed_gen_` ("reproducible seeds to each block", `Simulator.cpp:2551-2553`). Under `illuminaPE -j>1` the output order is not deterministic (`Simulator.cpp:212-223`; inferred, not run). `seqToIllumina` writes blocks in order (`Simulator.cpp:178-190`) | Haploid by default. `--vcfSim` gives multi-allele simulation, and reads get an `_allele{n}` tag (`Simulator.cpp:610-611`) | `-c` coverage **or** `--numReads` pairs (`cli/illumina_pe.cpp:388-398`) | Active: v2.0.4 released 2026-11-09 | MIT (`LICENSE`) | `reseq2 illuminaPE -j 1 -r hap.fa -s prof.reseq -c 30 --seed 7 -1 R1.fq -2 R2.fq` |
| ReSeq 1.1 (upstream) | Illumina PE | as above | as above | `--seed`. MucOneUp reports a deadlock in `seqToIllumina` above 10,000 fragments (`reseq_wrapper.py:95-97`) | haploid | -c / --numReads | Unmaintained, last push 2022-08-17 | MIT | — |
| **ART** (MountRainier 2016.06.05) | Illumina (also 454, SOLiD) | FASTA + built-in or custom profile | FASTQ, `.aln`, optional SAM (`-sam`) and error-free SAM (`-ef`) (`art_illumina_README:69,86,102`) | `-rs`. Defaults to system time (`art_illumina.cpp:416-418`, `srand`). Single-threaded, so reproducible on one libc (inferred) | haploid. `-f` applies **per sequence** | `-f` fold coverage **or** `-c` reads per sequence (`README:67,72`); `-amp` amplicon mode | Frozen since 2016 (bioconda recipe `art/meta.yaml`) | GPLv3 (`GPLv3.txt` in tarball) | `art_illumina -ss HS25 -i hap.fa -p -l 150 -f 30 -m 400 -s 50 -sam -rs 7 -o out` |
| art_modern 1.5.1 | Illumina (ART profiles) | FASTA + ART profile | FASTQ/FASTA/SAM/BAM/PWA | `--i-seed`. The docs say: "use the same number of threads, number of MPI progress … with the same seed" (Usage doc, `--i-seed`) | haploid | `--i-fcov` | Active, release 2026-07-31 | GPL-3.0 | `art_modern --mode wgs --i-file hap.fa --i-fcov 30 --i-seed 7 --parallel 1 --o-fastq out.fq` (flags partly unverified) |
| **wgsim** | Illumina-like (uniform errors) | FASTA | Two FASTQs. The name encodes `{ref}_{start}_{end}_{err…}_{n}/1` (`wgsim.c:359`) | `-S`. A value ≤0 falls back to time (`wgsim.c:430-432`, `srand48`) | **Adds its own mutations by default**: `-r 0.001`. The default "diploid" mode picks `rseq[0/1]` at random (`wgsim.c:300`), and `-h` is haplotype mode. tralala must pass `-r 0 -R 0 -X 0` | `-N` read pairs only | Unmaintained, last push 2021-09-03 | MIT (`wgsim.c:1-18`) | `wgsim -r 0 -R 0 -X 0 -N 10000 -S 7 hap.fa r1.fq r2.fq` |
| **DWGSIM** 0.1.16 | Illumina, SOLiD, Ion Torrent | FASTA | FASTQ (bwa/bfast), `.mutations.vcf` (`dwgsim.c:1146`). The name encodes the positions | `-z`. -1 means time (`dwgsim_opt.c:385-393`, `seed48`) | Mutations on by default (`-r 0.001`), plus 5% random reads (`-y 0.05`) (`dwgsim_opt.c:52,57`). `-H` is haploid mode | `-C` coverage **or** `-N` (`dwgsim_opt.c:216-217`) | Active, release 2025-11-24 | GPL-2.0 | `dwgsim -H -r 0 -y 0 -C 30 -z 7 hap.fa out` |
| **Mason2** (`mason_simulator`, SeqAn 2.5.3) | Illumina, 454, Sanger | FASTA, optional VCF of haplotypes | FASTQ + SAM/BAM truth (`-oa`) | `--seed` **defaults to 0**, so it is deterministic by default. Thread *i* uses `seed + i*seed-spacing` (`mason_simulator.cpp:1155`), so the output depends on `--num-threads` and `--chunk-size` (inferred) | Haplotypes from a VCF. Only the first individual is used (`mason_options.cpp:368`) | `-n` fragments only (required, `mason_options.cpp:1132-1134`) | SeqAn2 is in maintenance mode, release 2026-03-18 | BSD-3 (SeqAn, unverified for the app) | `mason_simulator -ir hap.fa -n 10000 --seed 7 -o r1.fq -or r2.fq -oa truth.sam` |
| **InSilicoSeq** 2.0.1 | Illumina (HiSeq/MiSeq/NovaSeq KDE models) | FASTA genomes + `.npz` model | R1/R2 FASTQ, VCF. Name `{record}_{i}_{cpu}/1` (`iss/generator.py:150`) | `--seed`. Worker *k* seeds `seed+k` (`generator.py:234-236`), so output depends on `--cpus`. `if seed:` skips seed 0 (`generator.py:397`). With several genomes the default abundance is random | haploid. Multi-record input gets an abundance distribution | `--n_reads`, `--coverage`, abundance files (`iss/app.py:279-326`) | Pushed 2026-10-28, last release 2024-02-23 | MIT | `iss generate -g hap.fa -m miseq -n 20000 --seed 7 --cpus 1 -o out` |
| **NEAT** 4.8.0 | Illumina-like | FASTA + YAML config, learned models | FASTQ, golden BAM, golden VCF (`README.md:253-254`) | `rng_seed`. With `threads>1` contigs are split into chunks (`README.md:208,212-213`). Determinism across thread counts is unverified | `ploidy` (default 2) **with its own mutations** (`README.md:176`). Set the mutation rate to 0 and ploidy to 1 | `coverage` | Active, release 2026-11-03 | BSD-3 (`LICENSE.md`) | `neat read-simulator -c cfg.yml -o out` (cfg: `reference`, `ploidy: 1`, `coverage`, `rng_seed`, `mutation_rate: 0`) |
| pIRS | Illumina | FASTA + profile | FASTQ + info | unverified | Diploid by generating SNP/indel heterozygosity itself (unverified) | coverage | Stale, last push 2023-12-18 (`galaxy001/pirs`) | GPL-2.0 | — |
| **NanoSim** v3.2.3 | ONT | FASTA + trained model prefix (`-c`) | `{prefix}_aligned_reads.fastq`, `{prefix}_unaligned_reads.fastq`. Name `{ref}_{pos}_{aligned/unaligned/perfect}_{idx}_{F/R}_{head}_{mid}_{tail}` (`README.md:686-694`) | **Not reproducible.** `--seed` is applied (`simulator.py:2235-2237`, skipped for 0), then overwritten by `np.random.seed(); random.seed()` per worker (`:1590-1591`). Verified in source, not run | haploid. Multi-record input is sampled together | `-x` coverage overrides `-n` (`simulator.py:2098`). Real coverage differs from requested; MucOneUp uses a correction factor (`diploid_handler.py:47-90`) | Pushed 2026-03-12, release 2025-02-07 | GPL-3.0 (`LICENSE`) | `simulator.py genome -rg hap.fa -c model/training -o out/sim -x 30 -t 1 --fastq` |
| **Badread** v0.4.2 | ONT, PacBio (error presets) | FASTA. Header `depth=` sets relative weight | FASTQ to **stdout**. Name is a UUID drawn from the seeded RNG; the comment holds `{contig},{strand},{start}-{end} length= error-free_length= read_identity=` (`badread/simulate.py:73-79,99`) | `--seed` gives "deterministic output" (`__main__.py:109-110`; `simulate.py:34-36`). Single process | haploid | `--quantity 30x` or `250M` | Active, release 2026-04-22 | GPL-3.0 | `badread simulate --reference hap.fa --quantity 30x --seed 7 > r.fq` |
| **PBSIM2** | PacBio CLR, ONT | FASTA + HMM model | `{prefix}_{0001}.fastq`, `.maf` per record (`pbsim.cpp:554,560`) | `--seed`, default `time(NULL)` (`:191,363,391`), `srand` | haploid. Depth per record | `--depth` | Stale, last push 2023-07-22, no releases | GPL-2.0 | `pbsim --hmm_model P6C4.model --depth 30 --seed 7 --prefix out hap.fa` |
| **PBSIM3** v3.0.5 | PacBio CLR/HiFi (multi-pass + `ccs`), ONT | FASTA + ERRHMM/QSHMM model; sample FASTQ optional | Single pass: `{prefix}[_{0001}].fq.gz` + `.maf.gz` + `.ref`. Multi-pass: SAM/BAM (`pbsim.cpp:705-725,771-788`; `README.md:203-213`). Name `{id_prefix}{rec}_{n}` or `/…/{pass}` (`:1867,2322`), with default prefix `S` (`:1536`) | `--seed`, default `time(NULL)` (`:253,417,543`), `srand`/`rand`, single-threaded, so reproducible on one libc (inferred) | haploid. **Depth applies per record** (`:705`) | `--depth` only | Pushed 2025-04-22, release 2025-02-18 | GPL-2.0 | `pbsim --strategy wgs --method errhmm --errhmm ERRHMM-ONT.model --depth 30 --genome hap.fa --seed 7 --prefix out/sim` |
| SimLoRD | PacBio CLR/CCS | FASTA | FASTQ + SAM (`--sam-output`) | **No seed option** in `simlord.py` (argparse, lines 665-728, grep found no `seed`), so it is non-deterministic | haploid | `-n` or `-c` (`:676-678`) | Bitbucket, updated 2023-03-27 | unverified (LICENSE not fetched) | `simlord -rr hap.fa -c 30 -so out.sam out` |
| Squigulator v0.5.0 | ONT raw signal (R9/R10, RNA) | FASTA | BLOW5 signal; `-q` writes perfect FASTA; `-c` PAF/SAM truth. **Needs a basecaller** to produce reads | `--seed`. 0 means autogenerate; "same seed will produce same results" (`docs/man.md:29`) | haploid. The README shows bcftools consensus per haplotype for ploidy 2 (`README.md:122-127`) | `-n` reads or `-f` coverage | Active, release 2026-02-26 | MIT | `squigulator hap.fa -x dna-r10-prom -o s.blow5 -f 30 --seed 7 -q truth.fa` |
| DeepSimulator 1.5 | ONT (signal + basecall) | FASTA | FASTQ via Albacore/Guppy | unverified | haploid | read count | Abandoned: last push 2020-10, release 2019 | no SPDX | — |
| CycSim (2025) | HiFi, ONT Q20, CycloneSEQ (k-mer context) | FASTA + model trained from BAM | unverified | unverified | haploid (inferred) | unverified | Pushed 2026-10-12 | MIT | — (unverified) |
| VISOR | wraps short, long and linked read sims | FASTA + BED of haplotype edits | BAM | delegates to the wrapped tools | Haplotype-aware wrapper | — | Last push 2024-10 | LGPL-3.0 | — |

Not investigated: MHASS (2025, PacBio amplicons), Icarust, Seq2Squiggle. They are mentioned in search results only (unverified).

**Choices for first adapters.**
- Illumina: ReSeq2 (MIT, profile-based, local, maintained by the user).
- ONT: NanoSim is the default (models exist), but runs are recorded as non-deterministic. Badread is the reproducible alternative, as is PBSIM3 with an ONT ERRHMM model.
- PacBio: PBSIM3.
- Extra test adapters: wgsim and Badread. They are tiny, have deterministic seeds, and their truth is in the read name.

---

## 2. How MucOneUp invokes its simulators (behaviour only)

| Tool | Invocation | Seed | Coverage / split | Outputs | Pitfalls |
|---|---|---|---|---|---|
| ReSeq | Runs `replaceN -r in -R out`, then `illuminaPE -r -s --stopAfterEstimation --writeSysError` to get systematic errors, then MucOneUp's own Wessim2-style fragmenter, then `seqToIllumina -j -s -i fragments.fa -o reads.fq` (`read_simulator/wrappers/reseq_wrapper.py:42-45,72-84,178-190`; `stages/fragment_preparation.py:76,87,149-175`) | The **same** `rs_config.seed` goes to replaceN, sysError, fragmenter and seqToIllumina (`fragment_preparation.py:76,87,159,174`). Legacy chunks use `seed+i` (`reseq_wrapper.py:190`) | Read **count** (`read_number`) comes from the fragmenter, not from coverage (`fragment_preparation.py:137`). Fragments are drawn from the whole diploid FASTA (PSL capture model) | Interleaved FASTQ is split into R1/R2. Mate names are checked (`reseq_wrapper.py:221-258`). Origins go to `_fragment_origins.tsv` (`pipeline.py:146-156`) | Legacy ReSeq 1.x deadlocks above 10k fragments, so MucOneUp chunks the input (`reseq_wrapper.py:95-110`). The version is detected by parsing `--version` text |
| NanoSim | `genome -rg -c -o -t -x [--seed] [--min_len/--max_len] --fastq` (`wrappers/nanosim_wrapper.py:61-98`) | hap1 gets `seed`, hap2 gets `seed+1` (`utils/diploid_handler.py:262,274`). Neither is effective (see §1) | Split simulation: each haplotype runs at `(cov/2)/correction_factor` (`diploid_handler.py:84-90`). The FASTQs are then merged (`:281-288`) | Looks for `{prefix}_aligned_reads.fastq` and falls back to `{prefix}.fastq` (`nanosim_wrapper.py:115-125`). The name is parsed with a regex; haplotype comes from the `haplotype_N` reference name (`parsers/ont_parser.py:17,21`) | A `seed+1` scheme gives overlapping streams for adjacent master seeds. The correction factor is model-specific |
| PBSIM3 | `--strategy wgs --method errhmm/qshmm --errhmm/--qshmm M --genome --depth --pass-num --accuracy-mean --length-* --prefix [--seed]` (`wrappers/pbsim3_wrapper.py:316-345`). There is also a `templ` mode (`:461-479`) | One seed for the whole diploid FASTA (`pacbio_pipeline.py:252-269`). CCS uses `seed+hap_idx` (`:123`) | `coverage / num_sequences`, because depth is per record (`pacbio_pipeline.py:258`) | Collects `{prefix}_{0001}.sam`, converts it to BAM and deletes stale outputs (`pbsim3_wrapper.py:69-121`). Truth is parsed from MAF (`parsers/pacbio_parser.py:122-160`) | Both haplotypes share one RNG stream: changing hap1's length changes hap2's reads. Output file names change with record count and pass number |

---

## 3. Adapter interface

### 3.1 Rust trait sketch

```rust
/// One haploid sequence -> reads. Diploidy, bias and truth stay in tralala.
pub struct HaploidJob<'a> {
    pub fasta: &'a Path,           // exactly one record, no N, name "hap{N}"
    pub quantity: Quantity,        // tralala has already split coverage per haplotype
    pub seed: u64,                 // derived; adapter maps it into the tool's range
    pub threads: u32,
    pub out_dir: &'a Path,         // empty dir owned by this job
    pub params: &'a BTreeMap<String, String>, // model paths, read length, ...
}
pub enum Quantity { Coverage(f64), Reads(u64) }

pub enum Determinism { Exact, SortedExact, None }  // as declared or measured

pub struct SimOutput {
    pub reads: Vec<ReadFile>,      // normalised FASTQ(.gz): R1[, R2]
    pub origins: OriginSource,     // where per-read origin comes from
    pub determinism: Determinism,  // recorded in provenance
    pub tool_version: String,
    pub argv: Vec<String>,         // exact command line, for provenance
}
pub enum OriginSource {
    Name(Regex),                   // named groups: start, end, strand
    Maf(PathBuf), Sam(PathBuf),    // alignment truth
    HaplotypeOnly,                 // position unknown; haplotype is by construction
}

pub trait ReadSimulator {
    fn id(&self) -> &str;
    fn simulate(&self, job: &HaploidJob) -> Result<SimOutput, SimError>;
}
```

`CommandAdapter` (built from TOML) is the only implementation in v1. It works in four steps:
1. Render the argv, with no shell.
2. Run the tool and capture stderr into provenance.
3. Find the outputs.
4. Normalise them: decompress, interleaved to R1/R2, SAM to FASTQ (natively, ponytail: plain-text SAM only, BAM later), and sort by original name when the determinism class is `sorted_exact`.

Read-name rewriting and the manifest happen after this step and are shared by every adapter.

### 3.2 TOML schema

```toml
[simulator.<id>]
platform      = "illumina" | "ont" | "pacbio"
executable    = "pbsim"                  # resolved on PATH; version probe below
version_cmd   = ["--version"]            # optional; stdout+stderr recorded
args          = ["..."]                  # each element one argv token; placeholders:
#  {input} {out_dir} {prefix} {seed} {threads} {coverage} {reads} {param.<k>}
#  a token whose placeholder is unset (e.g. {reads} when coverage is used) is
#  dropped together with the preceding flag token if listed in `optional_pairs`
optional_pairs = [["--seed","{seed}"]]
quantity      = ["coverage"]             # subset of coverage|reads the tool accepts;
                                         # tralala converts via mean read/fragment length otherwise
haploid       = true                     # false => tool needs ploidy knobs disabled (extra_args)
stdout        = "{out_dir}/reads.fq"     # optional: capture stdout as an output file

[simulator.<id>.seed]
mode          = "flag"                   # "flag" | "unsupported"
min           = 1                        # 0/-1 mean "random" in several tools
max           = 2147483647
determinism   = "exact" | "sorted_exact" | "none"   # declared; "none" is recorded per run
thread_sensitive = true                  # output differs with thread count => pin threads

[simulator.<id>.outputs]
reads         = ["{prefix}.fq.gz"]       # globs; 1 = SE/interleaved, 2 = R1,R2
interleaved   = false
format        = "fastq" | "fasta" | "sam"
truth         = "{prefix}.maf.gz"        # optional

[simulator.<id>.origin]
kind          = "name_regex" | "maf" | "sam" | "haplotype_only"
regex         = '^...(?P<start>\d+)...$' # for name_regex; 0/1-based declared below
coord_base    = 0
```

### 3.3 Worked examples

```toml
# ReSeq2: illuminaPE on one haplotype. Pin -j 1 (unordered output with threads),
# or keep threads and let tralala sort by name.
[simulator.reseq2]
platform   = "illumina"
executable = "reseq2"
version_cmd = ["--version"]
args = ["illuminaPE", "-j", "{threads}", "-r", "{input}", "-s", "{param.stats}",
        "-p", "{param.ipf}", "--refBias", "no", "-c", "{coverage}",
        "--numReads", "{reads}", "--recordBaseIdentifier", "tll",
        "--seed", "{seed}", "-1", "{out_dir}/R1.fq", "-2", "{out_dir}/R2.fq"]
optional_pairs = [["-c","{coverage}"], ["--numReads","{reads}"], ["-p","{param.ipf}"]]
quantity = ["coverage", "reads"]
haploid  = true
[simulator.reseq2.seed]
mode = "flag"; min = 0; max = 18446744073709551615
determinism = "sorted_exact"; thread_sensitive = false   # per-block seeds; order varies (inferred)
[simulator.reseq2.outputs]
reads = ["{out_dir}/R1.fq", "{out_dir}/R2.fq"]; format = "fastq"
[simulator.reseq2.origin]
kind  = "name_regex"   # tll{block}_{n}:{start}:{ref}:{end}:{tile}:1337:1337 {cigar} E{n}
regex = '^tll\d+_\d+:(?P<start>\d+):(?P<ref>[^:]+):(?P<end>\d+):'
coord_base = 1         # start 0 means adapter-only pair (Simulator.cpp:604-605)
```

Notes on ReSeq2:
- The `--refBias no` choice and passing a haplotype as `-r` together with a foreign `.reseq` profile are inferred from `cli/illumina_pe.cpp:139-143,525-560`. **Verified 2026-11-10** with bioconda reseq2 2.0.3 and `Hs-Nova-TruSeq.reseq` + `.ipf` from schmeing/ReSeq-profiles (see "Run results" below).
- `-p` loads the `.ipf` (default `<statsIn>.ipf`) and resumes the fit, so a cached file avoids re-estimating on every call (`illumina_pe.cpp:377-380`).
- The `seqToIllumina` path (tralala fragments, ReSeq2 adds errors, IDs preserved) is the better long-term route. It needs tralala to write the systematic-error FASTA headers (`docs/user-guide/error-model.md:22-50`).

```toml
# NanoSim: reproducibility impossible upstream; tralala records it.
[simulator.nanosim]
platform   = "ont"
executable = "simulator.py"
version_cmd = ["--version"]
args = ["genome", "-rg", "{input}", "-c", "{param.model_prefix}", "-o", "{prefix}",
        "-x", "{coverage}", "-n", "{reads}", "-t", "{threads}", "-dna_type", "linear",
        "--seed", "{seed}", "--fastq"]
optional_pairs = [["-x","{coverage}"], ["-n","{reads}"]]
quantity = ["coverage", "reads"]
haploid  = true
[simulator.nanosim.seed]
mode = "flag"; min = 1; max = 4294967295        # 0 is skipped by `if args.seed:`
determinism = "none"                             # simulator.py:1590-1591 reseeds from OS
thread_sensitive = true
[simulator.nanosim.outputs]
reads = ["{prefix}_aligned_reads.fastq", "{prefix}_unaligned_reads.fastq"]  # concatenated
format = "fastq"
[simulator.nanosim.origin]
kind  = "name_regex"   # {ref}_{pos}_{aligned|unaligned|perfect}_{idx}_{F|R}_{head}_{mid}_{tail}
regex = '^(?P<ref>.+?)_(?P<start>\d+)_(?P<cls>aligned|unaligned|perfect)_\d+_(?P<strand>[FR])_\d+_(?P<len>\d+)_\d+$'
coord_base = 0         # unaligned reads: haplotype known, position meaningless
```

```toml
# PBSIM3: single record per call (depth is per record); unique names via tralala rewrite.
[simulator.pbsim3]
platform   = "pacbio"     # also ONT with an ONT ERRHMM model
executable = "pbsim"
args = ["--strategy", "wgs", "--method", "errhmm", "--errhmm", "{param.model}",
        "--genome", "{input}", "--depth", "{coverage}", "--pass-num", "{param.pass_num}",
        "--length-mean", "{param.length_mean}", "--length-sd", "{param.length_sd}",
        "--id-prefix", "S", "--seed", "{seed}", "--prefix", "{prefix}"]
quantity = ["coverage"]
haploid  = true
[simulator.pbsim3.seed]
mode = "flag"; min = 0; max = 2147483647   # atoi -> unsigned int (pbsim.cpp:417)
determinism = "exact"; thread_sensitive = false   # single-threaded libc rand(); libc-specific
[simulator.pbsim3.outputs]
reads  = ["{prefix}.fq.gz", "{prefix}_0001.fq.gz", "{prefix}*.sam", "{prefix}*.bam"]
format = "fastq"          # pass_num>=2 => sam/bam then external `ccs` (out of scope v1)
truth  = "{prefix}*.maf.gz"
[simulator.pbsim3.origin]
kind = "maf"              # per-read ref start/strand from MAF 's' lines
```

Command rendering must refuse placeholders that come from untrusted pack data. Only run config and resolved paths may fill a placeholder, and argv is never passed through a shell.

### 3.4 Run results (2026-11-10, issue #21)

Run for real with bioconda `pbsim3 3.0.5` (h9948957_2) and `reseq2 2.0.3` (h49d0829_1) on the toy
haplotypes; `crates/tralala/tests/external_tools.rs` (`make test-external`) repeats it. Corrections
to the claims above:

- **ReSeq2 read names encode strand by order.** A reverse-strand fragment prints its end first:
  `tll1_1:562:hap:1:...` is the fragment 1-562 on `-` (`Simulator.cpp:657-663`). The sketch's
  regex (and the first adapter template) rejected or mis-placed half the reads; the adapter now sets
  `origin.descending_is_reverse = true`. The CIGAR and `E{n}` after the space are a FASTQ comment.
- **ReSeq2 `-j > 1`:** confirmed. Output order differs between -j 1, 4 and 8 (and between two -j 4
  runs); the reads sorted by name are byte-identical, so `sorted_exact` holds.
- **ReSeq2 seed:** the full u64 range is accepted (`18446744073709551615` runs, `2^64` is rejected);
  the adapter stops at i64::MAX only because TOML integers are i64 (issue #26).
- **ReSeq2 without `-p`:** it re-fits the probabilities and writes `<stats>.ipf` next to the profile
  (`-P` defaults to `-p`, which defaults to `<statsIn>.ipf`), i.e. outside the job directory. The
  upstream `.ipf` loads as is ("Precision aim already met"); the output is identical to the `.ipf`
  MucOneUp re-fitted locally.
- **PBSIM3 has no `--version`** (3.0.5 prints usage and exits 255). The adapter declares
  `version_cmd = []`; a failing probe is now a hard error.
- **PBSIM3 depth is per record:** confirmed, `len_quota = depth * genome.len` inside the per-record
  loop (`pbsim.cpp:700-705`); two records of 654 and 5000 bp at depth 10 got ~9x each.
- **PBSIM3 determinism:** two runs with the same seed give identical `.fq.gz`/`.maf.gz` bytes (glibc).
  Seed 0 is valid (`srand(0)`), so the range is 0..2147483647.
- **PBSIM3 single pass with ERRHMM writes Phred 0 (`!`) qualities** (`pbsim.cpp:4008`) and needs
  `gzip` on PATH (it `popen`s `gzip > out.fq.gz`, `:707-711`). Reads longer than the record are
  clipped to it (`:1754`). A narrow length distribution (mean 1000, sd 100) fails with "length
  parameters are not appropriate" (`:1997-2024`), exit 255.
- **MucOneUp's PacBio path is not single pass:** `pass_num` must be 2..50 (`constants.py:150-154`),
  so its pbsim3 call writes SAM/BAM for `ccs`, never the `.fq.gz` tralala reads. This blocks G13
  (`fixtures/parity/README.md`).

---

## 4. What tralala must own

| Responsibility | Why it cannot be delegated |
|---|---|
| **Diploid coverage split**: one call per haplotype at `cov × wᵢ`, with Σwᵢ = 1, and default wᵢ = 1/ploidy | Multi-record FASTA behaves differently in each tool. Depth is per record in PBSIM2/3 and ART `-f`. Records are sampled by length in NanoSim, ISS and Badread. Some tools pick a haplotype at random (`wgsim.c:300`). Expansion alleles are longer, so length-proportional sampling skews allele balance; MucOneUp measured 3.27:1 → 1.40:1 (`utils/diploid_handler.py:5-12`) |
| **Per-haplotype seeds** from a master seed: `seed_i = H(master, adapter_id, hap_i, replicate)` (SplitMix64), mapped into `[min,max]` | `seed+1` schemes (MucOneUp `diploid_handler.py:274`) overlap across master seeds. Some tools treat 0/-1 as "random" (wgsim `:430`, DWGSIM, squigulator, NanoSim, ISS). One shared stream for two haplotypes (`pacbio_pipeline.py:252-269`) makes hap2's reads depend on hap1's length |
| **Determinism record**: the declared class, plus an optional double-run hash check; `none` goes into provenance | NanoSim (reseeds from OS), SimLoRD (no seed), DeepSimulator (unverified) cannot be fixed from outside. ReSeq2 `-j>1` order, ISS `--cpus`, Mason threads and art_modern threads are thread-sensitive, so threads are pinned or output is sorted |
| **Length-dependent amplicon/PCR bias**: per-haplotype weight wᵢ = f(len) from the pack's assay module, applied before the call | No general simulator models PCR efficiency against amplicon length. ART `-amp` and ISS `amplicon` only change where reads start. MucOneUp does this itself (`read_simulator/pcr_bias.py`, `vntr_efficiency.py`; another agent covers these) |
| **Capture bias / target enrichment** (probe binding over the locus) | Only MucOneUp's own Wessim2-style fragmenter does this (`fragment_preparation.py:135-160`). NEAT's `target_bed` is a hard 0/1 mask (`README.md:204`) |
| **Read-name rewriting** to `tll:{run}:{hap}:{n}` (original name kept in the manifest) | PBSIM3 `S1_n` and ReSeq2 `ReseqRead0_n` collide when per-haplotype runs are merged. NanoSim names embed the reference name, which contains `_`. Badread uses UUIDs |
| **Output normalisation and merge** (FASTQ, R1/R2, sorted per haplotype, then concatenated in haplotype order) | Formats differ: gz or not, interleaved, SAM/BAM for multi-pass, stdout (Badread), file names that change with record count (`pbsim.cpp:705-788`) |
| **Truth manifest**: per read, its haplotype, haplotype coordinates, strand, the repeat units and variant IDs it overlaps, and its original tool name | Tools know only positions on the FASTA they were given. Mapping to units and variants needs the locus coordinate map, which exists only in tralala (MucOneUp equivalent: `source_tracking.py:149-247`) |
| **Disabling built-in mutation** (wgsim/DWGSIM `-r 0`, DWGSIM `-y 0`, NEAT mutation_rate 0, ploidy 1) | Otherwise the tools add variants that are not in the truth set |
| **Provenance**: argv, tool version, model file hashes, seed, determinism class | Tools print versions inconsistently. MucOneUp parses `--version` text heuristically (`reseq_wrapper.py:100-110`) |

**Tools whose seeding is not reproducible**:
- NanoSim, all versions in master (`simulator.py:1590-1591`).
- SimLoRD, which has no seed option.
- DeepSimulator (unverified).
- Any tool whose seed is left unset (time-based default): ART, wgsim, DWGSIM, PBSIM2/3, ReSeq2.
- Reproducible only at a fixed thread count: ISS, Mason, art_modern, and NEAT (unverified).
- ReSeq2 `illuminaPE -j>1`: reproducible only after sorting (inferred).
- libc-`rand()` tools (ART, PBSIM2/3, wgsim, DWGSIM): reproducible only on the same libc (inferred).
