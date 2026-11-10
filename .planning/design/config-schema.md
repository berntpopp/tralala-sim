# Run configuration, adapters, outputs

**Summary**
- A run is described by one TOML file. Serde types use `deny_unknown_fields`, so unknown keys are errors.
- Adapters are separate TOML files under `adapters/`. Adding a simulator means adding a file.
- There is one seed per run. Every stream is derived from it, so nothing else in the config takes a seed.
- Haplotypes are specified explicitly or sampled. A sweep table expands into a Cartesian product of runs, and each child run gets its own derived seed.
- ponytail: the config's JSON Schema is written in Phase 4 from the serde types. Until then this document is the specification.

## 1. Run config (`run.toml`)

```toml
[run]
seed     = 42                  # u64; required (no implicit random seed: reproducibility first)
out_dir  = "out/muc1_dupC"
threads  = 4                   # parallelism only; never changes output bytes
gzip     = false               # true: reads/*.fastq.gz (deterministic gzip, same decoded bytes)

[reference.hg38]               # one table per build used; any build name a pack defines
fasta = "/data/ref/hg38.fa"    # .fai required (samtools faidx)
chrom_alias = { }              # optional, e.g. { chr1 = "1" } for Ensembl-style FASTA

[sample]
build = "hg38"
sex   = "XX"                   # XX | XY | X0 | XXY ...; sets copy number for chrom_class X/Y

[[locus]]
pack     = "packs/ADTKD_MUC1/pack.json"
flank_bp = 10000               # overrides pack.flank_bp

  [[locus.haplotype]]          # one entry per copy; missing copies are sampled from the pack
  lengths  = { vntr = 60 }     # per repeat segment; or `chain = { vntr = ["1","2",...] }`
  variants = [{ name = "dupC", unit = 20 }]   # 1-based unit index within the segment
  class    = "default"         # allele class id (pack.allele_classes); default = base segments
  fraction = 1.0               # mosaicism: fractions of components sharing `copy` sum to 1
  copy     = 1

  [[locus.haplotype]]
  copy = 2                     # fully sampled: length from the pack, no variant

[[library]]
kind     = "wgs"               # wgs | amplicon
coverage = 30.0                # total over all copies; split by copy and fraction
adapters = ["reseq2", "pbsim3_clr"]

[[library]]
kind     = "amplicon"
assay    = "wenzel2018_lr_pcr" # pack.assays.amplicon[].name
reads    = 2000
pcr      = { e_max = 0.95, alpha = 5e-5, cycles = 25 }   # overrides pack defaults
adapters = ["pbsim3_clr"]

[emit]
wildtype_twin = true           # also write the same run without variants (paired negative control)
snps          = { file = "", random_per_kb = 0.0, region = "flanks" }  # flanks | repeat | all

[sweep]                        # optional Cartesian product; child seed = H(seed, "sweep", index)
"locus.0.haplotype.0.lengths.vntr" = [40, 60, 80]
"locus.0.haplotype.0.variants.0.unit" = [1, 10, 20]
```

Validation, all errors:
- The selected build has a `[reference]` table, and every pack defines that build.
- The copy count matches the pack's `chrom_class` and the sample's sex (e.g. AR with XY needs 1 copy).
- Fractions per copy sum to 1 ± 1e-9.
- Explicit lengths only need to be reachable by the chain (sampler table). The length model only governs *sampled* lengths, so benchmark expansions (e.g. HTT 45 CAG) stay possible.
- Variant names exist, units are within range and allowed, and there are no duplicate targets.
- Adapter ids resolve to files under `adapters/`. Amplicon primers are found exactly once on each haplotype; an assay that would fail is reported before any simulation runs.

## 2. Resolution of sampled fields

| Missing in config | Filled by | Seed stream |
|---|---|---|
| `class` | `allele_classes` weights (base segments weigh 1 minus the sum, or 1 if no classes) | `hap/{copy}/class` |
| `lengths.<seg>` | segment length model | `hap/{copy}/len/{seg}` |
| `chain.<seg>` | conditioned sampler, given the length | `hap/{copy}/chain/{seg}` |
| variant `unit` | uniform over the positions in that haplotype whose unit is in `allowed_units` (and in `allowed_indices`, if set); no such position is an error, never a silent unit swap | `hap/{copy}/var/{name}` |

## 3. Adapter files (`adapters/<id>.toml`)

```toml
id          = "pbsim3_clr"
platform    = "pacbio"                     # illumina | ont | pacbio
kind        = "command"                    # command | native
executable  = "pbsim"                      # resolved on PATH; absolute path allowed
version_cmd = []                           # [] = no version flag (PBSIM3 3.0.5); a failing probe is an error
args = ["--strategy", "wgs", "--method", "errhmm", "--errhmm", "{param.model}",
        "--genome", "{input}", "--depth", "{coverage}", "--length-mean", "{param.length_mean}",
        "--length-sd", "{param.length_sd}", "--accuracy-mean", "{param.accuracy_mean}",
        "--seed", "{seed}", "--prefix", "{prefix}"]
optional_pairs = []                        # [flag, placeholder] pairs dropped when unset
post        = []   # extra argv lists run in order after args (e.g. [["ccs", ...]]); same placeholders; each must exit 0; recorded as post_argv in provenance
quantity    = ["coverage"]                 # coverage | reads the tool accepts natively
read_len_param = "length_mean"             # params key with the mean read length (conversion)
params      = { model = "/models/ERRHMM-SEQUEL.model", length_mean = "15000", length_sd = "3000", accuracy_mean = "0.99" }
timeout_s   = 0                            # 0 = none (MucOneUp's hard 60 s timeouts dropped)

[seed]
mode        = "flag"                       # flag | unsupported
min         = 0
max         = 2147483647                   # tralala maps the derived u64 into [min, max]
determinism = "exact"                      # exact | sorted_exact | none
thread_sensitive = false

[outputs]
reads  = ["{prefix}_0001.fq.gz"]
format = "fastq"
truth  = "{prefix}_0001.maf.gz"

[origin]
kind = "maf"                               # name_regex | maf | maf_zmw | haplotype_only
# maf_zmw (PacBio ccs, pbsim3_hifi): read movie/zmw/ccs takes the span all MAF subreads
# movie/zmw/<pass> share; subreads that disagree, or a ZMW missing from the MAF, are errors.
# name_regex only: regex = "<name template>", coord_base = 0 | 1, and
# descending_is_reverse = true when the tool marks reverse strand by printing end before start.
```

**Version probe.** `version_cmd` runs once per job; its first non-empty output line is the recorded `tool_version`. A probe that exits non-zero or prints nothing stops the run. A tool without a version flag declares `version_cmd = []` and is recorded as `"unknown"`.

**Placeholders.** These are filled only from the run config and resolved paths, never from pack data, and argv is never passed to a shell:
`{input} {out_dir} {prefix} {seed} {threads} {coverage} {reads} {param.<k>}`

**Reads ↔ coverage.** When a job asks for a quantity the tool does not accept (a WGS coverage for a reads-only tool, an amplicon read count for PBSIM3), tralala converts it with the mean read length `L` from `params[read_len_param]` and the length `H` of the haplotype or amplicon passed: `coverage = reads × B / H` and `reads = ceil(coverage × H / B)`, where `B = L` for single-end and `B = 2L` for paired adapters (two `outputs.reads` entries; a read is a pair, as in the manifest and `native_basic`). Rounding up never delivers less than the requested coverage. Coverage is passed in Rust's shortest round-trip float format, like unconverted coverage. Without `read_len_param` the job is a hard error that says to add it. Each conversion is recorded in `provenance.json` under `reads[].conversions` as `{haplotype, requested, passed, bases_per_read}`.

**Gzip.** Output and truth files whose name ends in `.gz` are gunzipped on read (multi-member gzip accepted); a corrupt file stops the run and names the file.

**Model files.** Any `param` value that names an existing file is hashed into the fingerprint (fixes MucOneUp finding A5).

**Worked entries.** File 03 §3.3 has worked entries for ReSeq2 (`sorted_exact`), NanoSim (`determinism = "none"`, recorded as such) and PBSIM3 (`exact`, one record per call). They ship as `adapters/*.toml` in Phase 4 (ReSeq2 and PBSIM3 corrected after real runs, file 03 §3.4), together with `native_basic.toml` (`kind = "native"`), which needs no executable.

## 4. Outputs

These are listed in architecture.md §7.
- **File names** are fixed, so a sweep writes one subdirectory per child run (`out_dir/sweep-0007/`), and the parent writes `sweep.tsv` (index, swept values, child fingerprint).
- **Gzip output:** `[run] gzip = true` writes `reads/L{lib}.{adapter}.R{1,2}.fastq.gz` instead of `.fastq` (flate2 level 6, header mtime 0), which decode to exactly the plain run's bytes. Like `threads` and `out_dir`, the flag is left out of the fingerprint, so read names do not change; `provenance.json` records `"gzip": true`. Manifest, truth and provenance stay plain text.
- **Existing output:** writing into a non-empty `out_dir` is an error unless `--force` is given. tralala never deletes files it did not create.
