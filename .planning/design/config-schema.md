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
threads  = 4                   # parallelism only; never changes output bytes. Haplotype jobs of one adapter run on
                               # min(threads, jobs) workers; each tool gets threads/workers ({threads}), 1 if thread_sensitive
gzip     = false               # true: reads/*.fastq.gz (deterministic gzip, same decoded bytes)

[reference.hg38]               # one table per build used; any build name a pack defines
fasta = "/data/ref/hg38.fa"    # .fai required (samtools faidx)
chrom_alias = { }              # optional, e.g. { chr1 = "1" } for Ensembl-style FASTA
align = "region"               # region (default) | genome: what library `align` aligns against
align_pad_bp = 11000           # region mode: bases kept each side of a locus; default flank_bp + 10000, >= flank_bp
mmi = "/data/ref/hg38.fa.map-hifi.mmi"   # genome mode, minimap2 only: prebuilt index (header-checked)

[sample]
build = "hg38"
sex   = "XX"                   # XX | XY | X0 | XXY ...; sets copy number for chrom_class X/Y
name  = "NA00001"              # @RG SM tag; required when a library aligns; [A-Za-z0-9._-]+

[[locus]]
pack     = "packs/ADTKD_MUC1/pack.json"
flank_bp = 10000               # overrides pack.flank_bp

  [[locus.haplotype]]          # one entry per copy; missing copies are sampled from the pack
  lengths  = { vntr = 60 }     # per repeat segment; or `chain = { vntr = ["1","2",...] }`
  variants = [{ name = "dupC", unit = 20 }]   # 1-based unit index within the segment
  class    = "default"         # allele class id (pack.allele_classes); default = base segments
  fraction = 1.0               # mosaicism: fractions of components sharing `copy` sum to 1
  methylation = 0.9            # optional, in [0, 1]: fraction of CpG sites methylated; default the class's
  copy     = 1

  [[locus.haplotype]]          # optional somatic length distribution (needs lengths.<segment>)
  copy    = 1                  # (a second component of copy 1 would need fractions summing to 1)
  lengths = { vntr = 60 }      # the base length
  somatic = { segment = "vntr", sd = 3.0, components = 20, shift = 1.0 }   # components 1..=1000; shift optional, default 0

  [[locus.haplotype]]
  copy = 2                     # fully sampled: length from the pack, no variant

[[library]]
kind     = "wgs"               # wgs | amplicon | cas9
coverage = 30.0                # autosomal (diploid) depth: each copy gets coverage / 2, split by fraction (chrX in XY: half)
adapters = ["reseq2", "pbsim3_clr"]
align    = { reseq2 = "bwa_mem", pbsim3_clr = "minimap2_hifi" }   # optional: adapter -> aligner (adapters/aligners/<id>.toml)
capture  = { flank = 1.0, vntr = 0.3 }   # optional, wgs only: relative capture weight per segment id or `flank`; unlisted = 1
gc       = [[0.0, 0.5], [0.4, 1.0], [0.8, 0.2]]   # optional, wgs only: [gc_fraction, weight] points, piecewise linear; or "pcr" / "pcr_free" / "hifi_revio"
stutter  = "pcr"               # optional, wgs or amplicon: ±1-unit stutter, a table as below or "pcr" / "pcr_free"
paralogs = false               # optional, wgs only: also simulate the packs' paralogs[] as background reads
adaptive = { buffer_bp = 5000, reject_len = { mean = 500, sd = 100 } }   # optional, wgs only: ONT adaptive sampling; docs/outputs.md
probes   = { bed = "targets.bed", overlap = 0.5, off_target = 0.2 }   # optional, wgs only: hybrid capture (exome/panel); docs/outputs.md

[[library]]
kind     = "amplicon"
assay    = "wenzel2018_lr_pcr" # pack.assays.amplicon[].name
reads    = 2000
pcr      = { e_max = 0.95, alpha = 5e-5, cycles = 25 }   # overrides pack defaults
adapters = ["pbsim3_clr"]
stutter  = { per_unit = 0.005, expand_fraction = 0.1 }   # optional, wgs or amplicon: ±1-unit PCR stutter, or "pcr" / "pcr_free"; docs/outputs.md
chimera_rate = 0.01            # optional, amplicon only: fraction of each parent's reads on a chimera

[[library]]
kind     = "cas9"              # Cas9-targeted, no PCR; docs/outputs.md
cuts     = "panel_cuts.bed"    # 0-based chrom start end [name] per locus; or guides = ["<20-nt>", "<20-nt>"]
mode     = "one_end"           # both_ends (cut to cut) | one_end (nCATS: from a cut through the PAM)
length   = { mean = 15000, sd = 5000 }   # one_end only (required there)
reads    = 2000
off_target_fraction = 0.05     # optional, in [0, 1]
off_target_length   = { mean = 4000, sd = 1500 }   # required when off_target_fraction > 0
adapters = ["pbsim3_ont"]

[emit]
wildtype_twin = true           # also write the same run without variants (paired negative control)
snps          = { file = "snps.tsv", random_per_kb = 0.0, region = "flanks" }  # flanks | repeat | all; see docs/outputs.md

[sweep]                        # optional Cartesian product; child seed = derive_seed(seed, "sweep/<index>"); docs/outputs.md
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
- `stutter` (`per_unit`, `expand_fraction`, or a preset `"pcr"` / `"pcr_free"`) exists on `wgs` and `amplicon` libraries, `chimera_rate` on `amplicon` libraries only; `gc` also takes those preset names; an unknown preset name is an error; every rate lies in [0, 1] (checked by `tralala validate` too). They are left out of the fingerprint when absent, so a library without them is byte-identical to before.
- `cas9` sets either `cuts` (a BED with one `start < end` flanking cut pair per locus; hashed as `inputs["cuts/{library}"]`) or `guides` (two 20-nt A/C/G/T protospacers, each matching once with PAM on every haplotype, `one_end` guides facing the target); `length` is required for `one_end` and rejected for `both_ends` (mean >= 1, sd >= 0); `off_target_fraction` lies in [0, 1] and requires `off_target_length = { mean, sd }` (mean >= 1, sd >= 0) when > 0 (and `align = "genome"` when `align` is set).
- `probes` exists on `wgs` libraries only; `overlap` (default 0.5) lies in (0, 1], `off_target` in [0, 1]; the BED must parse (>= 3 tab-separated fields, integer `start < end`) and name only contigs of the sample build's `.fai`; it needs read origins like `capture`. Its content hash is `inputs["probes/{library}"]`.
- `adaptive` exists on `wgs` libraries only; `reject_len` has mean >= 1 and sd >= 0, and `enrichment` (default 1.0, omitted from the fingerprint when 1.0) is finite and >= 1 (oversimulating WGS coverage by `enrichment` and thinning off-target reads by `1 / enrichment` before truncation); it needs read origins (no `haplotype_only` adapter) and single-end reads.
- `capture`, `gc` and `paralogs` exist on `wgs` libraries only (an amplicon library rejects them as unknown keys). Capture keys are `flank` or a segment id (base or allele-class segment) of one of the run's packs; weights are finite and ≥ 0; GC fractions lie in [0, 1] and strictly increase. A thinned library may not use an adapter with `origin.kind = "haplotype_only"`. `paralogs = true` together with `align` needs `[reference.<build>] align = "genome"`.

**Thinning (capture + GC).** Weights are relative to a nominal 1.0, so a part of weight 1 keeps
the library coverage. A template on `[s, e)` of a haplotype weighs
`w = capture × gc`: `capture` is the bp-weighted mean of the weights of the coordinate-map records
it overlaps (flank records, including `reference` segments, use `flank`; units use their segment
id), `gc` is the curve at the template's GC fraction (soft-masked bases count; clamped to the end
points outside them). With `M = max(1, max capture) × max gc weight` (1 without `gc`), each
adapter job is asked for `coverage × M`, and each template is kept with probability `w / M`, one
draw from the stream `thin/{lib}/{adapter}/{haplotype}`; mates share the decision. Templates with
no origin (e.g. ReSeq2 adapter dimers) are always kept. Kept reads are renamed afterwards, so
`n` in `tll:{run8}:{hap}:{n}` stays dense, and the manifest lists kept reads only. The settings are
part of the config, so they are in the fingerprint; a library without them is byte-identical to
before.

**Paralog background.** With `paralogs = true` each pack `paralogs[]` entry of the sample build is
extracted as `[start0 − flank_bp, end + flank_bp)` (the locus flank, clamped to the contig) and
simulated as one extra haploid job at the library coverage, haplotype `{pack.id}.paralog{i}`
(1-based, in pack order), after the locus's own haplotypes. A locus with no copy in the sample
(chrY in XX) gets none. ponytail: the paralog takes the locus copy number; upgrade: a
`chrom_class` per paralog. Each extraction's `{chrom, start0, end, sha256}` is a fingerprint input
`paralog/{haplotype}` (in `provenance.json` `inputs`); thinning applies to it as one flank record.

## 2. Resolution of sampled fields

| Missing in config | Filled by | Seed stream |
|---|---|---|
| `class` | `allele_classes` weights (base segments weigh 1 minus the sum, or 1 if no classes) | `hap/{copy}/class` |
| `lengths.<seg>` | segment length model | `hap/{copy}/len/{seg}` |
| `chain.<seg>` | conditioned sampler, given the length | `hap/{copy}/chain/{seg}` |
| variant `unit` | uniform over the positions in that haplotype whose unit is in `allowed_units` (and in `allowed_indices`, if set); no such position is an error, never a silent unit swap | `hap/{copy}/var/{name}` |
| `methylation` | the allele class's `methylation`, else absent (never invented) | none |

**Somatic expansion.** A spec with `somatic = { segment, sd, components, shift = 0 }` becomes
`components` mosaic components of its copy, before any other resolution, each with fraction
`fraction / components` and `lengths.<segment> = max(1, round(normal(base + shift, sd)))`, where the
base is the spec's `lengths.<segment>` (required; `chain.<segment>` is an error). Draws come from
the stream `somatic/{copy}/{spec index}` (index in the locus's `haplotype` list), so no other stream
moves. Every component is then resolved and validated like a written-out one (its own
`hap/{copy}/{component}/...` streams, e.g. for the chain). `components >= 1`, `sd >= 0` and a finite
`shift` are required.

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
max         = 2147483647                   # tralala maps the derived u64 into [min, max]; above i64::MAX write a string ("18446744073709551615")
determinism = "exact"                      # exact | sorted_exact | none
thread_sensitive = false

[outputs]
reads  = ["{prefix}_0001.fq.gz"]           # two entries = R1, R2: equal counts, names equal up to /1, /2; interleaved = true is rejected
format = "fastq"
truth  = "{prefix}_0001.maf.gz"

[origin]
kind = "maf"                               # name_regex | maf | maf_zmw | sam | nanosim | haplotype_only
# nanosim: NanoSim genome-mode read names; aligned/perfect reads get [pos, pos + middle), unaligned none.
# sam (Mason, ART truth SAM in outputs.truth): primary records; a template spans its mates, strand of
# read 1; read names match with a /1, /2 suffix dropped; an unmapped template has no origin. No BAM.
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

## 3a. Aligner files (`adapters/aligners/<id>.toml`)

A library's `align = { <adapter> = "<aligner>" }` aligns that adapter's reads after they are written, into `reads/L{lib}.{adapter}.bam` + `.bai`. Each key must be one of the library's adapters; `sample.name` is then required.

```toml
id           = "bwa_mem"
executable   = "bwa"                    # resolves like an adapter executable (against adapters/aligners/)
index_format = "bwa"                    # bwa | minimap2: which prebuilt index genome mode needs
preset       = "map-hifi"               # minimap2 only: sr | map-ont | map-hifi | map-pb; rendered as {preset}
determinism  = "exact"                  # exact | sorted_exact | none
versions = [{ cmd = ["bwa"], line = "Version:" }, { cmd = ["samtools", "--version"] }]
index    = [["bwa", "index", "{reference}"]]   # region mode only: index the small region FASTA
args = ["mem", "-t", "{threads}", "-K", "100000000", "-R", "{read_group}", "-o", "{sam}", "{reference}", "{r1}", "{r2}"]
post = [["samtools", "sort", "--no-PG", "-@", "{threads}", "-T", "{out_dir}/sort", "-o", "{output}", "{sam}"],
        ["samtools", "index", "{output}"]]
timeout_s = 0
```

**Placeholders.** `{reference}` (region FASTA, genome FASTA = bwa prefix, or the `.mmi`), `{r1}`, `{r2}` (a whole token, dropped for single-end reads), `{threads}`, `{read_group}` (`@RG\tID:L{lib}.{adapter}\tSM:{sample.name}\tPL:{ILLUMINA|ONT|PACBIO}` with literal `\t`, as bwa and minimap2 take it), `{sam}` (the aligner's SAM output), `{output}` (the BAM), `{out_dir}` (the job directory `work/align/L{lib}.{adapter}`), `{preset}`. `index` steps may use only `{reference} {out_dir} {threads} {preset}`. Validation (all errors): unknown placeholders or keys, `args` without `{r1}`, `{reference}` or `{sam}`, no `post` step with `{output}`, `{r2}` inside a longer token, a minimap2 aligner without a known preset, a bwa aligner with one, empty commands.

**Versions.** Each probe's first output line is recorded (`line` set: the first line containing it, exit status ignored, for bwa whose only version output is its usage). A failing probe stops the run.

**Run.** In the job directory: region mode writes `region.fa` (each locus ± `align_pad_bp`, clamped to the contig, overlapping intervals merged, records `tll_region{i}`) and runs `index`; genome mode runs no `index` step. A bwa aligner then needs `<reference>.{amb,ann,bwt,pac,sa}`; in genome mode their absence is an error that says `bwa index <fasta>`. A minimap2 aligner in genome mode uses the declared `mmi`, else `<fasta>.<preset>.mmi`, else `<fasta>.mmi`, when its header (k, w, homopolymer flag) matches the preset, its sequence count matches the `.fai` and it is not older than the FASTA; otherwise an error with the `minimap2 -x <preset> -d` command. tralala never indexes a whole genome. After `args`, tralala rewrites `{sam}` in place: `@SQ` = every `.fai` contig in order (the BAM is valid against the full genome FASTA), `@PG` dropped, RNAME/POS, RNEXT/PNEXT and the `SA:Z`/`XA:Z` tags lifted by the region offset. Then `post` runs; `{output}` and `{output}.bai` must exist.

**Determinism.** The BAM bytes depend on the reads and the reference only: the `@PG` lines (argv with absolute paths and `-t`) are dropped, samtools runs with `--no-PG`, bwa runs with a fixed `-K`. Checked by rerunning with another thread count into another directory (`make test-external`). Provenance records `reads[].alignment` = `{file, aligner, reference, target, regions, read_group, records, versions, argv, determinism}`, where `determinism` is the weaker of the aligner's and the reads'.

ponytail: region mode cannot mismap reads to paralogs or off-target copies outside the region (NOTCH2NLC, GOLGA8A); use `align = "genome"` for those.

## 4. Outputs

These are listed in architecture.md §7.
- **File names** are fixed, so a sweep writes one subdirectory per child run (`out_dir/sweep-0007/`), and the parent writes `sweep.tsv` (index, swept values, child fingerprint).
- **Gzip output:** `[run] gzip = true` writes `reads/L{lib}.{adapter}.R{1,2}.fastq.gz` instead of `.fastq` (flate2 level 6, header mtime 0), which decode to exactly the plain run's bytes. Like `threads` and `out_dir`, the flag is left out of the fingerprint, so read names do not change; `provenance.json` records `"gzip": true`. Manifest, truth and provenance stay plain text.
- **Existing output:** writing into a non-empty `out_dir` is an error unless `--force` is given. tralala never deletes files it did not create.
