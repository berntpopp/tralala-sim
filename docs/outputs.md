# Run outputs

A `tralala simulate` run writes into `run.out_dir`:

| File | Contents |
|---|---|
| `haplotypes.fa` | every assembled haplotype (flank + allele + flank, reference orientation) |
| `truth.json` | per haplotype: copy, fraction, allele class, segments with unit chains and variants, coordinate map; `methylation`, `somatic`, `flank_deletion` and `duplicate` (the class's block duplication, in source-array unit indices) only when set |
| `truth.vcf` | caller-facing truth, one record per locus (below) |
| `catalogs/` | locus catalogues for repeat callers, the same loci and intervals as `truth.vcf` (below) |
| `reads/` | FASTQ, `*.manifest.tsv` (per-read origin: `read_id hap orig_name hap_start hap_end strand first_unit last_unit variants spans_repeat molecule`; `hap_start`/`hap_end` = the template span (a pair's whole fragment), while `first_unit`/`last_unit`/`variants` come from the sequenced bases only (for a pair, the R1 and R2 ends of the fragment, not the gap between them) and `spans_repeat` = one read or one mate covers every unit from the first to the last plus a flanking base on each side, i.e. the `truth.vcf` locus interval for packs without outer `reference` segments; `molecule` added after 0.2.0, `.` unless the read is from an amplicon artefact, a cas9 off-target molecule or an adaptive-sampling reject, below), and BAM + `.bai` when a library aligns |
| `provenance.json` | written last, so a run directory without it is incomplete (a simulator failed after `truth.json` was written; score nothing there, `tools/cellguard.py`): fingerprint, seed, tool versions, argv, input hashes, determinism; paths under `out_dir` are relative to it, and `out_dir` holds the absolute root once |
| `wildtype/` | the same run without variants, when `emit.wildtype_twin = true` |
| `assay/` | written later by `tralala assay <pack.json> <run_dir>`: one JSON per pack module ([assays.md](assays.md)) |

## Sweeps (`[sweep]`)

```toml
[sweep]
"locus.0.haplotype.1.lengths.aag" = [5, 9, 13]
"locus.0.flank_bp" = [200, 300]
```

Each key is a dotted config path (numeric parts index arrays, missing map keys are created) with a
list of values. The run is the Cartesian product, keys in sorted order with the last one varying
fastest. Child `i` is written to `out_dir/sweep-NNNN/` as an ordinary run, with
`run.seed = derive_seed(seed, "sweep/i")` (unless `run.seed` itself is swept, e.g. for
replicates). Each child config is re-validated, so a wrong type or an unknown key is an error;
`run.out_dir` cannot be swept. `out_dir/sweep.tsv` lists `index`, each swept value, the child
fingerprint and its directory. A child is byte-identical to a plain run of its own config (apart
from absolute paths in `provenance.json`).

Limits (`ponytail`): children run one after another; values are explicit lists (no `a-b:step`
ranges like MucOneUp's `--simulate-series`).

## SNPs (`[emit.snps]`)

```toml
[emit]
snps = { file = "snps.tsv", random_per_kb = 1.0, region = "flanks" }  # flanks | repeat | all
```

- `file`: TSV `haplotype  pos  ref  alt` (`#` comments; an optional `haplotype` header line). `pos`
  is 1-based on the haplotype as written to `haplotypes.fa` (SNPs never shift positions); bases are
  A, C, G or T. A wrong `ref`, an unknown haplotype, a position past the end or two SNPs on one base
  stop the run. The file's hash is in the fingerprint inputs.
- `random_per_kb`: per haplotype component, the expected count is eligible bases × rate / 1000,
  rounded stochastically; positions are drawn without replacement and the alt is uniform over the
  other three bases. Eligible bases are in `region`, are A/C/G/T (soft-masked bases count), and are
  not already file SNPs. Each haplotype draws from its own stream (`snp/<haplotype>`).
- `region = "flanks"` means every base copied from the reference: the flanks and any `reference`
  segment of a region pack (`repeat` = the units).
- Every SNP is placed through the coordinate map as a flank base (reference position) or a unit base
  (segment, unit, offset), and applied to the base in its own case. The wildtype twin gets the same
  SNPs. SNPs never fall in a variant-edited unit: a file SNP there is an error, random SNPs skip it.
- Truth: each `truth.json` row lists its `snps` (target, ref, alt, `source` file/random, 1-based
  `pos`). In `truth.vcf`, flank SNPs are phased SNV records (`GT` only); SNPs inside the pack
  interval (in the repeat or in a `reference` segment) are part of the locus record's alleles. Mosaic components of one copy draw independent SNPs
  (ponytail; upgrade: one draw per copy).

## truth.vcf

VCF 4.2, TRGT-style records with an ExpansionHunter-style count. The header carries `source`,
`tralala_fingerprint` and `tralala_build`; the sample is `sample.name` (else `sample`).

- One record per locus, sorted by contig and position. `ID` and `INFO/TRID` are the pack id (the
  STRchive id). `POS` is the padding base, so it equals the 0-based start of the pack interval;
  `INFO/END` is the interval end. `REF` is the padding base + the reference interval, and each
  `ALT` is the padding base + a haplotype's allele (a flank SNP of that haplotype on the padding
  base replaces it there, so it gets no SNV record of its own). Records are not left-normalised
  (like TRGT).
- `INFO/MOTIFS`: the locus motifs in reference orientation. The first is the primary motif (see
  catalogues).
- `GT` is phased, copy 1 first; a haploid copy (X in XY) gives `1` or `0`. Allele-level fields
  follow GT order:
  - `AL`: allele length in bp without the padding base;
  - `MC`: repeat units per motif, `_`-joined in `MOTIFS` order, in TRGT's nearest-motif convention: an
    interruption or short fixed segment (up to 4 motif lengths) is cut into motif-length pieces counted
    under their nearest motif (fewest mismatches), so `(CAG)nCAACAGCCGCCA(CCG)n` adds 2 + 2;
  - `REPCN`: counted units under the pack's `count_convention` (`ranges.counted_segments`, else
    every repeat segment), `/`-joined like ExpansionHunter;
  - `METH` (only when some reported allele has a methylation level): the fraction of CpG sites
    methylated, `.` where unset.
- Flank SNPs (above) add `GT`-only SNV records, sorted with the repeat records by position.
- A copy with mosaic components reports its largest component in GT. The other explicit components
  are in INFO `MOSAIC_REPCN` (counted units, REPCN convention) and `MOSAIC_FRAC` (their share of the
  sample's molecules at the locus: fraction within the copy / number of copies, 6 decimals), in config order;
  both header lines appear only when a run has such a component. `truth.json` has every component.
  A somatic copy (equal fractions) reports its median-length draw (the lower median for an even
  count), not its first draw and not the base length, which no simulated molecule need carry.
  A locus with no copy in the sample (chrY in XX) has no record.

## catalogs/

Column layouts follow STRchive's catalogues (`data/catalogs/` at commit 84a798a), with tralala's
interval and motifs:

| File | Caller | Line |
|---|---|---|
| `trgt.bed` | TRGT (v0.5.0 and current) | `chrom start end ID=<id>;MOTIFS=<motifs>;STRUC=<structure>` (below) |
| `expansionhunter.json` | ExpansionHunter | `{"LocusId", "LocusStructure": "(<primary>)*", "ReferenceRegion": "chrom:start-end", "VariantType": "Repeat"}`, or per-segment regions (below) |
| `longtr.bed` | LongTR | `chrom start+1 end <all> <id>` |
| `straglr.bed` | straglr | `chrom start end <primary> <id> <id>` |
| `strkit.bed` | strkit | `chrom start-1 end ID=<id>;MOTIF=<primary>` (starts at the VCF padding base, below) |
| `skipped.tsv` | — | `id reason`: loci left out of every catalogue; `patched_build` when the build has `patches` (it lacks sequence every allele carries, so a caller over the short interval reports nonsense); `truth.vcf` still has them |

The primary motif is the most likely first unit of the first repeat segment of the first
`pathogenic` allele class, else of the base segments; both restricted to
`ranges.counted_segments` when the pack sets them.

ExpansionHunter gets one entry per repeat segment when tralala can tile the build's reference
bases into the pack's segments: the pack has two or more repeat segments or a repeat with more
than one unit, every repeat's units (also in allele classes) have one length, no `choice`
segment or empty `fixed` placeholder, and the reference splits exactly. A repeat takes every
unit of its chain it can, cut back to its last end-state unit (at least one unit). Fixed and
`reference` segments between repeats become literals; those before the first or after the last
repeat are left to EH's flanks. A repeat's motif is the IUPAC code of its units (EH matches
IUPAC codes in the reference graph; Illumina's own catalogue has PHOX2B `(GCN)*`): CAA/CAG gives
`(CAR)*`, GCG/GCA/GCT `(GCD)*`, GGC/CGC/TGC `(BGC)*`. If that code also matches a unit of an
adjacent repeat, the segment gets its top start unit instead (DM2_CNBP `(CAGG)*`, not `(CAGV)*`
next to `(CAGA)*`). HD_HTT and CCD_RUNX2 on hg38:

```json
{"LocusId": "HD_HTT", "LocusStructure": "(CAG)*CAACAGCCGCCA(CCG)*",
 "ReferenceRegion": ["chr4:3074876-3074933", "chr4:3074945-3074966"],
 "VariantId": ["HD_HTT_cag", "HD_HTT_ccg"], "VariantType": ["Repeat", "Repeat"]}
{"LocusId": "CCD_RUNX2", "LocusStructure": "(CAR)*GAG(GCD)*",
 "ReferenceRegion": ["chr6:45422678-45422747", "chr6:45422750-45422801"],
 "VariantId": ["CCD_RUNX2_polyQ", "CCD_RUNX2_polyA"], "VariantType": ["Repeat", "Repeat"]}
```

Every other locus (single pure STRs, mixed unit lengths, replacement loci, references that do
not tile) keeps the single `(<primary>)*` entry. EH writes one VCF record per `VariantId`
(`<LocusId>_<segment id>`); join
it to `truth.vcf` on the locus (`TRID`) and to the per-segment truth in `truth.json`: EH `REPCN`
of `HD_HTT_ccg` is `segments[id = "ccg"].units` of each copy's haplotype. `truth.vcf` keeps one
record per locus (its `MC` counts per motif, which equals the per-segment count only when no two
segments share a motif). EH `REPCN` and `segments[].units` are the same count: an IUPAC motif matches every unit of its
segment, so EH `REPCN` counts units as `truth.json` does; a segment that kept its top start unit
(adjacent-repeat clash) is counted by EH with its other units as mismatches, same unit length,
so the count still matches unless EH moves the boundary between the two tracts.

`trgt.bed` spells the structure out (TRGT v0.5.0 syntax, `(<motif>)n` with literals between
repeats): v0.5.0 panics on `STRUC=<TR>`, current TRGT ignores `STRUC`. A locus that tiles for
ExpansionHunter gets the same structure, IUPAC motifs included (TRGT's own catalogues use
`(GCN)n` for RUNX2), and `MOTIFS` lists every motif in it (the primary-matching one first, as
TRGT requires each `STRUC` motif in `MOTIFS`). Every other locus gets `MOTIFS=<all>` and
`(m1)n(m2)n...` in that order (`ponytail`: not reference order, which only `MC`/`MS` labels
follow). On hg38:

```
chr4  3074876   3074966   ID=HD_HTT;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n
chr6  45422678  45422801  ID=CCD_RUNX2;MOTIFS=GCD,CAR;STRUC=(CAR)nGAG(GCD)n
```

All BEDs are 0-based half-open (strkit documents this; LongTR's is 1-based, hence `start+1`).
`strkit.bed` alone starts one base early, at the VCF padding base: strkit counts only the bases
inside its interval, and minimap2 left-aligns a repeat insertion onto or before the tract's first
base, so with the pack start strkit read expanded alleles as the reference (SCA7 12/60 called
10/59; `docs/benchmark.md`). STRchive's own strkit catalogue does the same for most loci (SCA7
`chr3:63912684-63912715`, one base before the codon-aligned tract). LongTR, straglr and TRGT add
flanks themselves and keep the pack interval; `truth.vcf` is unchanged (its `POS` already is the
padding base).

Read names (`tll:<fp>:<hap>:<n>`) contain `:`. straglr 1.5.6 splits read names on `:`
(`tre.py rescue_missed_clipped`) and crashes on loci with clipped reads; `tools/bench.py` hands
straglr a copy of the BAM with `:` replaced by `_`. Read names are unchanged.

Limits (`ponytail`):
- Intervals are the pack's `builds.<b>` interval, the region tralala varies. STRchive's own
  interval differs by a few bp for some loci (bodies are trimmed to whole units; the original is
  in the pack provenance). Join tralala truth to a STRchive-catalogue call on the id; compare bp
  lengths only on tralala's catalogues.
- Other loci get a single ExpansionHunter `(primary)*` over the whole interval: exact for pure
  STRs, approximate for mixed-length and replacement loci. Tiling is greedy, so a repeat followed
  by a literal that starts with one of its units falls back, and one followed by a repeat that
  shares an end-state unit can move the boundary.

## Checked against a caller

`crates/tralala/tests/callers.rs` (run by `make test-external`) simulates `SCA7_ATXN7` at 10/38 CAG
on `fixtures/sca7/` (20 kb of GRCh38 chr3), aligns with `bwa_mem`, runs ExpansionHunter 5.0.0 with
`catalogs/expansionhunter.json` and requires its `REPCN` (`10/38`) and position to equal
`truth.vcf`. On the full hg38, SCA6 13/25 and SCA7 10/38 with ReSeq2 reads were also recovered
exactly, and `bcftools norm --check-ref e` accepts every `REF`. The pack-wide benchmark
(`tools/bench.py`, `make bench`) and its results are in [benchmark.md](benchmark.md).

ExpansionHunter is PolyForm Strict 1.0.0 (noncommercial use permitted) and is installed, never
shipped. Current TRGT's licence limits it to PacBio-instrument data (issue #4); the benchmark runs only
TRGT v0.5.0, the last BSD-style release (see [benchmark.md](benchmark.md)).

## Capture, GC, stutter and paralog reads (`wgs` libraries)

```toml
[[library]]
kind     = "wgs"
coverage = 30.0                                  # autosomal depth: each copy gets coverage / 2 (chrX in XY: half)
adapters = ["native_basic"]
capture  = { flank = 1.0, aag = 0.3 }          # segment id or `flank` -> relative weight; unlisted = 1
gc       = [[0.0, 0.5], [0.4, 1.0], [0.8, 0.2]] # [GC fraction, weight], linear between points; or "pcr" / "pcr_free" / "hifi_revio"
insert   = [[150, 1.0], [300, 1.0], [600, 0.1]] # [template length bp, weight], linear between points
span_weight = { tract = 0.1 }                   # `tract` or segment id -> weight of a template containing all of it
stutter  = "pcr"                                # or "pcr_free", or { per_unit = 0.004, expand_fraction = 0.1 }
paralogs = true                                 # background reads from the packs' paralogs[]
```

- **Stutter.** The amplicon stutter model (see [Molecule artefacts](#molecule-artefacts-amplicon-libraries))
  on whole haplotypes: a component with `n` units of `repeat`/`array` segments puts
  `p = 1 − (1 − per_unit)^n` of its coverage on ±1-unit variants (a share `expand_fraction` on +1),
  split by largest remainder over 10^6 shares, each variant one extra job right after its parent
  (molecules `{hap}.stutter_minus` / `{hap}.stutter_plus`, streams `artefact/{lib}/{hap}/...`).
  Variants are thinned and adaptively sampled like their parent; paralog jobs never stutter.
  Manifest rows carry `hap` = the parent and `molecule` = `stutter:±1:{segment}:{unit index}`.
  `haplotypes.fa`, `truth.*` and the catalogues stay byte-identical to a run without stutter.
  Limits (`ponytail`) as for amplicon stutter: one slipped unit per haplotype and direction,
  ±1-unit slips only, one rate for every motif (no per-period or per-locus stutter).
- **Length bias** (`length_bias`, optional, absent = output unchanged): per-read multi-unit
  repeat-length shifts, see [Molecule artefacts](#molecule-artefacts-amplicon-libraries). Same
  option and behaviour in `wgs`, `cas9` and `amplicon` libraries.
- **Presets.** A preset is its values: the fingerprint and reads equal those of the explicit
  form. An unknown name is an error.

  | key | `pcr` | `pcr_free` |
  |---|---|---|
  | `stutter` | `per_unit = 0.004`, `expand_fraction = 0.1` (~4 % at 10 units, ~8 % at 20) | `per_unit = 0.002`, `expand_fraction = 0.35` |
  | `gc` | `[[0.7, 1.0], [0.9, 0.1], [1.0, 0.05]]` | `[[0.0, 0.922], [0.35, 0.937], [0.45, 1.0], [0.55, 1.072], [0.65, 1.131], [0.75, 1.093], [0.825, 0.847], [0.8625, 0.829], [0.8875, 0.695], [0.925, 0.651], [1.0, 0.651]]` |

  `gc = "hifi_revio"` (gc only, for long-read WGS libraries) is
  `[[0.3125, 1.122], [0.3375, 1.11], [0.3625, 1.088], [0.3875, 1.049], [0.4125, 0.987], [0.4375, 0.916], [0.4625, 0.852], [0.4875, 0.803], [0.5125, 0.744], [0.5375, 0.699], [0.5625, 0.658], [0.5875, 0.616], [0.6125, 0.566], [0.6375, 0.512]]`,
  measured on HG002 PacBio Revio 48x (GIAB v3 alignment): median MAPQ >= 20 depth of N-free 20 kb windows on
  chr1-22 per 0.025 GC bin over the genome median (133,887 windows; bins with >= 50 windows). Real HiFi depth
  halves by GC 0.64, so GC-rich loci (VWA1, CACNA1A, RILPL1, THAP11) sit at about half the median depth while ONT
  there is normal. A template's GC is read over the simulated haplotype only: give HiFi cells flanks near the read
  length (`flank_bp` about 10 kb) so the template GC is regional, as in the fit. Limit (`ponytail`): window depth
  against window GC, one sample.

  Sources: HipSTR (Willems et al. 2017, Nat Methods) learns in-frame stutter of a few percent per
  locus in PCR WGS, contraction-biased. `pcr_free` stutter is measured: HG002 NovaSeq PCR-free 30x
  at GIAB TR v1.0.1 Tier1 loci where HG002 equals the reference (pure 2–6 bp STRs of 30–120 bp,
  22.8k spanning reads). The MLE of `1 − (1 − p)^n` over per-read whole-unit length errors is
  `p = 0.0025` with 34 % gains (+297/−575 reads); by motif 2-mers 0.0028, 3-mers 0.0016, 4–6-mers
  0.0026; ±1-unit rates 1.6 % at 30–60 bp, 5.4 % at 60–90 bp, 6.1 % at 90–120 bp. The preset rounds
  to 0.002 and 0.35. It includes sequencing and alignment whole-unit error, which a simulated
  library should reproduce on top of a read simulator that adds almost none (ReSeq2: 0.03–0.16 %
  ±1 unit). Limit (`ponytail`): one rate for every motif length.
  ExpansionHunter (Dolzhenko et al. 2017, Genome Res 27:1895) could assess FMR1 (100 % GC)
  in only 1 of 12 PCR-amplified WGS samples while HTT (67 % GC) was unaffected and PCR-free
  samples covered FMR1: `gc = "pcr"` is flat to GC 0.7 and steep above (a guess). `pcr_free` gc is
  measured on the same HG002 NovaSeq PCR-free 30x BAM with `tools/gcband.py`: fragment-GC survival of 282M proper pairs
  on chr1-22 against length-matched random placements, normalised to GC 0.40-0.50, 95 % CI from 1 Mb block
  bootstraps. It rises to 1.13 at GC 0.6-0.7, then falls to 0.85 at 0.80-0.85, 0.83 at 0.85-0.875 (CI 0.80-0.87),
  0.70 at 0.875-0.90 (CI 0.62-0.79) and 0.65 for 0.90-0.95 pooled (254 fragments); it is held flat above (the >= 0.95
  bin, 228 fragments at O/E 1.24, is dominated by mapping artefacts). The method recovers a simulated cell's configured
  curve within 0.01. CHM1/CHM13 HiSeq X (ERR1341796) falls further, to 0.60 at 0.80-0.85, and stays flat above (0.62-0.64
  to 0.925; survival of 0.90-0.95 over 0.85-0.90 1.02, CI 0.76-1.37, vs HG002 0.81, CI 0.64-1.11), so libraries
  differ: give an explicit curve for a library like that. Weights above 1 add depth (weight 1 keeps the configured coverage). Limit (`ponytail`): one sample.

- **Thinning.** Each template gets a weight: the capture weights of the parts it overlaps,
  averaged by bp (`flank` covers the flanks and `reference` segments), times the GC curve at its
  GC fraction, times the `insert` curve at its length (`hap_end − hap_start`, the same span the GC
  fraction is taken on), times the `span_weight` of everything it wholly contains:
  weight = capture × gc × insert × span_weight. A template contains a segment when its span
  `[hap_start, hap_end)` covers the segment from its first unit's start to its last unit's end on
  that haplotype; a template that only partly overlaps it is unaffected, and a 0-unit segment is
  never contained. The reserved key `tract` is the whole locus interval between the flanks on that
  haplotype (the adaptive-sampling target, `reference` segments included); a template containing
  it gets the `tract` weight. Segment weights multiply when a template contains several listed
  segments (e.g. `{ cag = 0.5, ccg = 0.5 }` gives 0.25 to a template holding both), and ids are
  shared across the run's packs like `capture` keys. Motivation: in hybrid-capture exomes, GC-rich
  tracts (polyalanine GCN, CGG, GCC) get many reads overlapping the tract but almost no fragment
  enclosing all of it, which bp-averaged `capture` weights cannot express; use `tract` for that
  whole-repeat loss, since such tracts often span several segments (FMR1 `body`..`body7` around
  the AGG interruptions, HTT `cag`/interruption/`ccg`). `span_weight` keys must be `tract` or
  segment ids of the run's packs, weights finite and >= 0; a pack segment named `tract` is an
  error while `span_weight` is set. Keys of either table naming only `reference` segments are
  errors (those segments have no units, so their weight would be a no-op; use `flank` or
  `tract`). It applies to locus haplotypes and their stutter molecules (paralog and background
  jobs have no segments or locus interval). Both curves are clamped at their end
  points; `insert` lengths must be finite, >= 1 and strictly increasing, weights finite and >= 0
  with at least one > 0. No presets. For a single-end adapter without a fragment or length spread
  the template length is the read length, so `insert` acts as a flat scale. The adapter simulates
  `coverage × M` (`M` = the largest possible weight, 1 for pure dropout) and a template is kept with probability `weight / M`, so a part of weight 1 keeps the
  library coverage. `M` is the product of the `capture`, `gc` and `insert` maxima and of every
  `span_weight` above 1 (they can multiply), so keep their
  peaks near 1: a large `M` only costs simulation time. Mates share the decision. Templates without an origin (ReSeq2 adapter dimers)
  are always kept; an adapter with `origin.kind = "haplotype_only"` cannot be thinned (error).
  Only kept reads get names and manifest rows, numbered densely. Same seed and config, same kept
  reads, for any `--threads`.
  Limit (`ponytail`): `insert` thins the adapter's own length distribution (e.g. the ReSeq2
  PCR-free profile, median ~450 bp), so it can only remove length mass the adapter produced, not
  add shorter fragments; upgrade: adapter-native insert parameters. Origins cut by the native ONT
  `gc_run_stall` give the stalled read length, not the molecule length, to both the `insert` and
  `gc` curves: do not combine `insert` with `gc_run_stall` cells (upgrade: weigh the pre-stall
  molecule span). `span_weight` is one weight per key for every haplotype and locus, independent
  of the contained tract's length or GC (upgrade: weight as a function of the contained tract's
  GC and length).
- **Paralogs.** Each `paralogs[]` entry of the sample build ± the locus `flank_bp` becomes one
  background job at the library coverage. Its reads have `hap` = `{pack}.paralog{i}` in the
  manifest, a name that is not in `truth.json` (they carry no allele), and `hap_start`/`hap_end`
  are offsets into the extracted interval: the reference position is
  `inputs["paralog/{pack}.paralog{i}"].start0` in `provenance.json` plus `hap_start`, on that
  entry's `chrom`. With `align`, the build's reference must use `align = "genome"`, since region
  mode has no paralog sequence to align to.

## Hybrid capture with probes (`wgs` libraries)

Exome and panel libraries: random fragments are pulled down by a bait set.

```toml
[[library]]
kind     = "wgs"
coverage = 100.0                       # depth on target
adapters = ["reseq2"]
probes   = { bed = "twist_exome2_hg38_targets.bed", overlap = 0.5, off_target = 0.2 }
background = "offtarget_sinks.bed"     # optional: genome background intervals
capture  = { flank = 1.0, aag = 0.39 } # optional: a repeat interior captured less efficiently
gc       = "pcr"                       # optional
```

- **BED.** `chrom start end [...]`, 0-based half-open, tab-separated, in the contig names of the
  sample build's reference (after `chrom_alias`); `#`, `track` and `browser` lines are skipped;
  overlapping or touching intervals merge. Probe or target BEDs both work. Malformed lines,
  `start >= end` and contigs missing from the `.fai` are errors. The BED is a path, never copied
  into the output; its SHA-256 is `inputs["probes/{library}"]` in `provenance.json` and in the
  fingerprint. Do not commit vendor BEDs whose licence forbids redistribution.
- **Onto haplotypes.** Each haplotype's coordinate map carries the probes over: flank records and
  `reference` segments 1:1; a probe that overlaps the locus repeat interval on the reference
  (`[start0, end)` of the build) covers every unit of the haplotype, however long, since a bait
  in a repeat binds each copy. Paralog background haplotypes map 1:1 on their own contig.
- **On target.** A template `[s, e)` is on target when it overlaps one merged probe span by at
  least `overlap ×` the shorter of the two: of the probe for 120 bp baits under a 300 bp
  fragment (Wessim2's and MucOneUp's `binding_min`, default 0.5), of the template for targets
  longer than it. On-target templates weigh 1, off-target ones `off_target`: the relative depth
  outside the probes (`coverage × off_target`), not the genome-wide off-target read fraction of
  a real exome, which only a whole-genome background gives.
- **Combination.** The probe weight multiplies the `capture` and `gc` weights of the same
  template and goes through the [thinning](#capture-gc-stutter-and-paralog-reads-wgs-libraries)
  draw (no extra stream, no extra oversimulation since it is at most 1). A repeat-interior
  penalty is a `capture` segment weight, e.g. MucOneUp's 0.39 for the MUC1 VNTR in Twist v2
  exomes (1,043 samples).
- **Background.** `background = "<bed>"` (any `wgs` library, with or without `probes`) adds
  native genome reads at chosen off-target regions, e.g. GC-rich look-alike sinks where real
  off-target reads land. The BED is read like the probe BED (merged; malformed lines,
  `start >= end`, contigs missing from the `.fai` and more than 100 Mb in total are errors). Each
  merged interval, sorted by contig and start, becomes a reference haplotype `background{k}`
  (1-based) simulated as one job at the library coverage, like a paralog: thinned by
  `capture`/`gc`/`probes`, never stuttered, always off-target for adaptive sampling. Reads have
  `hap` = `background{k}` (not in `truth.json`); the reference position is
  `inputs["background/{library}/background{k}"].start0` in `provenance.json` plus `hap_start`, on
  its `chrom`. `inputs["background/{library}"]` is the BED's SHA-256. With `align`, the build's
  reference must use `align = "genome"`. An interval overlapping a locus window (the repeat ±
  its flanks) is an error, as are more than 10,000 merged intervals. Background ignores the sample
  sex: an interval on a contig the sample lacks (chrY in an XX sample) still gets reads. Reads
  never extend past an interval's ends, so for long reads pad each interval by well over the read
  length (HiFi ~17 kb: ±30 kb); ±2 kb windows give ~4 kb HiFi reads centred on the target. Without
  `background`, runs are unchanged.
- **Background SNVs.** `background_snps = "<tsv>"` (needs `background`) applies SNVs to the
  background haplotypes: TSV `chrom  pos  ref  alt`, 1-based genomic positions, the same base
  rules as `[emit.snps]` files. Each interval is one haplotype at the library coverage, so an SNV
  is homozygous, e.g. a flank base that extends a tract by half a unit at a reference-length
  locus. A wrong `ref`, a position in no interval or two SNVs on one base are errors; the file's
  hash is in the inputs. Background is not in `truth.json`.
- **Background alleles.** `background_alleles = "<tsv>"` (needs `background`) gives the background a designed
  diploid genotype: TSV `chrom  start0  end  allele1  allele2` (0-based, half-open) replaces that span on copy 1 / copy 2
  (`.` keeps the reference; alleles are ACGT). With it every interval becomes two copies `background{k}.c1.1` and
  `.c2.1`, each at half the library coverage, so `haplotag` tags them by copy; without it runs are unchanged. E.g. a
  catalogue-wide one-unit het: the tract on copy 1 with one more motif copy at its 3' end, copy 2 the reference. A
  span in no interval, overlapping rows or a bad allele are errors; the file's hash is in the inputs. Background SNVs
  apply first, to both copies. Optional columns 6 and 7 (`id`, `motif`) label the row. Each row is a `truth.vcf`
  record (not in `truth.json`): POS the padding base before the span, ID the `id` (else `chrom_start0`), INFO TRID / END
  (/ MOTIFS), FORMAT GT phased copy 1 first and AL in bp without the padding base. No REPCN: a caller counts impure or
  partial-unit tracts by its catalogue convention, so score on allele bp, as an unordered pair. Libraries setting
  different files are an error (one sample, one truth).
- **Background slips.** `background_slips = { repeat_slip_2 = "...", ... }` (WGS libraries) gives the reads of
  background and paralog haplotypes whole-unit repeat slips. Library `stutter` only splits locus haplotypes, so these
  reads otherwise slip only if the adapter does, and the short-read adapters never do. The keys and values are the native
  adapters' `repeat_slip_*` / `repeat_gain_*` params (docs/adapters.md), validated the same way. They act on each kept
  read after the adapter, on its bases and qualities together, from stream `bgslip/{lib}/{adapter}/{hap}`, so they work
  with external simulators too. Mates slip independently. Real HG002 Illumina PCR-free at GIAB Tier1 hom-ref repeats
  that are clean on both phased HiFi and ONT haplotypes (874 loci; about 7 % of the GIAB-derived hom-ref set carry real
  HG002 alleles and were excluded) is ±1 unit in 0.003 / 0.013 / 0.014 of reads at period 2, 8-12 / 12-20 / 20-30 units,
  0.003 / 0.007 at period 3 and 0.002 / 0.003 at period 4 (8-12 / 12-20), with no ±2. Unset: runs are unchanged. The
  setting fitted to that sample, on an ~1100-locus sim at the same loci and counting (`native_illumina_pcrfree` +
  `bwa_mem`), is:

  ```toml
  background_slips = { repeat_slip_2 = "0.0008", repeat_gain_2 = "0.0008", repeat_slip_3 = "0.0006", repeat_gain_3 = "0.0006", repeat_slip_4plus = "0.0004", repeat_gain_4plus = "0.0004", repeat_slip_scale = "unit", repeat_slip_units_free = "6", repeat_slip_units_max = "14", repeat_slip_multi = "0", repeat_slip_locus_sd = "0.5" }
  ```

  It gives ±1 shares of 0.004 / 0.012 / 0.014 (period 2), 0.003 / 0.013 (period 3) and 0.002 / 0.004 (period 4). The
  earlier setting (0.008 / 0.014 / 0.034 per unit, 9 free units, multi 0.35) was fitted with the allele loci included and
  is about 7x too strong. ponytail: one sample; period 3 at 12-20 units is 0.013 vs real 0.007; upgrade: a bp-based free
  length and a second sample.
- **Haplotags.** `haplotag = { untagged = 0.07, wrong = 0.015 }` (WGS libraries with `align`) puts `HP:i:1` / `HP:i:2`
  on the aligned records, as whatshap haplotag does on a phased long-read sample, so a caller's phased path runs on sim
  reads. A read gets the HP of its chromosome copy (`c1` = 1, `c2` = 2); an `untagged` share of reads gets no tag and a
  `wrong` share gets the other copy's. Background reads (one haplotype, no copy) get a random HP at the same rates;
  paralog and off-target reads get a random HP with half of them untagged. All records of a read (supplementary,
  mates) share its tag; unmapped records are never tagged. Draws come from stream `haplotag/{lib}/{adapter}/{read}`.
  Reads and FASTQs do not change. No `PS` tag: one phase block per contig. Unset: no tags. ponytail: per-read draws,
  not the het SNVs a read covers; upgrade: tags from the simulated SNVs, with phase-block switches.
- ponytail: one fragment model for all baits (no probe affinity, GC-dependent hybridisation or
  probe density); off-target reads come from the simulated windows, paralogs and the
  `background` intervals only, at most 100 Mb per library; each background interval is one job
  whose fragments stop at its ends, so very short islands lose edge coverage. Upgrade: per-probe
  efficiency from a fitted twin, padding each interval by the fragment length, and a whole-genome
  background (spike-in, `--background`).

## Adaptive sampling (`wgs` libraries)

```toml
[[library]]
kind     = "wgs"
coverage = 30.0
adapters = ["pbsim3_ont"]
adaptive = { buffer_bp = 5000, reject_len = { mean = 500, sd = 100 }, enrichment = 4.0 }
```

ONT adaptive sampling (read-until). When `enrichment` > 1 (optional, default `1.0`, must be ≥ 1),
haplotypes are simulated at `coverage × enrichment` and off-target reads are kept with probability
`1 / enrichment` before ejection, so on-target windows receive `coverage × enrichment` while
off-target pore initiations remain at `coverage` (omitting `enrichment` or setting `1.0` leaves the
fingerprint and reads unchanged). The pore decides on the first bases sequenced, so a read is on
target when its 5' end (`hap_start` on `+`, `hap_end` on `-`) lies in the locus interval of its
haplotype (between the flanks) ± `buffer_bp`, whatever the rest of the read overlaps. A kept
off-target read is ejected: it keeps only
its first `k` bases in sequencing direction, `k` drawn from `reject_len` (normal, rounded, at
least 1; stream `adaptive/{lib}/{adapter}/{hap}`), and its origin
is cut to the same `k` bp from its start (`hap_start` on `+`, `hap_end` on `-`). Rejected reads
have `molecule` = `adaptive_reject`; on-target reads, off-target reads no longer than `k` and
reads without an origin are kept whole. Paralog background reads are always off-target. With
`repeat_start_bp = n` (optional), a read whose first `n` basecalls are a tandem repeat of period 1-6 (at least 75 % of
them equal the base one period back) cannot be placed by read-until and is handled as off-target, wherever it lies:
real ONT panels have no read that starts inside an expanded C9orf72 tract (#162). Needs
read origins (an adapter with `origin.kind = "haplotype_only"` is an error) and single-end reads
(paired output is an error). Runs after capture/GC thinning.

- Limits (`ponytail`): constant `enrichment` multiplier without time-dependent pore decay, and
  the read is cut by bases while its origin is cut by bp, ignoring simulated indels.

## Molecule artefacts (`amplicon` libraries)

```toml
[[library]]
kind         = "amplicon"
assay        = "wenzel2018_lr_pcr"
reads        = 2000
adapters     = ["pbsim3_clr"]
stutter      = { per_unit = 0.005, expand_fraction = 0.1 }  # expand_fraction defaults to 0.1
chimera_rate = 0.01
length_bias  = { mean_per_unit = -0.002, sd_per_unit = 0.004 }  # optional, max_sd defaults to 4
size_select  = { min_bp = 1000, below = 0.05 }               # optional, absent = none
```

An amplicon library first locates the assay's primers on each haplotype: the forward primer and
the reverse-complemented reverse primer must each match exactly once on the whole haplotype, with
the reverse site downstream, or the run stops. Reads are split across haplotypes by PCR weight
using largest remainder, ties to the lower index (MucOneUp rounds half to even, so an exact tie
such as 101 reads over two equal alleles gives 51/50 here and 50/51 there; see
`fixtures/parity/README.md`).

`size_select` models post-PCR size selection (beads or gel): after the PCR weights are computed,
every product (primer to primer) shorter than `min_bp` (> 0) keeps `below` (in (0, 1]) of its
weight, and the reads are split by the renormalised weights; a product of exactly `min_bp` is kept
whole. Labs do this to enrich expanded alleles: Mangin et al. 2021 (DM1, HiFi; PMC7962047) removed
the normal-allele product with AMPure beads. Without it, the PCR length bias with these PCR
parameters (`e_max 0.95, alpha 5e-5, 25 cycles`) leaves a 6 kb allele at a few percent of reads.

Packs with a published primer pair (`assays.amplicon[].name`, cited in the pack provenance):
ADTKD_MUC1 (`wenzel2018_lr_pcr`), FXS_FMR1 (`fu1991_c_f`), CANVAS_RFC1 (`cortese2019_flanking`),
FTDALS1_C9orf72 (`dejesus2011_flanking`), DM1_DMPK (`emqn_copenhagen_pcr`), DM2_CNBP
(`emqn_nijmegen_lr_pcr`), SCA1_ATXN1, SCA2_ATXN2, SCA3_ATXN3, SCA7_ATXN7, SCA8_ATXN8OS,
SCA12_PPP2R2B, SCA17_TBP and DRPLA_ATN1 (`chen2015`), FRDA_FXN
(`setI_long`) and SCA27B_FGF14 (`fgf14_F1_R1`). Primers sit up to about 1 kb from the repeat, so
keep `flank_bp` at the pack default (1000).

Artefacts are library-stage molecules: they never enter `haplotypes.fa`, `truth.json`,
`truth.vcf` or the catalogues, which stay byte-identical to a run without them (apart from the
fingerprint header). Each parent haplotype's PCR read count is split by largest remainder into
clean, −1-unit, +1-unit and chimera products, so the library total is unchanged; each artefact
with reads is one extra simulator job right after its parent's.

- **Stutter.** Whole-unit PCR slippage. A parent with `n` units of `repeat` or `array` segments
  inside its amplicon (fixed spacers never slip) puts `p = 1 − (1 − per_unit)^n` of its reads on
  slipped products, so longer tracts stutter more (HipSTR, forensic STR stutter); a share
  `expand_fraction` of them gains a unit and the rest lose one (contraction-biased: −1 dominates).
  One unit per parent and direction is drawn uniformly (stream `artefact/{lib}/{hap}/stutter_minus`
  or `stutter_plus`) and deleted or duplicated through the coordinate map. Molecules
  `{hap}.stutter_minus` / `{hap}.stutter_plus`. A −1 slip that would leave an empty molecule (a
  one-unit haplotype with no flanks) is not made; its reads stay on the clean template.
- **Length bias** (`length_bias = { mean_per_unit, sd_per_unit, max_sd }`, also in `wgs` and
  `cas9` libraries). A stress option for long-read callers: per-read whole-unit length shifts of
  more than one unit. For a parent with `n` units of `repeat`/`array` segments inside its span,
  a read's shift `k` follows Normal(`mean_per_unit·n`, `sd_per_unit·n`), discretised to the
  integers in `[μ − max_sd·σ, μ + max_sd·σ]` with the normal density as weight (`σ = 0`: all at
  the nearest integer). The parent's clean reads (after stutter and chimeras) split over these
  bins by largest remainder, so counts sum exactly and nothing is drawn at random; `k = 0` stays
  clean. Each other bin is one molecule `{hap}.bias_minus{|k|}` / `{hap}.bias_plus{k}` with `|k|`
  adjacent units deleted or duplicated from a start unit drawn uniformly (stream
  `artefact/{lib}/{hap}/bias{k}`), manifest `molecule` = `bias:{k:+}:{segment}:{start unit index}`.
  Clamped: a deletion keeps at least one unit (`|k| ≤ n − 1`) and no shift is longer than the
  longest run of adjacent units (spacers never move); a clamped bin's reads join the bin at the
  limit, and a shift clamped to 0 stays clean. Ranges (hard errors otherwise): `mean_per_unit` in
  [−1, 1], `sd_per_unit` in [0, 1], `max_sd` in (0, 38] (default 4, chosen, not fitted: it keeps
  all but ~6e-5 of the mass; beyond ~38.6 σ the density underflows to 0). The example
  `{ mean_per_unit = -0.002, sd_per_unit = 0.004 }` is an ONT-like stress (a 1000-unit tract is
  read ~2 units short, ±4 units); the values are chosen, not fitted (`ponytail`; upgrade: fit them
  to pooled real long-read spanning-read length spreads at reference-equal loci).
- **Chimera.** A fraction `chimera_rate` of each parent's reads come from a template switch: the
  parent's amplicon up to a junction, then a partner's from the matching position. The partner is
  another template of the locus drawn by read count (the parent itself when it is the only one).
  The junction needs homology: the 12 bases before it occur in both (case-insensitive), uniform
  over such parent positions, then over the partner's occurrences. Junctions whose product equals
  either parent (a switch inside the shared flanks, the identity junction) are excluded, so
  `chimera_rate` is the rate of molecules that differ from both parents; no junction left is a
  hard error. Molecule `{hap}.chimera`, stream `artefact/{lib}/{hap}/chimera`.
- **Manifest.** Reads are named `tll:{run8}:{molecule}:{n}`; `hap` is the parent haplotype and the
  new last column `molecule` says what the template was (`.` for a clean template):
  `stutter:-1:{segment}:{unit index}`, `stutter:+1:{segment}:{unit index}`,
  `bias:{k:+}:{segment}:{start unit index}` or `chimera:{partner}:{junction on parent}:{junction on partner}` (0-based haplotype positions).
  For artefact reads `hap_start`/`hap_end` and the unit columns are on the molecule, which equals
  the parent haplotype up to the junction (the slipped unit or the switch point).
- Limits (`ponytail`): one slipped unit per parent and direction, one chimera junction per
  parent, ±1-unit slips only, no per-cycle model; smear, concatemer and off-target products are
  not modelled.

## Cas9-targeted reads (`cas9` libraries)

```toml
[[library]]
kind     = "cas9"                 # PacBio PureTarget / No-Amp, ONT nCATS; no PCR
cuts     = "panel_cuts.bed"       # or: guides = ["GATTACAGATTACAGATTAC", "TTTTCCCCGGGGAAAATTCC"]
mode     = "both_ends"            # both_ends | one_end
reads    = 2000
adapters = ["pbsim3_hifi"]
# one_end only: molecule length from the cut, bp
# length = { mean = 15000, sd = 5000 }
off_target_fraction = 0.05        # optional, default 0
off_target_length   = { mean = 4000, sd = 1500 }  # required when off_target_fraction > 0
stutter  = { per_unit = 0.002, expand_fraction = 0.65 }  # optional, as in wgs; default none
```

Set either `cuts` or `guides` (setting both or neither is an error):

- **`cuts = "<path>.bed"`**: 0-based half-open `chrom start end [name]` in the sample build's
  reference coordinates (`start` = left cut, `end` = right cut; `#`, `track` and `browser` lines
  skipped). Malformed lines, `start >= end`, unknown contigs (not in `.fai`), or a locus overlapped
  by zero or several intervals stop the run; the BED's SHA-256 is `inputs["cuts/{library}"]` in
  `provenance.json` and the fingerprint. Each locus gets its own cut pair, mapped onto each
  haplotype through its coordinate map (1:1 in flanks; a cut inside the repeat or past `flank_bp`
  is an error).
- **`guides = ["<20-nt>", "<20-nt>"]`**: two 20-nt protospacers given 5'->3' on either strand; on
  that strand `NGG` must follow it. Each guide must match exactly once, PAM included, on every
  haplotype of every locus of the run (case-insensitive, like amplicon primers), or the run stops
  naming the guide and haplotype. Cas9 cuts 3 bp before the PAM (between protospacer positions 17
  and 18).

- **`both_ends`** (PureTarget, No-Amp): one molecule per haplotype, the haplotype between the two
  cuts.
- **`one_end`** (nCATS): Cas9 stays bound on the PAM-distal side, so a molecule starts at a cut and
  runs through the PAM. The left guide's PAM must face right and the right guide's face left
  (into the target), else error. Each read picks a cut at random and an exact integer length from
  `length` (normal, rounded, at least 1), clipped at the haplotype end.
- **Off-target.** Library `reads` split into `(1 − off_target_fraction, off_target_fraction)` by
  largest remainder. Off-target molecules come from random genome-wide intervals of the sample
  build's reference FASTA (via `.fai`, contigs weighted by length, `N`-only windows skipped; stream
  `cas9/{lib}/off_target`) with exact integer length drawn from `off_target_length = { mean, sd }`
  (required when `off_target_fraction > 0`). Their manifest rows carry `hap` = the reference contig,
  `hap_start`/`hap_end` = 0-based reference coordinates on that contig, and `molecule` =
  `off_target` (like paralog background reads, they are not in `truth.json`). With `align`, the
  build's reference must use `align = "genome"`. The sampled intervals are hashed into
  `inputs["cas9_off_target/{library}"]`.

On-target reads are split over all haplotypes by fraction (largest remainder, ties to the lower
index; stream `cas9/{lib}/{hap}`). Each haplotype's molecules (and the library's off-target
molecules) go to the adapter as one multi-record template FASTA (`>t0`, `>t1`, ...); adapters must
be `native` or declare `[template]` with truth origins (`pbsim3_hifi`, `pbsim3_clr`, `pbsim3_ont`),
else the run stops with an error. Output is byte-identical for any `--threads`. On-target
molecules are slices of the haplotype: `hap_start`/`hap_end` are haplotype positions, there are no
PCR artefacts, and the truth files and catalogues do not change.

- **Stutter** (optional, absent = none, output unchanged). Not PCR: it stands in for the repeat-length
  noise of the reads, like a `wgs` library's `stutter` (same model, presets and ±1-unit limits as
  [amplicon stutter](#molecule-artefacts-amplicon-libraries)). Each haplotype's on-target reads are
  carved into clean, −1 and +1 molecules (streams `artefact/{lib}/{hap}/...`); a variant is cut at
  the same `cuts` / `guides` sites mapped onto its own sequence (stream `cas9/{lib}/{hap}.stutter_*`).
  Its manifest rows carry `hap` = the parent and `molecule` = `stutter:±1:{segment}:{unit index}`.
- **Length bias** (optional, absent = output unchanged): as in
  [amplicon libraries](#molecule-artefacts-amplicon-libraries); each `bias` molecule is cut like a
  stutter molecule (stream `cas9/{lib}/{hap}.bias_*`).

- Limits (`ponytail`): `guides` gives one guide pair for all loci of a run (use `cuts` for panels);
  off-target windows are drawn uniformly by length without modelling Cas9 sequence-similarity
  hotspots.

## Methylation and somatic distributions

`methylation` on a `[[locus.haplotype]]` (or an allele class's `methylation` in the pack) is an
allele attribute in [0, 1], independent of length. It appears as `methylation` on each
`truth.json` row and as `METH` in `truth.vcf`. Reads carry no MM/ML tags (that needs BAM output).

`somatic` expands one spec into equal-fraction components drawn around a base length (see
`.planning/design/config-schema.md`). Each component is an ordinary `truth.json` row
(`{pack}.c{copy}.{k}`) and also lists the `somatic` parameters it was drawn from.

## Flank deletions

`flank_deletion = { side = "left" | "right", distance = 30, length = 45 }` on a
`[[locus.haplotype]]` removes `length` (1-200) reference bases from that flank, `distance` (>= 1)
bases away from the pack interval; the deletion must fit inside `flank_bp` (the left side keeps one
more base, the VCF padding base). It models a flank indel that knocks out a caller's anchor next to
the repeat. `side` is in reference orientation (left = lower coordinate), whatever the pack strand.
The haplotype's `truth.json` row lists the `flank_deletion`, and its map splits that flank into two records whose
`flank_ref_start0` jumps over the deleted bases, so reads still map back to the genome. `truth.vcf`
gets the deletion as its own left-padded record (GT `0|1` when one copy carries it); the repeat
record, REPCN included, is the same as without it. Out-of-range values stop the run.
