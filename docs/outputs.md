# Run outputs

A `tralala simulate` run writes into `run.out_dir`:

| File | Contents |
|---|---|
| `haplotypes.fa` | every assembled haplotype (flank + allele + flank, reference orientation) |
| `truth.json` | per haplotype: copy, fraction, allele class, segments with unit chains and variants, coordinate map |
| `truth.vcf` | caller-facing truth, one record per locus (below) |
| `catalogs/` | locus catalogues for repeat callers, the same loci and intervals as `truth.vcf` (below) |
| `reads/` | FASTQ, `*.manifest.tsv` (per-read origin), and BAM + `.bai` when a library aligns |
| `provenance.json` | fingerprint, seed, tool versions, argv, input hashes, determinism |
| `wildtype/` | the same run without variants, when `emit.wildtype_twin = true` |

## truth.vcf

VCF 4.2, TRGT-style records with an ExpansionHunter-style count. The header carries `source`,
`tralala_fingerprint` and `tralala_build`; the sample is `sample.name` (else `sample`).

- One record per locus, sorted by contig and position. `ID` and `INFO/TRID` are the pack id (the
  STRchive id). `POS` is the padding base, so it equals the 0-based start of the pack interval;
  `INFO/END` is the interval end. `REF` is the padding base + the reference interval, and each
  `ALT` is the padding base + a haplotype's allele. Records are not left-normalised (like TRGT).
- `INFO/MOTIFS`: the locus motifs in reference orientation. The first is the primary motif (see
  catalogues).
- `GT` is phased, copy 1 first; a haploid copy (X in XY) gives `1` or `0`. Allele-level fields
  follow GT order:
  - `AL`: allele length in bp without the padding base;
  - `MC`: repeat units per motif, `_`-joined in `MOTIFS` order;
  - `REPCN`: counted units under the pack's `count_convention` (`ranges.counted_segments`, else
    every repeat segment), `/`-joined like ExpansionHunter.
- A copy with mosaic components reports its largest component only; `truth.json` has them all.
  A locus with no copy in the sample (chrY in XX) has no record.

## catalogs/

Column layouts follow STRchive's catalogues (`data/catalogs/` at commit 84a798a), with tralala's
interval and motifs:

| File | Caller | Line |
|---|---|---|
| `trgt.bed` | TRGT | `chrom start end ID=<id>;MOTIFS=<all>;STRUC=<TR>` |
| `expansionhunter.json` | ExpansionHunter | `{"LocusId", "LocusStructure": "(<primary>)*", "ReferenceRegion": "chrom:start-end", "VariantType": "Repeat"}` |
| `longtr.bed` | LongTR | `chrom start+1 end <all> <id>` |
| `straglr.bed` | straglr | `chrom start end <primary> <id> <id>` |
| `strkit.bed` | strkit | `chrom start end ID=<id>;MOTIF=<primary>` |

The primary motif is the most likely first unit of the first repeat segment of the first
`pathogenic` allele class, else of the base segments.

Limits (`ponytail`):
- Intervals are the pack's `builds.<b>` interval, the region tralala varies. STRchive's own
  interval differs by a few bp for some loci (bodies are trimmed to whole units; the original is
  in the pack provenance). Join tralala truth to a STRchive-catalogue call on the id; compare bp
  lengths only on tralala's catalogues.
- The ExpansionHunter structure is a single `(primary)*` over the whole interval: exact for pure
  STRs, approximate for interrupted, multi-segment and replacement loci.

## Checked against a caller

`crates/tralala/tests/callers.rs` (run by `make test-external`) simulates `SCA7_ATXN7` at 10/38 CAG
on `fixtures/sca7/` (20 kb of GRCh38 chr3), aligns with `bwa_mem`, runs ExpansionHunter 5.0.0 with
`catalogs/expansionhunter.json` and requires its `REPCN` (`10/38`) and position to equal
`truth.vcf`. On the full hg38, SCA6 13/25 and SCA7 10/38 with ReSeq2 reads were also recovered
exactly, and `bcftools norm --check-ref e` accepts every `REF`.

ExpansionHunter is PolyForm Strict 1.0.0 (noncommercial use permitted) and is installed, never
shipped. TRGT's licence limits it to PacBio-instrument data, so it is not run here (issue #4).
