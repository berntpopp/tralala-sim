# Locus packs

A locus pack is one JSON file, `packs/<STRchive_ID>/pack.json`, that describes a tandem-repeat
region as **data**. To add a locus, add a pack; no code changes.

## Segments

- **Format:** `tralala-locus-pack/1`, JSON Schema 2020-12 in
  [`schemas/locus-pack.schema.json`](../schemas/locus-pack.schema.json).
- **Segments:** a region is an ordered list of `fixed`, `choice`, `repeat`, `array` and `reference` segments. A repeat is a
  Markov chain over a unit alphabet; a pure STR is a one-state self-loop. Allele classes replace
  segments for motif-replacement and insertion alleles. A fixed segment with `unit_bp: k` is split
  into counted units of k bp (truth lists each with its sequence as symbol), for spacers the count
  convention includes (e.g. the ATXN3 CAG CAG CAA AAG CAG CAA prefix); without it, it is one unit.
- **Unit arrays and block duplication:** an `array` segment, `{"id": "vntr", "kind": "array",
  "units": ["U1", "U2", ...]}`, is a fixed list of unit symbols (for VNTRs whose reference units
  are mostly distinct): a counted repeat segment that variants can target, but never sampled, so
  run configs give it no `lengths` or `chain`. An allele class can duplicate a block of it:
  `"duplicate": {"segment": "vntr", "start": 10, "end": 17, "copies": 1}` inserts `copies` extra
  copies of units `start..=end` (1-based, of the source array) right after unit `end`; whole units
  are copied, so the block stays in frame when the units are. The duplication is part of the
  structure, applied before variants and SNPs: unit indices (`allowed_indices`, variant `unit`,
  the coordinate map, SNP targets) count the duplicated array, and the wildtype twin keeps it.
  `truth.json` gives each such haplotype a `duplicate` object in source indices. One block per
  class, on `array` segments only. No shipped pack uses this yet: which PLIN4 units
  duplicate is not curated (issue #16); `fixtures/toy/toy_struct.pack.json` is synthetic.

## Allele classes

- **Allele classes:** each class `weight` is the probability of that class for a haplotype the
  config gives no class; the remainder up to 1 is the unmodified `default` allele. The weights
  therefore sum to at most 1, class ids are unique and not `default`, and a class replaces each
  base segment at most once. A haplotype with explicit `lengths` or `chain` but no `class` can
  still draw a weighted class (e.g. the FXS_FMR1 HPRC structure classes), so give
  `class = "default"` (or the class you mean) with them.
- **Hybrid alleles:** a class may contain `reference` segments, or replace one with another
  reference interval, e.g. a paralog's sequence. That interval must lie inside the pack interval,
  so the pack must cover the paralog. On that class's haplotype, `reference` segments may be out of
  reference order but may not overlap, because a SNP's reference position must name one base.
  Not covered: CEL-HYB1 (issue #15), an NAHR deletion whose 3' side is CELP. The pack would have to
  span CEL through CELP, with the class replacing everything from the breakpoint to the 3' end. The
  breakpoints and the CELP VNTR are not curated.
- **Methylation:** an allele class may set `methylation` (in [0, 1], the fraction of CpG sites
  methylated) as the default for haplotypes of that class; the run config overrides it per
  haplotype. Set it only with a citation in `provenance`; no shipped pack sets it yet.

## Ranges and classification

- **Ranges:** `ranges.bands` label copy-number ranges for the truth (never for sampling): `normal`,
  `intermediate`, `premutation` (carrier range that expands on transmission, e.g. FMR1 55-200),
  `reduced_penetrance`, `uncertain`, `pathogenic`, `risk` and `contraction_pathogenic`.
  - Bands are ordered by `min` and never overlap; only the last may be open-ended (`max: null`).
  - The lowest `normal` band starts at the fewest units the counted segments can hold (1 per
    repeat), not at the smallest reported allele, so a short call always has a label.
  - An allele class may have its own `bands`. SCA1 `pure` (uninterrupted CAG) uses normal ≤35,
    intermediate 36-38, pathogenic ≥39; CAT-interrupted alleles use `ranges.bands`.
  - A motif-gated pack has no length bands. Once every non-benign class has its own bands, it gets
    one base band for its default allele, from the reference class's label.
- **Zygosity:** `ranges.zygosity_rule` (`monoallelic` or `biallelic`) says how many alleles in a band make
  the genotype affected. The optional `ranges.risk_zygosity_rule` overrides it for `risk` and
  `reduced_penetrance` bands, for a locus with a recessive disease and a dominant risk (e.g. a GLS
  heterozygous expansion as a risk, biallelic ≥680 as glutaminase deficiency); absent means `zygosity_rule`.
- **Precedence (#86)** for classifying an allele, from its counted units (`ranges.counted_segments`):
  1. The allele's class has `bands`: they classify it, and `ranges.bands` are not used for it.
  2. Otherwise `ranges.bands` classify it.
  3. Either way, a class `label` of `benign` demotes the allele to normal at any length (FRDA
     `gaagga_nonpathogenic`). `pathogenic`, `uncertain` and `risk` labels never promote: with bands, a
     20-CAG HTT allele of class `loss_of_interruption` is normal.
  4. No bands at all (motif-gated packs, e.g. CANVAS_RFC1, FAME*): the class `label` classifies the allele.
     The reference allele (no class) and an unlabeled class are normal.

  Bands and labels are truth labels for callers and reports; the simulator never samples from them.

## Builds and population lengths

- **Builds:** each build (hg19, hg38, T2T-CHM13, or any other) has its own coordinate block
  (0-based, half-open), reference-allele description and optional patches. Patches must lie inside
  the locus interval, which the sampled segments replace: they record what a build lacks (XYLT1 in
  hg19/hg38) and never change the flanks. Flanks always come from the reference FASTA named in the
  run config. `reverse: true` marks a build whose reference reads
  the other strand (e.g. NIPA1, on a segment inverted between hg19 and hg38): the sampled body is
  inserted reverse-complemented between the reference flanks, and that build's
  `reference_allele.structure` is written in unit orientation.
- **Population lengths:** where gnomAD v3.1 short-read STR calls exist, a repeat's `length` is
  `empirical`: pooled across ancestries and sexes, cut to the normal band, bins under 5 alleles
  dropped. Elsewhere it is still a uniform placeholder over the normal band (issue #10). Packs with
  gnomAD lengths carry a gnomAD `attribution` line. The builder reads overlay
  `length_model.kind`/`weights` for the segment in `length_model.target_segment` (default `body`).

  These lengths are also the genotyping prior, so the pack records what was cut, as fractions of all
  source alleles (overlay `length_model.*`, all optional):

  | Key | Fraction |
  |---|---|
  | `below_band_mass` | below the normal band |
  | `above_band_mass` | above the normal band |
  | `dropped_mass` | inside the band, in bins under 5 alleles |

  Values are in [0, 1], to 6 decimals, and are never sampled. If any is given, the builder needs all
  three and the weights note's `(K/N alleles kept)`, and checks that they add up to 1 with K/N
  (within 2e-6). `.planning/research/07-decisions/tools/band_mass.py` regenerates them from the
  gnomAD API.

  `above_band_artefact: true` (needs `above_band_mass`) means curation judged most of the above-band
  mass to be a genotyping artifact, e.g. a broad gnomAD bump at a GC-rich codon repeat. Do not read
  it as a population tail.

## Metadata

- **Decoys:** `decoy_sequences` (ACGT) are paralog or pseudogene sequences a caller masks as k-mers (e.g. CELP
  for CEL); data only, the simulator never reads them.
- **ClinVar:** `clinvar` lists real ClinVar records at the locus, pathogenic or likely pathogenic
  only: `{"variation_id": 409, "classification": "Pathogenic", "review_status": "practice
  guideline", "title": "..."}` (ids unique; classification one of the schema enum). It is metadata:
  the engine never reads it. Synthetic benchmark alleles live in `variants`, never here. Overlay
  path: `disease.clinvar`.
- **Provenance and license:** every data section carries provenance; `licence` and `attribution`
  are copied into each run's provenance. STRchive-derived packs are CC BY 4.0 (see
  [`LICENSE-DATA`](../LICENSE-DATA)).

## Other pack sets

- **Region packs:** several repeat tracts on one haplotype (e.g. `packs-region/REGION_ARX`: the PRTS_ARX
  and EIEE1_ARX polyalanine tracts, 84 bp apart). Short gaps can be a literal `fixed` sequence; a
  `reference` segment, `{"id": "gap", "kind": "reference", "builds": {"hg38": {"start0": ..,
  "end": ..}}}`, instead copies its interval from the reference FASTA at run time, so the gap can be
  kilobases long. Every build needs an interval for every reference segment; it must be non-empty,
  inside that build's `[start0, end)`, and the reference segments must follow reference order
  (after the gene-orientation/`reverse` flip) without overlapping each other or a patch. A
  reference segment is never counted and has no units: variants, variant rules and
  `ranges.counted_segments` may not name it. It is genome sequence, so it is never
  reverse-complemented. In `truth.json` it is a segment with 0 units and a map block with
  `flank_ref_start0` (like the flanks), so reads and SNPs in it map back to the genome; random
  SNPs with `region = "flanks"` can land in it. `truth.vcf` and the catalogs give a region pack
  one record over its whole interval (a known simplification; one record per tract would be better).
  Region packs live in `packs-region/`, not `packs/`: they overlap the single-tract packs (REGION_ARX
  covers PRTS_ARX and EIEE1_ARX), and a caller's default pack set must not hold two overlapping packs
  (caller issue #33). The benchmark set builders read `packs:packs-region` (colon-separated `--packs`).
- **Stress packs:** `packs-stress/` holds hg38-only packs for common, somatically unstable non-disease
  repeats (ADGRE2 AAAG, chr2:232.4 Mb AAAG, MPI AC, CA10 CAG; Hujoel et al., Nature 2026) as caller
  stress tests: common long alleles at a short reference allele, low-MAPQ anchors, stutter. Normal band
  only, no clinical labels, summary-statistic length models. They sit outside `packs/` so the default
  pack set, and benchmarks run against it, stay unchanged; add them with `--packs packs-stress` (#89).

Check a pack:

```bash
tralala-sim validate packs/HD_HTT/pack.json   # the Rust validator (schema shape, patterns, semantic rules)
make schemas                                  # JSON Schema + semantic rules via Python
```

## Fitting a chain from observed alleles

`tralala-sim fit-transitions <pack.json> <chains.txt>` fits a repeat segment's `chain` (start
weights, transitions, `end_states`) by maximum likelihood and prints it as JSON; the summary
(alleles, length range, states, natural-log likelihood) goes to stderr.

- **Input:** one allele per line; blank lines and `#` comments are skipped. A line is unit symbols
  separated by spaces, commas or dashes (MucOneUp's `1-2-3-...-9` works as is). With `--sequences`
  a line is the repeat sequence in the units' orientation, tiled exactly into the pack's units.
  An unknown symbol, a sequence with no tiling or with two tilings is an error naming the line.
- **Fit:** start and transition weights are normalized counts; `end_states` are the observed last
  units. `--pseudocount X` adds `X` to every transition between observed units out of a unit
  that has an observed successor (not to `start`); a unit only ever seen last (a 3' cap) keeps
  no row, so it still only ends a chain.
  `--unique` drops repeated chains first. Every observed length must be reachable under the
  conditioned sampler, or the command fails.
- **Output:** `--write-pack OUT.json` also writes the pack with that segment's chain replaced (in
  the packs' JSON style), after validating it. `--segment ID` picks the segment when the pack has
  several repeat segments.

MUC1 check: MucOneUp's transition table (the MUC1 pack's chain) is the maximum-likelihood fit of
the 36 distinct structure strings in MucOneUp's `data/examples/vntr_database.tsv`. Refitting them
reproduces `packs/ADTKD_MUC1/pack.json` byte for byte (`crates/tralala/tests/fit.rs`, run with
`TRALALA_MUCONEUP=<checkout> ... -- --ignored`; the structures are from real individuals and are
not committed). MucOneUp removes duplicate raw strings, so one structure written with two kinds of
dash counts twice. `--unique` compares unit chains instead, giving 35 alleles and a slightly
different table.

Full specification: [`.planning/design/locus-pack-schema.md`](../.planning/design/locus-pack-schema.md).
Architecture: [`.planning/design/architecture.md`](../.planning/design/architecture.md).
