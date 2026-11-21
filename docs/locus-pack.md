# Locus packs

A locus pack is one JSON file, `packs/<STRchive_ID>/pack.json`, that describes a tandem-repeat
region as **data**. tralala has no locus-specific code: adding a locus means adding a pack.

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
  class, on `array` segments only (ponytail). No shipped pack uses this yet: which PLIN4 units
  duplicate is not curated (issue #16); `fixtures/toy/toy_struct.pack.json` is synthetic.
- **Allele classes:** each class `weight` is the probability of that class for a haplotype the
  config gives no class; the remainder up to 1 is the unmodified `default` allele. The weights
  therefore sum to at most 1, class ids are unique and not `default`, and a class replaces each
  base segment at most once. A haplotype with explicit `lengths` or `chain` but no `class` can
  still draw a weighted class (e.g. the FXS_FMR1 HPRC structure classes), so give
  `class = "default"` (or the class you mean) with them.
- **Hybrid alleles:** an allele class may hold `reference` segments, and may replace one. A class
  `reference` segment replaces the base segment of that id with a copied reference interval, e.g.
  a paralog's sequence; it must lie inside the pack interval like any reference segment (so the
  pack interval has to cover the paralog), and on that class's haplotype no two reference segments
  may overlap (a SNP's reference-position target must name one base), though they need not be in
  reference order. Caveat for CEL-HYB1 (issue #15): it is an NAHR deletion whose 3' side is CELP,
  so a pack would span CEL through CELP and the class would replace every segment from the
  breakpoint through the 3' end of the region (CEL's 3' part and the intergenic sequence deleted,
  CELP's kept). The breakpoints and the CELP VNTR are not curated, so the CEL pack is out of scope.
- **Methylation:** an allele class may set `methylation` (in [0, 1], the fraction of CpG sites
  methylated) as the default for haplotypes of that class; the run config overrides it per
  haplotype. Set it only with a citation in `provenance`; no shipped pack sets it yet.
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
  SNPs with `region = "flanks"` can land in it. `truth.vcf` and the catalogues give a region pack
  one record over its whole interval (ponytail; upgrade: one record per tract).
  Region packs live in `packs-region/`, not `packs/`: they overlap the single-tract packs (REGION_ARX
  covers PRTS_ARX and EIEE1_ARX), and a caller's default pack set must not hold two overlapping packs
  (tralala #33). The benchmark set builders read `packs:packs-region` (colon-separated `--packs`).
- **Stress packs:** `packs-stress/` holds hg38-only packs for common, somatically unstable non-disease
  repeats (ADGRE2 AAAG, chr2:232.4 Mb AAAG, MPI AC, CA10 CAG; Hujoel et al., Nature 2026) as caller
  stress tests: common long alleles at a short reference allele, low-MAPQ anchors, stutter. Normal band
  only, no clinical labels, summary-statistic length models. They sit outside `packs/` so the default
  pack set, and benchmarks run against it, stay unchanged; add them with `--packs packs-stress` (#89).
- **Ranges:** `ranges.bands` label copy-number ranges for the truth (never for sampling): `normal`,
  `intermediate`, `premutation` (carrier range that expands on transmission, e.g. FMR1 55-200),
  `reduced_penetrance`, `uncertain`, `pathogenic`, `risk` and `contraction_pathogenic`. A lowest `normal`
  band starts at the fewest units the counted segments can hold (1 per repeat), not at the smallest
  reported allele, so a short call is never unlabelled; a motif-gated pack (no length bands) gets one
  base band for its default allele from the reference class's label, once every non-benign class has its
  own bands. A band list is
  ordered by `min`, never overlaps, and only its last band may be open-ended (`max: null`). An allele
  class may carry its own `bands` (same shape), e.g. SCA1 `pure` (uninterrupted CAG): normal ≤35,
  intermediate 36-38, pathogenic ≥39, while CAT-interrupted alleles use `ranges.bands`.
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
  4. No bands at all (motif-gated packs, e.g. CANVAS_RFC1, FAME*): the class `label` classifies the allele;
     the reference allele (no class) and an unlabelled class are normal.
  Bands and labels are truth labels for callers and reports; the simulator never samples from them.
- **Decoys:** `decoy_sequences` (ACGT) are paralog or pseudogene sequences a caller masks as k-mers (e.g. CELP
  for CEL); data only, the simulator never reads them.
- **Builds:** each build (hg19, hg38, T2T-CHM13, or any other) has its own coordinate block
  (0-based, half-open), reference-allele description and optional patches. Patches must lie inside
  the locus interval, which the sampled segments replace: they record what a build lacks (XYLT1 in
  hg19/hg38) and never change the flanks. Flanks always come from the reference FASTA named in the
  run config. `reverse: true` marks a build whose reference reads
  the other strand (e.g. NIPA1, on a segment inverted between hg19 and hg38): the sampled body is
  inserted reverse-complemented between the reference flanks, and that build's
  `reference_allele.structure` is written in unit orientation.
- **Population lengths:** where gnomAD v3.1 short-read STR calls exist, a repeat segment's `length`
  is `empirical` (pooled across ancestries and sexes, cut to the normal band, bins under 5 alleles
  dropped); the builder takes it from overlay `length_model.kind`/`weights`, for the segment named by
  `length_model.target_segment` (default `body`). Such packs carry a gnomAD `attribution` line.
  The pmf is also the genotyping prior, so the mass it cut away is kept beside it, from overlay
  `length_model.below_band_mass`/`above_band_mass`/`dropped_mass`: `below_band_mass` is the fraction
  of all source alleles below the normal band's min, `above_band_mass` the fraction above its max,
  `dropped_mass` the fraction inside the band dropped with bins under 5 alleles. All are optional,
  fractions of all source alleles before cutting (6 dp), in [0, 1] (the engine rejects others), and
  metadata only: the engine never samples them. If any is given, the builder needs all three and the
  weights note's `(K/N alleles kept)`, and checks that the three plus K/N add up to 1 (within 2e-6).
  Optional `above_band_artefact: true` (overlay `length_model.above_band_artefact`, needs
  `above_band_mass`) marks curation's judgement that most of the above-band mass is a source
  genotyping artefact (e.g. a broad far-above-band gnomAD bump at a GC-rich codon repeat), so
  consumers must not read it as a population tail.
  `.planning/research/07-decisions/tools/band_mass.py` regenerates them from the gnomAD API.
  Elsewhere the length is still a uniform placeholder over the normal band (issue #10).
- **ClinVar:** `clinvar` lists real ClinVar records at the locus, pathogenic or likely pathogenic
  only: `{"variation_id": 409, "classification": "Pathogenic", "review_status": "practice
  guideline", "title": "..."}` (ids unique; classification one of the schema enum). It is metadata:
  the engine never reads it. Synthetic benchmark alleles live in `variants`, never here. Overlay
  path: `disease.clinvar`.
- **Provenance and licence:** every data section carries provenance; `licence` and `attribution`
  are copied into each run's provenance. STRchive-derived packs are CC BY 4.0 (see
  [`LICENSE-DATA`](../LICENSE-DATA)).

Check a pack:

```bash
tralala validate packs/HD_HTT/pack.json   # the Rust validator (schema shape, patterns, semantic rules)
make schemas                              # JSON Schema + semantic rules via Python
```

## Fitting a chain from observed alleles

`tralala fit-transitions <pack.json> <chains.txt>` fits a repeat segment's `chain` (start
weights, transitions, `end_states`) by maximum likelihood and prints it as JSON; the summary
(alleles, length range, states, natural-log likelihood) goes to stderr.

- **Input:** one allele per line; blank lines and `#` comments are skipped. A line is unit symbols
  separated by spaces, commas or dashes (MucOneUp's `1-2-3-...-9` works as is). With `--sequences`
  a line is the repeat sequence in the units' orientation, tiled exactly into the pack's units.
  An unknown symbol, a sequence with no tiling or with two tilings is an error naming the line.
- **Fit:** start and transition weights are normalised counts; `end_states` are the observed last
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
not committed). MucOneUp deduplicates raw strings, so one structure written with two kinds of
dash counts twice; `--unique` (which deduplicates unit chains) gives 35 alleles and a slightly
different table.

Full specification: [`.planning/design/locus-pack-schema.md`](../.planning/design/locus-pack-schema.md).
Architecture: [`.planning/design/architecture.md`](../.planning/design/architecture.md).
