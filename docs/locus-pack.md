# Locus packs

A locus pack is one JSON file, `packs/<STRchive_ID>/pack.json`, that describes a tandem-repeat
region as **data**. tralala has no locus-specific code: adding a locus means adding a pack.

- **Format:** `tralala-locus-pack/1`, JSON Schema 2020-12 in
  [`schemas/locus-pack.schema.json`](../schemas/locus-pack.schema.json).
- **Segments:** a region is an ordered list of `fixed`, `choice` and `repeat` segments. A repeat is a
  Markov chain over a unit alphabet; a pure STR is a one-state self-loop. Allele classes replace
  segments for motif-replacement and insertion alleles. A fixed segment with `unit_bp: k` is split
  into counted units of k bp (truth lists each with its sequence as symbol), for spacers the count
  convention includes (e.g. the ATXN3 CAG CAG CAA AAG CAG CAA prefix); without it, it is one unit.
- **Methylation:** an allele class may set `methylation` (in [0, 1], the fraction of CpG sites
  methylated) as the default for haplotypes of that class; the run config overrides it per
  haplotype. Set it only with a citation in `provenance`; no shipped pack sets it yet.
- **Ranges:** `ranges.bands` label copy-number ranges for the truth (never for sampling): `normal`,
  `intermediate`, `premutation` (carrier range that expands on transmission, e.g. FMR1 55-200),
  `reduced_penetrance`, `uncertain`, `pathogenic`, `risk` and `contraction_pathogenic`.
- **Builds:** each build (hg19, hg38, T2T-CHM13, or any other) has its own coordinate block
  (0-based, half-open), reference-allele description and optional patches. Patches must lie inside
  the locus interval, which the sampled segments replace: they record what a build lacks (XYLT1 in
  hg19/hg38) and never change the flanks. Flanks always come from the reference FASTA named in the
  run config. `reverse: true` marks a build whose reference reads
  the other strand (e.g. NIPA1, on a segment inverted between hg19 and hg38): the sampled body is
  inserted reverse-complemented between the reference flanks, and that build's
  `reference_allele.structure` is written in unit orientation.
- **Provenance and licence:** every data section carries provenance; `licence` and `attribution`
  are copied into each run's provenance. STRchive-derived packs are CC BY 4.0 (see
  [`LICENSE-DATA`](../LICENSE-DATA)).

Check a pack:

```bash
tralala validate packs/HD_HTT/pack.json   # the Rust validator (schema shape, patterns, semantic rules)
make schemas                              # JSON Schema + semantic rules via Python
```

Full specification: [`.planning/design/locus-pack-schema.md`](../.planning/design/locus-pack-schema.md).
Architecture: [`.planning/design/architecture.md`](../.planning/design/architecture.md).
