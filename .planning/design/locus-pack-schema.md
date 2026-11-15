# Locus pack schema (`tralala-locus-pack/1`)

**Summary**
- A pack is one JSON file: `packs/<STRchive_ID>/pack.json`. It is validated by `schemas/locus-pack.schema.json` (JSON Schema 2020-12) plus the semantic rules in `tools/validate_pack.py`, which `tralala validate` ports to Rust.
- Every top-level data section needs provenance, keyed by JSON pointer. Every pointer must resolve.
- Coordinates are 0-based half-open per build. Flanks come from the reference FASTA, so packs carry no reference sequence except `patches`.
- Two example packs validate today:
  - `packs/ADTKD_MUC1/pack.json`: ported from MucOneUp by `tools/port_muconeup.py`, byte-reproducible.
  - `packs/HD_HTT/pack.json`: written by hand; a pure STR with an interruption block and a build-dependent reference.
- Packs are JSON, not TOML, because they are generated and merged by tools (STRchive seed → overlay → pack). Humans edit run configs, which are TOML (decision D1).

## 1. Sections

| Section | Required | Meaning | Engine use |
|---|---|---|---|
| `schema`, `id`, `version` | yes | format tag, STRchive ID, SemVer of the pack data | fingerprint, provenance |
| `licence`, `attribution` | yes | SPDX licence of the data (CC-BY-4.0 for STRchive-derived) and the required attribution lines | written into provenance and `NOTICE` |
| `identity` | yes | gene, HGNC, MANE/RefSeq, strand, region type | labels only |
| `diseases[]` | no | name, MONDO, OMIM, inheritance, `association` (mendelian, risk, modifier, refuted, disputed) | labels only |
| `repeat_class` | no | pure_str, interrupted_str, motif_replacement, vntr, complex | docs and catalogue |
| `chrom_class` | yes | autosome, X, Y or MT | copy number from sample sex |
| `count_convention` | yes | what one counted unit is, in prose | docs; `ranges.counted_segments` is the machine form |
| `unit_orientation` | yes | `reference` or `gene` (gene + `-` strand means the engine reverse-complements) | assembly |
| `builds.<build>` | ≥1 | `chrom`, `start0`, `end`, `reference_allele` (copies, normal, structure), `patches[]`, optional `reverse` (this build's reference is the reverse complement of the unit orientation; the body is inserted reverse-complemented; not every build may be reverse) | region fetch, reference-allele truth, patching, assembly orientation |
| `flank_bp` | no | default flank length (the run config overrides it) | assembly |
| `units` | yes | symbol → DNA | alphabet |
| `segments[]` | yes | ordered `fixed`, `choice`, `repeat` (chain + length) or `reference` (per-build interval) | structure sampling |
| `allele_classes[]` | no | allele-level alternatives that replace segments by id (any kind, `reference` included), with a weight (0 = only when explicitly requested), a label and an optional `duplicate {segment, start, end, copies}` block duplication of an `array` segment | motif replacement (RFC1, FAME, BEAN1), insertion alleles (TAF1 SVA), LOI (HTT), block duplication (PLIN4-style), hybrid alleles (CEL-HYB-style) |
| `ranges` | no | `bands[]` (label, min, max, phenotype), `counted_segments`, `zygosity_rule`; band labels: normal, intermediate, premutation (unstable carrier range, e.g. FMR1 55-200), reduced_penetrance, uncertain, pathogenic, risk, contraction_pathogenic | truth labels only |
| `variants` | no | catalogue: segment, allowed_units, optional allowed_indices, `edits[{start, del_len, ins}]`, class, citation, strict | variant placement |
| `variant_rules[]` | no | class rules such as `net_len_mod3` and `allowed_indices` | truth labels |
| `paralogs[]` | no | build, chrom, interval (`start0 < end`), note | background reads with library `paralogs = true` (issue #34) |
| `assays.amplicon[]` | no | primers, optional PCR-bias parameters | amplicon library |
| `modules` | no | `{module: "name/N", params}`: `orf-motif-score/0`, `pcr-digest-snapshot/0` | params checked at load; run by `tralala assay` (docs/assays.md) |
| `provenance` | yes | JSON pointer → [{source, id or url or file, commit, note}] | validation, provenance |

## 2. Segment kinds

| Kind | Fields | Example |
|---|---|---|
| `fixed` | `sequence` | HTT `CAACAGCCGCCA` between the CAG and CCG tracts |
| `choice` | `options[{sequence, weight}]` | PRNP R2 unit variants, MUC1 4/4p if written explicitly |
| `repeat` | `chain{start, transitions, end_states}`, `length` (`fixed`, `uniform`, `truncated_normal`, `empirical` pmf) | HTT CAG self-loop; MUC1 36-unit chain ending in "9"; polyalanine GCN codon states |
| `array` | `units[]` (symbols) | a fixed reference unit array of mostly distinct units (PLIN4-style); a counted repeat segment that is never sampled; a class `duplicate` copies a block of it at structure resolution, before variants and SNPs |
| `reference` | `builds{<build>: {start0, end}}` | REGION_ARX: the 84 bp between the PRTS_ARX and EIEE1_ARX tracts, copied from the reference FASTA per build; no units, never counted, never reverse-complemented; a `Flank`-kind map record with its reference start. In an allele class it replaces a segment with that interval (a paralog's sequence for a hybrid allele) |

Length counts units of that segment. Classification bands count the units of `ranges.counted_segments`, so convention mismatches between sources (PRNP R1, PABPN1 GCG-only, HTT polyQ) are explicit.

## 3. Semantic rules (beyond the JSON Schema)

These are errors unless marked as warnings:
1. Every chain state has a unit sequence.
2. Every reachable state either has an outgoing row or is an end state.
3. For every length in the model's support, some chain reaches an end state. Otherwise the sampler could fail at run time.
4. Unreachable units are a **warning** (MUC1: 8 units).
5. A catalogued variant with no reachable allowed unit is a **warning** (MUC1: insA_pos54, insG_pos54). Placing it needs explicit targets.
6. Edits must stay within the bounds of every allowed unit, applied in order.
7. Segment ids are unique. Variant, rule and range segment references must exist.
8. `start0 < end` for each build, and patches lie inside the interval (so they never touch the reference flanks; the segments supply the sequence).
9. Every present data section has provenance, and every provenance pointer resolves.
10. `reference` segments (base or allele class): no variant, rule or counted segment names a base one; every build has a non-empty interval for each, inside `[start0, end)`, not overlapping a patch; in each build the base ones follow reference order (reversed for gene-orientation minus-strand packs and `reverse` builds) without overlap; and on each class's haplotype (base segments with the class's replacements) no two overlap, in any order.
11. `array` segments are non-empty and name known units. An allele class `duplicate` names an `array` segment of that class (its replacement, else the base one), with `1 <= start <= end <= len` and `copies >= 1`.

Negative tests: six broken packs (unknown state, dead end, missing provenance, bad interval, non-ACGT unit, dangling pointer) are each rejected with the right error; `crates/tralala-core/tests/region.rs` breaks the region fixture once per rule 10 case, `crates/tralala-core/tests/structure.rs` the structure fixture once per class reference and rule 11 case.

## 4. How packs are produced

```
STRchive @ pinned commit ─ tools/strchive_import.py ─► seeds (verbatim, CC BY 4.0, provenance per field)
curation (GeneFoundry, UCSC, literature) ────────────► overlays (add / confirm / override + reason)
seed + overlay ─ tools/pack_merge.py ────────────────► merged drafts (82/82, lint clean)
merged draft ─ pack builder (v0.2) ──────────────────► packs/<id>/pack.json (this schema)
MucOneUp config.json ─ tools/port_muconeup.py ───────► packs/ADTKD_MUC1/pack.json (v0.1)
```

- **Update flow:** bump the STRchive commit, re-import, review the seed diff. `pack_merge --check` flags overlays with a stale `seed_commit`; re-curate those loci and rebuild their packs.
- **Overrides:** the merged draft keeps the replaced STRchive value (`replaces`) and the reason.
- **STRipy:** never bundled (no data licence); cross-check only.

## 5. Open schema items (decide in v0.2, not blocking v0.1)

- **Methylation and mosaicism:** these are sample and allele attributes in the run config, not pack data. The pack only declares that they are meaningful (a future `attributes` section).
- **Region packs** (done, issue #31): several repeat loci on one haplotype, such as ARX ×2 (`packs-region/REGION_ARX`), HOXA13 ×3 and RUNX2 polyQ+polyA, are one pack with several repeat segments separated by `fixed` sequence or `reference` segments (a reference interval copied per build). Open: per-tract truth VCF records and catalogue entries, and per-tract `ranges` bands (one `ranges` block per pack today).
- **Structural operations** (engine done, issues #15 and #16): block duplication is an allele class `duplicate` on an `array` segment, applied when the structure is resolved (not a post-hoc variant, which would shift unit indices under variants, SNP targets and the twin); a hybrid is an allele class with `reference` segments (no new segment kind). Open: the PLIN4 and CEL data (which units duplicate; CEL-HYB breakpoints and the CELP VNTR), several blocks per class, duplication of sampled repeats.
