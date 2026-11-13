# Assays (`tralala assay`)

```sh
tralala assay <pack.json> <run_dir> [module]
```

Runs the pack's `modules` (or the one named by its key) on a finished run. It reads
`truth.json` (the haplotypes of the pack's locus and their repeat span), `haplotypes.fa` and the
build from the `##tralala_build` line of `truth.vcf`, and writes `run_dir/assay/<key>.json`:

```json
{"module": "orf-motif-score/0", "pack": "ADTKD_MUC1", "build": "hg38", "haplotypes": {"<name>": {...}}}
```

It also prints one summary line per haplotype. Module ids and params are checked when the pack
is loaded (`tralala validate` too): an unknown id, an unknown key or a bad value is an error.

**Orientation.** Each haplotype is read in gene orientation: reverse-complemented when
`identity.strand` is `-` (flipped once more on a build with `reverse: true`). MUC1 is on the minus
strand of hg38, so its haplotypes (written in reference orientation) are reverse-complemented,
which gives MucOneUp's orientation. Every coordinate in the output is 0-based half-open on the
haplotype as written in `haplotypes.fa`. Bases other than ACGT (soft-masked ones are upper-cased)
become `N`, which no primer or site matches.

## `orf-motif-score/0`

Port of MucOneUp `toxic_protein_detector.py` and `muconeup analyze orfs`.

| Param | Meaning |
|---|---|
| `consensus_motif` | peptide slid over the variable region |
| `identity_threshold` | a window counts when its identity to the motif is at least this |
| `expected_repeat_count` | repeat score = mean identity × min(count, expected) / expected; the composition reference is the motif repeated this often |
| `key_residues` | residues whose frequencies are compared |
| `weights` | `{repeat, composition}`: overall = repeat × repeat score + composition × composition similarity |
| `toxic_cutoff` | `toxic` when overall is strictly above it |
| `min_orf_aa` | shortest ORF scored (MucOneUp `--orf-min-aa`, default 100) |

ORFs: per frame, the first ATG after the previous stop up to the next TAA/TAG/TGA (orfipy with
`between_stops = False`), complete ORFs only, stop codon excluded. Every ORF of at least
`min_orf_aa` residues on the gene strand that overlaps the repeat is scored; its variable region
is the residues whose codon overlaps the repeat. Per haplotype: `toxic` (any ORF toxic) and
`orfs` with `hap_start`, `hap_end`, `aa`, `variable_aa`, `repeat_count`, `avg_repeat_identity`,
`repeat_score`, `composition_similarity`, `overall_score`, `toxic`.

## `pcr-digest-snapshot/0`

Port of MucOneUp `analysis/snapshot_validator.py`. Params are a map of named assays (the pack's
is `dupC`), each:

| Param | Meaning |
|---|---|
| `pcr` | `forward_primer`, `reverse_primer` (IUPAC; the reverse primer is searched as written unless `reverse_needs_rc`), `size_range {min, max}`, `max_products` |
| `digest` | `recognition_site` (IUPAC, both strands); `enzyme` and `expected_survivors` are labels |
| `snapshot` | `primers` (IUPAC), `primary_primer` (the one extended), `fluorophore_map` (base → `{color, dye}`) |
| `validation` | `mutant_pattern`, `normal_pattern` (classify products), `expected_mutant_fluorescence` (the color that means detected) |

Every forward site before every reverse site gives a product when its length (forward start to
reverse end) is in the size range. A product with a recognition site is digested; a survivor gets
single-base extension: the first (IUPAC) match of the primary primer and the base after it.
`detected` = some survivor's extension gives the expected color. Per haplotype and assay:
`forward_sites`, `reverse_sites`, `non_specific`, `products_total`, `truncated`, `survivors`,
`digested`, `detected`, and `products` (`hap_start`, `hap_end`, `length`, `kind`
mutant/normal/unknown, `sites`, `extension {binds, next_base, fluorophore}` for survivors).

## Differences from MucOneUp

- **A20 fixed.** MucOneUp sorts products mutant first, then normal, then cuts the list at
  `max_products`, so with more products than the cap the mutant ones always survive the cut and
  detection is biased. tralala keeps products in template order (forward site, then reverse
  site), caps there, and reports `products_total` and `truncated`.
- **Variable region by coordinates.** MucOneUp finds it by translating its DNA flank constants in
  three frames and stripping matching peptide prefixes and suffixes. tralala uses the repeat span
  from `truth.json`. Both keep the codons that overlap the repeat; G15 checks they agree.
- **Gene strand only.** MucOneUp scores ORFs on both strands, including ones that never touch the
  VNTR; tralala scores gene-strand ORFs that overlap the repeat.
- **Digest by site, not by enzyme name.** MucOneUp looks the enzyme up in Biopython; tralala
  searches `recognition_site` (G16 checks the counts against Biopython's MwoI) and reports site
  counts, not cut positions.
- **No defaults.** `min_orf_aa` and `primary_primer` are explicit params (MucOneUp: a CLI default
  of 100, and the primer named `primer_7c` if present). A base without a `fluorophore_map` entry
  gives `fluorophore: null` (MucOneUp: `"Unknown"`).

Parity (`crates/tralala-core/tests/parity_assay.rs`, fixtures from
`fixtures/parity/generate.py`): G15 checks scores, ORF calls and the whole ORF pipeline on four
MUC1 haplotypes (two dupC) against `muconeup analyze orfs`; G16 checks every PCR product, digest
and extension and the detection call against `SnapshotValidator`.
