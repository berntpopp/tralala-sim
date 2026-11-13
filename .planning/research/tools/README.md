# Locus-pack research pipeline (reproducible, updatable)

```
STRchive @ pinned commit ──strchive_import.py──▶ 04-loci/strchive-seeds/<id>.json   (generated, never hand-edited)
                                                   + SOURCE.json (commit, SHA-256 of inputs, licence, attribution)
curation (agents/humans) ─────────────────────▶ 04-loci/overlays/<id>.overlay.json (hand-curated, provenance per field)
seed + overlay ──────────pack_merge.py────────▶ 04-loci/merged/<id>.json          (generated draft pack)
```

Stdlib Python only. Run from `.planning/research/`:

```sh
python3 -I tools/strchive_import.py            # fetch pinned STRchive files (cached in tools/.cache, gitignored), write seeds
python3 -I tools/strchive_import.py --offline  # rebuild from the cache; output is byte-identical
python3 -I tools/pack_merge.py --check         # lint overlays (exit 1 on error)
python3 -I tools/pack_merge.py                 # write merged draft packs
```

**Updating STRchive.** Run `strchive_import.py --commit <new sha>`, then review `git diff 04-loci/strchive-seeds/`.
- `pack_merge.py --check` flags every overlay whose `seed_commit` is now stale. Re-review those loci against the seed
  diff, then bump each overlay's `seed_commit`.
- Loci removed upstream lose their seed, but their overlays stay and are flagged for review.

**Rules**
- Seeds hold STRchive facts verbatim (CC BY 4.0; attribution is in every seed).
- Overlays hold everything else: GeneFoundry, UCSC checks, literature.
- STRipy data is used for cross-checks only, never bundled (it has no data licence).
- Coordinates are 0-based half-open (BED).
- `override` requires a `reason`, and the replaced STRchive value is kept in the merged pack.

**HPRC structures.** `hprc_loci.py` + `hprc_r2.sbatch` decode pack repeat arrays from HPRC release 2
assemblies on the cluster (chain liftover, remote `samtools faidx`, minimap2 flank placement) and write
aggregate-only tables; see `07-decisions/hprc/README.md`.
