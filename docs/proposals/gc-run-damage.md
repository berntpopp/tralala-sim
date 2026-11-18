# Proposal: realistic in-tract damage at GC-rich repeat tracts (issue #129)

Status: proposed (2026-11-18). Not implemented.

## Problem

ReSeq2 damages short reads that cross GCN polyalanine or polyglycine tracts far more often than real NovaSeq does. The measurements below use v4 tune 30x and real HG002 30x at the same loci.

- **Against the true haplotype:** among reads crossing the tract, 11-20 % have 10 or more edits (TBX1, PRTS_ARX, ZIC2, SOX3). Flank-only reads at the same loci are at 4-7 %.
- **Controls show no excess:** HTT (pure CAG), SCA1 and DMD crossing reads sit at their flank rate.
- **Real data shows no excess either:** in HG002, at most 3.2 % of reads crossing TBX1 are damaged (NM >= 10 or a clip of 30 bp or more), the same as its flanks.
- **Flanks are already realistic:** at every GC level the sim's damaged-read share on flank reads is within about 1 point of HG002.

Removing only the excess in-tract damage changes caller conclusions. In an A/B cell built from the same haplotypes and seeds, R99's GC-rich +-1 wrong PASS calls went from 2 to 0 (PRTS_ARX 12/20, SOX3 15/16), with 3 right PASS gained and 0 lost.

## Design

- **Mechanism:** a per-read burst-damage term. A read that crosses a GC run (G+C >= 0.8 over >= 30 bp) becomes a heavily damaged read with a probability that rises with the run length. Every other read keeps the adapter's current per-base model.
- **Calibration:** reads crossing a TBX1- or PRTS_ARX-class tract should be damaged about 3 % of the time, as in HG002. Flank, pure-CAG and AT-rich rates must stay unchanged, within the measurement noise.
- **Where it lives:**
  - ReSeq2 is external, so this is either a native short-read adapter calibrated to ReSeq2 outside GC runs plus the burst term, or a deterministic post-processing step on ReSeq2 output.
  - Either way it is pure core logic with all randomness from `rng::Stream`, and needs no new dependency.

## Constraints

- **Opt-in, off by default:** existing configs stay byte-identical.
- **Frozen sets:** v4 and every existing acceptance cell stay as generated, so the caller history (R59-R99) stays comparable.
- **Where it ships:** only in new cells or a v5 set with its own seeds, plus a formal A/B cell: the same haplotypes and seeds, with old and new damage.

## Acceptance

- Truth-based crossing-read damage at GCN tracts matches the flank rate (about 3-7 %). Non-GCN loci are unchanged.
- The share of reads with NM >= 10 near GCN loci matches HG002 within about 1 point.
- The A/B cell reproduces the prototype result: GCN +-1 wrong PASS calls fall and no right PASS calls are lost.

The prototype scripts used for the measurements and the A/B cell are cluster scripts: `hapedits.py`, `tractdmg.py`, `badreads.py`, `gcheal.py` and `gcab.sh`.
