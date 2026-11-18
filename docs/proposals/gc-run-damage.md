# Proposal: realistic in-tract damage at GC-rich repeat tracts (issue #129)

Status: route B implemented (`tools/gcheal.py`, #136, #137) and on by default in v5 (`docs/benchmark-short.md`); route A not implemented.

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

The prototype scripts (`hapedits.py`, `tractdmg.py`, `badreads.py`, `gcheal.py`, `gcab.sh`) are benchmark-cluster scripts, outside this repo; route B ports `gcheal.py`.

## Specification (to settle before implementation)

- **Metric:** a read is *damaged* when it has >= 10 edits against its true haplotype window (banded edit distance), the same metric as the measurement above. The target is that GCN-crossing reads are damaged at the flank rate of the same sweep, within 2 points. In-repo tests use this metric only. HG002 checks are a sanity check outside the repo.
- **GC run:** maximal runs on the *haplotype* sequence, never on read bases, so the model cannot feed back on its own errors. A run is a window of at least 30 bp with G+C >= 0.8, found by a sliding window. A read *crosses* a run when its haplotype window overlaps at least 1 bp of it. The decision is per read; mates are decided independently.
- **Route A, native:** add burst damage with p = min(p_max, a * (L - 30) / 100) for run length L >= 30 bp. A burst places k edits (Poisson, mean 25) uniformly inside the overlapped run, with substitutions and 1-3 bp indels in a configured ratio. Parameters are adapter TOML keys; locus names never appear in code.
- **Route B, ReSeq2 post-processing:** heal the excess instead. A damaged crossing read is redrawn from its haplotype window, keeping its name and quality string, with probability p = max(0, 1 - flank_share / cross_share) estimated per sweep. This is the route the prototype used. It needs no new error model, but it depends on the ReSeq2 manifest for read origin.
- **Determinism:** each read draws from its own stream, derived with `derive_seed` from the job seed and the read name, never from processing order. This matters because ReSeq2 output is `sorted_exact`.
- **In-repo tests:**
  - a unit test of the GC-run finder on synthetic sequence;
  - option off: output byte-identical to today;
  - option on: identical bytes at different `-j`;
  - on a synthetic GC tract, the damaged share matches the configured rate (route A) or the flank share (route B).
