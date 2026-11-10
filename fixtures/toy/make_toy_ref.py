#!/usr/bin/env python3
"""Regenerate the synthetic toy reference: python3 -I fixtures/toy/make_toy_ref.py fixtures/toy

One chrom `chrT`, 5000 bp of LCG pseudo-random ACGT with the toy locus at [2000, 2060):
(AAG)10 GTACGT (TTCC)6. Writes toy.fa (60 columns) and toy.fa.fai. Synthetic data only.
"""
import sys
from pathlib import Path

LEN, LOCUS_START = 5000, 2000
LOCUS = "AAG" * 10 + "GTACGT" + "TTCC" * 6

x, seq = 20261110, []
for _ in range(LEN):
    x = (x * 6364136223846793005 + 1442695040888963407) % 2**64  # Knuth MMIX LCG
    seq.append("ACGT"[x >> 62])
seq = "".join(seq)
seq = seq[:LOCUS_START] + LOCUS + seq[LOCUS_START + len(LOCUS):]

out = Path(sys.argv[1])
header = ">chrT synthetic toy reference\n"
lines = [seq[i:i + 60] for i in range(0, LEN, 60)]
(out / "toy.fa").write_text(header + "\n".join(lines) + "\n")
(out / "toy.fa.fai").write_text(f"chrT\t{LEN}\t{len(header)}\t60\t61\n")
