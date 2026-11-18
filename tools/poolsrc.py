"""poolsrc: which loci the read pairs of a motif family come from in one sweep: the check for pool leaks in multi-locus BAMs.
A mate is in family when >= 90 % of its bases lie in runs of the motifs' rotations or their reverse complements; pairs with
both mates in family are counted by source locus (pack id, both haplotypes pooled; stutter rows carry their base hap).
Reads come from --reads (default SWEEP/reads; point it at the healed/thinned FASTQs the BAM was aligned from).
    python3 -I tools/poolsrc.py SWEEP MOTIF[,MOTIF...] [--reads DIR]"""
import argparse
import collections
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I drops the script's own directory
from gcheal import COMP, records  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("sweep", type=Path)
ap.add_argument("motifs", help="comma-separated motifs: their union is the family")
ap.add_argument("--reads", type=Path, help="FASTQ directory (default: SWEEP/reads)")
o = ap.parse_args()
ms = o.motifs.upper().split(",")
src = o.reads or o.sweep / "reads"
rots = {x[i:] + x[:i] for m in ms for x in (m, m.translate(COMP)[::-1]) for i in range(len(m))}
pat = re.compile("(?:" + "|".join(sorted(rots)) + "){2,}")


def fam(s):
    return sum(len(x.group()) for x in pat.finditer(s)) >= 0.9 * len(s)


r1 = {n for n, s, _ in records(src / "L0.reseq2.R1.fastq") if fam(s)}
both = {n for n, s, _ in records(src / "L0.reseq2.R2.fastq") if n in r1 and fam(s)}
hap = {r["read_id"]: r["hap"] for r in csv.DictReader(open(o.sweep / "reads" / "L0.reseq2.manifest.tsv"), delimiter="\t")}
missing = both - hap.keys()
if missing:
    raise SystemExit(f"poolsrc: {len(missing)} reads of {src} are not in the manifest, e.g. {sorted(missing)[0]}")
c = collections.Counter(re.sub(r"\.c\d.*", "", hap[n]) for n in both)
print(o.sweep.parent.name, ",".join(ms), "pairs both mates in family", len(both),
      dict(sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))))  # ties by name: set order varies per run
