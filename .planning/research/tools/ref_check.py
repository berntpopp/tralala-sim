#!/usr/bin/env python3
"""Independent reference-allele check: count repeat units in every build's reference sequence.

    python3 -I ref_check.py [--offline]   -> 04-loci/ref-check.tsv

For each locus and build it fetches the reference sequence of the STRchive interval and of any
coordinate override in the overlay (UCSC REST, cached in tools/.cache/ucsc/), then reports:
- interval length;
- the longest perfect run of the reference motif (any rotation, read in either orientation);
- the fraction of the interval covered by that motif;
- STRchive ref_copies and the overlay's ref_copies.
It is a cross-check of the curators' work, not a curator: it ignores interruptions and segments.
ponytail: one motif per locus; multi-motif loci (CNBP, TYMS, FAME) show low coverage by design.
"""
import argparse
import json
import re
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOCI = HERE.parent / "04-loci"
CACHE = HERE / ".cache" / "ucsc"
GENOME = {"hg19": "hg19", "hg38": "hg38", "t2t": "hs1"}
COMP = str.maketrans("ACGT", "TGCA")


def fetch(build, chrom, start, end, offline):
    path = CACHE / f"{build}_{chrom}_{start}_{end}.txt"
    if path.exists():
        return path.read_text()
    if offline:
        raise SystemExit(f"not cached: {path.name}")
    url = (f"https://api.genome.ucsc.edu/getData/sequence?genome={GENOME[build]};"
           f"chrom={chrom};start={start};end={end}")
    with urllib.request.urlopen(url, timeout=60) as r:
        seq = json.load(r)["dna"].upper()
    CACHE.mkdir(parents=True, exist_ok=True)
    path.write_text(seq)
    time.sleep(1)  # UCSC asks API clients for at most about 1 request per second
    return seq


def best_run(seq, motif):
    """Longest run of whole motif units (any rotation, either strand) and the bp it covers."""
    best = 0
    for m in {motif, motif.translate(COMP)[::-1]}:
        for i in range(len(m)):
            rot = m[i:] + m[:i]
            for hit in re.finditer(f"(?:{re.escape(rot)})+", seq):
                best = max(best, len(hit.group()) // len(m))
    return best, best * len(motif)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args()
    rows = ["id\tbuild\tinterval_src\tchrom\tstart0\tend\tlen\tmotif\tbest_run_units\t"
            "motif_cov\tstrchive_ref_copies\toverlay_ref_copies"]
    for sp in sorted(p for p in (LOCI / "strchive-seeds").glob("*.json") if p.stem != "SOURCE"):
        seed = json.loads(sp.read_text())
        motifs = seed["motifs"].get("reference_motif_reference_orientation", {}).get("value") or []
        motif = (motifs[0] if motifs else "").upper()
        sc = seed["motifs"].get("ref_copies", {}).get("value", "")
        op = LOCI / "overlays" / f"{sp.stem}.overlay.json"
        ov = json.loads(op.read_text()) if op.exists() else {"fields": []}
        oc = next((f.get("value") for f in ov["fields"]
                   if f["path"] == "motifs.ref_copies" and "value" in f), "")
        for build, c in seed["coordinates"].items():
            intervals = [("strchive", c)]
            intervals += [("overlay", f["value"]) for f in ov["fields"]
                          if f["path"] == f"coordinates.{build}" and isinstance(f.get("value"), dict)
                          and "start0" in f["value"]]
            for src, iv in intervals:
                seq = fetch(build, iv["chrom"], iv["start0"], iv["end"], a.offline)
                units, cov = best_run(seq, motif) if motif else (0, 0)
                rows.append("\t".join(map(str, [
                    sp.stem, build, src, iv["chrom"], iv["start0"], iv["end"], len(seq), motif,
                    units, f"{cov / max(len(seq), 1):.2f}", sc,
                    json.dumps(oc) if isinstance(oc, (dict, list)) else oc])))
    (LOCI / "ref-check.tsv").write_text("\n".join(rows) + "\n")
    print(f"{len(rows) - 1} locus×build×interval rows -> {LOCI / 'ref-check.tsv'}")


if __name__ == "__main__":
    main()
