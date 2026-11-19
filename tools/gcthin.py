#!/usr/bin/env python3
"""gcthin: remove ReSeq2's excess fragment ends inside GC-rich repeat tracts from one sweep (issue #142). Opt-in
post-processing for new cells only; frozen sets are never rewritten.

    python3 -I tools/gcthin.py SWEEP_DIR LOCUS OUT_DIR [--reads DIR] [--p 0.23] [--gc 0.85]

ReSeq2 starts about 27 % too many fragments inside repeat tracts with G+C >= 0.85, measured as read-start density in the
tract over its flanks: 1.19 in the sim against 0.91 and 0.94 in two real 30x samples. Each fragment (body or PCR stutter
molecule, as in gcheal.py) with an end inside such a tract is dropped with probability --p (default 1 - 0.92 / 1.19).
Drops are decided per fragment by an RNG seeded with SHA-256 of its read name, so the output is deterministic. The
tract GC is that of the base haplotype's tract. When no locus tract reaches --gc, nothing is written and the sweep keeps
its reads. Reads come from --reads (default the sweep's reads/, e.g. gcheal.py's output to chain the two). Writes
OUT_DIR/L0.reseq2.R1.fastq, R2.fastq and manifest.tsv without the dropped pairs, and prints the counts.
"""
import argparse
import csv
import hashlib
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I drops the script's own directory
from gcheal import fragments, haplotypes, records  # noqa: E402

P_DROP, GC_MIN = round(1 - 0.92 / 1.19, 2), 0.85


def gc(seq):
    return sum(c in "GCgc" for c in seq) / max(1, len(seq))


def manifest(src, sweep):
    """The manifest of the reads in src: a thinning step's own (gcthin/gcbias output), else the sweep's (gcheal keeps
    every read, so its output has none)."""
    own = Path(src) / "L0.reseq2.manifest.tsv"
    return own if own.is_file() else Path(sweep) / "reads" / "L0.reseq2.manifest.tsv"


def write_kept(src, sweep, out, drop, tool):
    """Copy src's R1/R2 FASTQs and the sweep's manifest to out without the read pairs in drop (shared with gcbias)."""
    out.mkdir(parents=True, exist_ok=True)
    order = {}
    for mate in ("R1", "R2"):
        order[mate], gone = [], 0
        with open(out / f"L0.reseq2.{mate}.fastq", "w") as fh:
            for name, seq, qual in records(src / f"L0.reseq2.{mate}.fastq"):
                order[mate].append(name)
                if name in drop:
                    gone += 1
                else:
                    fh.write(f"@{name}\n{seq}\n+\n{qual}\n")
        if gone != len(drop):
            raise SystemExit(f"{tool}: {src} {mate} holds {gone} of the {len(drop)} reads to drop; reads and manifest disagree")
    if order["R1"] != order["R2"]:
        raise SystemExit(f"{tool}: R1/R2 FASTQs in {src} differ in read names or order")
    with open(manifest(src, sweep)) as src_man, open(out / "L0.reseq2.manifest.tsv", "w") as dst_man:
        rd = csv.reader(src_man, delimiter="\t")
        wr = csv.writer(dst_man, delimiter="\t", lineterminator="\n")
        wr.writerow(next(rd))
        for row in rd:
            if row[0] not in drop:
                wr.writerow(row)


def thin(sweep, locus, out, reads=None, p=P_DROP, gc_min=GC_MIN):
    sweep, out = Path(sweep), Path(out)
    src = Path(reads) if reads else sweep / "reads"
    if out.resolve() in (src.resolve(), (sweep / "reads").resolve()):
        raise SystemExit("gcthin: OUT_DIR is a source reads directory; write the thinned copy elsewhere")
    hs, tr = haplotypes(sweep, locus)
    rich = {h for h, (a, b) in tr.items() if gc(hs[h][a:b]) >= gc_min}
    if not rich:
        for f in ("L0.reseq2.R1.fastq", "L0.reseq2.R2.fastq", "L0.reseq2.manifest.tsv"):  # no stale copy outlives a skip
            (out / f).unlink(missing_ok=True)
        return {"fragments": 0, "in_tract": 0, "dropped": 0, "skipped": True}
    for mate in ("R1", "R2"):
        if not (src / f"L0.reseq2.{mate}.fastq").is_file():
            raise SystemExit(f"gcthin: {src / f'L0.reseq2.{mate}.fastq'} is missing (a skipped gcheal writes none)")
    base = dict(tr)
    frag = fragments(sweep, hs, tr)
    with open(manifest(src, sweep)) as fh:  # only reads still in src: an earlier gcbias/gcthin step may have dropped some
        present = {ln.split("\t", 1)[0] for ln in fh}
    frag = {k: v for k, v in frag.items() if k in present}
    drop, n_in = set(), 0
    for name, (h, s, e, _) in frag.items():
        b = next((x for x in base if h == x or x + ".stutter_" in h), None)
        if b not in rich:
            continue
        ts, te = tr[h]
        if ts <= s < te or ts < e <= te:  # a fragment end inside the tract
            n_in += 1
            if random.Random(int(hashlib.sha256(f"{name}/thin".encode()).hexdigest()[:16], 16)).random() < p:
                drop.add(name)
    write_kept(src, sweep, out, drop, "gcthin")
    return {"fragments": len(frag), "in_tract": n_in, "dropped": len(drop), "skipped": False}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("sweep", "locus", "out"):
        ap.add_argument(name)
    ap.add_argument("--reads", help="FASTQ source directory (default: SWEEP_DIR/reads)")
    ap.add_argument("--p", type=float, default=P_DROP, help="drop probability of a fragment with an end in a GC-rich tract")
    ap.add_argument("--gc", type=float, default=GC_MIN, help="tract G+C share at or above which fragments are thinned")
    a = ap.parse_args(argv)
    r = thin(a.sweep, a.locus, a.out, a.reads, a.p, a.gc)
    if r["skipped"]:
        print(f"skipped: no locus tract with G+C >= {a.gc}")
        return
    print(f"fragments {r['fragments']}\tend in GC-rich tract {r['in_tract']}\tdropped {r['dropped']}")


if __name__ == "__main__":
    main()
