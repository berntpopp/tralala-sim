#!/usr/bin/env python3
"""gcbias: reweight a sweep's fragments to a real fragment-GC coverage curve (issue #154). Opt-in post-processing for
new cells only; frozen sets are never rewritten.

    python3 -I tools/gcbias.py SWEEP_DIR OUT_DIR [--reads DIR] [--curve hg002|chm]

ReSeq2 (HG002 profile) shows no high-GC dropout on tralala's locus haplotypes: on the same 69 locus windows, aligned
proper-pair fragments at fragment GC 0.75-0.90 are 1.1-1.4x expected, against 0.74-0.97 in real HG002 (NovaSeq,
PCR-free) and 0.54-0.76 in CHM1/CHM13 (HiSeq X). Each fragment (body or PCR stutter molecule, the latter on the stutter haplotype the run
wrote under work/, as gcheal) is kept with probability w(GC of its sequence): w = real / sim per 0.05 GC bin, made non-increasing above 0.50 (pool-adjacent
violators; GC bias is monotone past its optimum) and 1 below 0.50. Real genomes hold almost no fragments at GC >= 0.90,
so that range keeps the 0.85-0.90 weight instead of extrapolating. Drops are decided per fragment by an RNG seeded with
SHA-256 of its read name, so the output is deterministic. Reads come from --reads (default the sweep's reads/, e.g.
gcheal.py's output to chain the two). Writes OUT_DIR/L0.reseq2.R1.fastq, R2.fastq and manifest.tsv without the dropped
pairs, and prints kept/total per GC bin. Chimeras and reads without an origin are kept unweighted. Chained after
gcthin, it reads gcthin's manifest from --reads. Reference-only background haplotypes (pack paralogs, `background` BED
intervals) are not in haplotypes.fa: their interval comes from provenance.json inputs and their sequence from --ref,
checked against the recorded SHA-256.
"""
import argparse
import bisect
import collections
import csv
import hashlib
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I drops the script's own directory
from gcthin import gc, manifest, write_kept  # noqa: E402
from pack_seq import Fasta  # noqa: E402

# keep weight from each bin's lower GC edge upward (bins 0.05 wide); measured 2026-11-19 (#154), sim = multi2 x 12 raw
CURVES = {
    "hg002": [(0.50, 0.93), (0.55, 0.907), (0.70, 0.86), (0.75, 0.71), (0.80, 0.665)],
    "chm": [(0.50, 0.88), (0.55, 0.75), (0.65, 0.71), (0.70, 0.64), (0.75, 0.56), (0.80, 0.525)],
}


def weight(curve, g):
    edges = [e for e, _ in curve]
    i = bisect.bisect_right(edges, g) - 1
    return 1.0 if i < 0 else curve[i][1]


def reference_hap(sweep, h, ref):
    """A paralog/background haplotype: its reference interval from provenance.json inputs ("paralog/{h}" or
    "background/{lib}/{h}"), fetched from ref and checked against the recorded SHA-256."""
    inputs = json.loads((sweep / "provenance.json").read_text()).get("inputs", {}) if (sweep / "provenance.json").is_file() else {}
    hits = {json.dumps(v, sort_keys=True): v for k, v in inputs.items()
            if isinstance(v, dict) and k.split("/")[0] in ("paralog", "background") and k.split("/")[-1] == h}
    if not hits:
        raise SystemExit(f"gcbias: {sweep}: haplotype {h} is not in haplotypes.fa nor a paralog/background input")
    if len(hits) > 1:
        raise SystemExit(f"gcbias: {sweep}: haplotype {h} names {len(hits)} different reference intervals")
    if ref is None:
        raise SystemExit(f"gcbias: {sweep}: haplotype {h} is reference-only; pass --ref FASTA")
    v = next(iter(hits.values()))
    seq = Fasta(ref).fetch(v["chrom"], v["start0"], v["end"])
    if hashlib.sha256(seq.encode()).hexdigest() != v["sha256"]:
        raise SystemExit(f"gcbias: {sweep}: {ref} at {v['chrom']}:{v['start0']}-{v['end']} does not match {h}'s SHA-256")
    return seq


def reweight(sweep, out, reads=None, curve="hg002", ref=None):
    sweep, out = Path(sweep), Path(out)
    src = Path(reads) if reads else sweep / "reads"
    if out.resolve() in (src.resolve(), (sweep / "reads").resolve()):
        raise SystemExit("gcbias: OUT_DIR is a source reads directory; write the reweighted copy elsewhere")
    if curve not in CURVES:
        raise SystemExit(f"gcbias: unknown curve {curve!r} (one of {', '.join(CURVES)})")
    for mate in ("R1", "R2"):
        if not (src / f"L0.reseq2.{mate}.fastq").is_file():
            raise SystemExit(f"gcbias: {src / f'L0.reseq2.{mate}.fastq'} is missing")
    seqs, name = {}, None
    for ln in (sweep / "haplotypes.fa").read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(ln.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    rows = manifest(src, sweep).read_text().splitlines()
    col = {h: i for i, h in enumerate(rows[0].split("\t"))}
    drop, tally, unweighted = set(), collections.defaultdict(lambda: [0, 0]), 0
    for r in csv.reader(rows[1:], delimiter="\t"):
        rid, h, mol = r[col["read_id"]], r[col["hap"]], r[col["molecule"]] if "molecule" in col else "."
        if r[col["hap_start"]] == "." or not (mol == "." or mol.startswith("stutter:")):
            unweighted += 1  # no origin (adapter-only) or a chimera: no single sequence to take GC from; kept
            continue
        if mol != ".":  # a PCR stutter molecule: coordinates are on the stutter haplotype the run wrote (as gcheal)
            f = r[col["orig_name"]].split(":")
            if len(f) < 3 or h + ".stutter_" not in f[2]:
                raise SystemExit(f"gcbias: stutter row {rid}: orig_name {r[col['orig_name']]} does not name its stutter haplotype")
            h = f[2]
            if h not in seqs:
                fa = sweep / "work" / "reseq2" / h / f"{h}.fa"
                if not fa.is_file():
                    raise SystemExit(f"gcbias: stutter molecule {rid} needs {fa}, which is missing")
                seqs[h] = "".join(ln.strip().upper() for ln in open(fa) if not ln.startswith(">"))
        if h not in seqs:
            seqs[h] = reference_hap(sweep, h, ref)
        s, e = int(r[col["hap_start"]]), int(r[col["hap_end"]])
        g = gc(seqs[h][s:e])
        b = min(19, int(g * 20))
        tally[b][1] += 1
        if random.Random(int(hashlib.sha256(f"{rid}/gcbias".encode()).hexdigest()[:16], 16)).random() < weight(CURVES[curve], g):
            tally[b][0] += 1
        else:
            drop.add(rid)
    write_kept(src, sweep, out, drop, "gcbias")
    return {"fragments": sum(t for _, t in tally.values()), "dropped": len(drop), "bins": dict(tally), "unweighted": unweighted}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sweep")
    ap.add_argument("out")
    ap.add_argument("--reads", help="FASTQ source directory (default: SWEEP_DIR/reads)")
    ap.add_argument("--curve", default="hg002", help="real fragment-GC curve: hg002 (NovaSeq) or chm (HiSeq X, low end)")
    ap.add_argument("--ref", help="reference FASTA (with .fai) for paralog/background reads")
    a = ap.parse_args(argv)
    r = reweight(a.sweep, a.out, a.reads, a.curve, a.ref)
    print(f"fragments {r['fragments']}\tdropped {r['dropped']}\tunweighted (chimera / no origin) {r['unweighted']}")
    for b in sorted(r["bins"]):
        k, n = r["bins"][b]
        print(f"gc {b / 20:.2f}-{(b + 1) / 20:.2f}\tkept {k}/{n}")


if __name__ == "__main__":
    main()
