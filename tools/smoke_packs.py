#!/usr/bin/env python3
"""Smoke-simulate locus packs on real reference genomes and check the haplotypes against them.

    python3 -I tools/smoke_packs.py --tralala target/release/tralala --work /tmp/x \
        --genome hg19=hg19.fa --genome hg38=hg38.fa --genome t2t=hs1.fa packs/A/pack.json...

Per pack and build: a tiny native_basic run (XX sample, 2x coverage) with copy 1 fixed to the
reference copies and copy 2 sampled from the pack. Copy 1 must equal the reference interval plus
flanks byte for byte; copy 2 must be flank + unit^n + flank with n from truth.json.
ponytail: pack smoke runs need local genomes; upgrade: cached genome download in CI.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_pack import Fasta  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FLANK = 200

RUN = """[run]
seed    = 1
out_dir = "{out}"
threads = 1

[reference.{build}]
fasta = "{fasta}"

[sample]
build = "{build}"
sex   = "XX"

[[locus]]
pack     = "{pack}"
flank_bp = {flank}

  [[locus.haplotype]]
  copy    = 1
  lengths = {{ body = {copies} }}

  [[locus.haplotype]]
  copy = 2

[[library]]
kind     = "wgs"
coverage = 2.0
adapters = ["native_basic"]
"""


def read_fasta(path):
    recs, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            recs[name] = []
        else:
            recs[name].append(line.strip())
    return {k: "".join(v) for k, v in recs.items()}


def smoke(tralala, work, pack_path, build, fa):
    pack = json.loads(Path(pack_path).read_text())
    blk = pack["builds"][build]
    (unit,) = pack["units"].values()
    d = work / pack["id"] / build
    d.mkdir(parents=True, exist_ok=True)
    cfg = d / "run.toml"
    cfg.write_text(RUN.format(out=d / "out", build=build, fasta=fa.path.resolve(), pack=Path(pack_path).resolve(),
                              flank=FLANK, copies=blk["reference_allele"]["copies"]))
    r = subprocess.run([tralala, "simulate", str(cfg), "--adapters", str(ROOT / "adapters"), "--force"],
                       capture_output=True, text=True)
    if r.returncode:
        return f"simulate failed: {r.stderr.strip()[-500:]}"
    seqs, truth = read_fasta(d / "out" / "haplotypes.fa"), json.loads((d / "out" / "truth.json").read_text())
    s, e, c = blk["start0"], blk["end"], blk["chrom"]
    f5, body, f3 = fa.fetch(c, s - FLANK, s), fa.fetch(c, s, e), fa.fetch(c, e, e + FLANK)
    errs = [] if sorted(t["copy"] for t in truth) == [1, 2] else [f"truth.json copies {[t['copy'] for t in truth]}"]
    pure = blk["reference_allele"].get("tiles_cleanly", True)  # an interrupted reference cannot match a pure chain
    for t in truth:
        n = t["segments"][0]["units"]
        if t["copy"] == 1 and n != blk["reference_allele"]["copies"]:
            errs.append(f"copy 1 has {n} units, not the reference copies")
        if t["copy"] == 1 and pure and seqs[t["haplotype"]] != f5 + body + f3:
            errs.append("copy 1 differs from the reference interval")
        if seqs[t["haplotype"]] != f5 + unit * n + f3:
            errs.append(f"copy {t['copy']} is not flank + {unit}x{n} + flank")
    ref = "copy 1 = reference" if pure else f"interrupted reference {blk['reference_allele']['structure']}: copy 1 not compared"
    return "; ".join(errs) or f"ok ({ref}; copy 2: {truth[-1]['segments'][0]['units']} units)"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("packs", nargs="+")
    ap.add_argument("--tralala", required=True)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--genome", action="append", required=True, metavar="BUILD=FASTA")
    a = ap.parse_args()
    genomes = {b: Fasta(p) for b, _, p in (g.partition("=") for g in a.genome)}
    bad = 0
    for p in a.packs:
        builds = json.loads(Path(p).read_text())["builds"]
        for b in sorted(genomes):
            if b not in builds:
                msg = "build missing from pack"
            else:
                msg = smoke(a.tralala, a.work, p, b, genomes[b])
            bad += not msg.startswith("ok")
            print(f"{Path(p).parent.name} {b}: {msg}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
