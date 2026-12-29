#!/usr/bin/env python3
"""Smoke-simulate locus packs on real reference genomes and check the haplotypes against them.

    python3 -I tools/smoke_packs.py --tralala-sim target/release/tralala-sim --work /tmp/x \
        --genome hg19=hg19.fa --genome hg38=hg38.fa --genome t2t=hs1.fa packs/A/pack.json...

Per pack and build: a tiny native_basic run (XX sample, 2x coverage) with copy 1 given as the
explicit reference chain (from reference_allele.structure) and copy 2 sampled from the pack.
Copy 1 must equal the reference interval plus flanks byte for byte; each haplotype must be flank +
its truth.json chain + flank. A pure_str build whose reference is interrupted (tiles_cleanly false)
cannot be written as a chain: copy 1 then gets the reference copies as a length and is not compared.
On a `reverse` build the chain is in unit orientation and the body is its reverse complement.
A segmented pack (fixed sequence or several repeats, e.g. HD_HTT) parses the reference interval (with the
build's patches applied) with its own segments and chains: the parse must be unique and match
reference_allele (structure and copies of the counted segments); copy 1 gets every repeat's chain and must
equal the patched reference byte for byte.
Each allele class (any weight) is run once more with copy 1 forced to it: the haplotype must be flank +
its segments + flank, and every repeat segment of the class must hold only its chain's units, starting
and ending where the chain allows, in the pack's segment order (a structural check of the class layout).
ponytail: pack smoke runs need local genomes; upgrade: cached genome download in CI.
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_pack import Fasta, revcomp  # noqa: E402
from pack_segments import copies, parse, structure  # noqa: E402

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
  {copy1}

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


def chain_of(structure):
    """'(CAG)3 CAA (CAG)2' -> ['CAG', 'CAG', 'CAG', 'CAA', 'CAG', 'CAG']."""
    out = []
    for tok in structure.split():
        m = re.fullmatch(r"\(([ACGT]+)\)(\d+)", tok)
        out += [m[1]] * int(m[2]) if m else [tok]
    return out


def segmented(pack):
    """Ordered segments with real fixed sequence or several repeats (not a body + empty class placeholders)."""
    return any(s["kind"] == "fixed" and s["sequence"] for s in pack["segments"]) or \
        sum(s["kind"] == "repeat" for s in pack["segments"]) > 1


def ref_body(blk, fa):
    """The reference interval with the build's patches applied."""
    s, e = blk["start0"], blk["end"]
    body = fa.fetch(blk["chrom"], s, e)
    for p in sorted(blk.get("patches", []), key=lambda p: -p["start0"]):
        body = body[:p["start0"] - s] + p["sequence"] + body[p["end"] - s:]
    return body


def squash(structure):
    """Structure text without spacing or segment bars (hand-built packs such as HD_HTT space it differently)."""
    return re.sub(r"[ |]", "", structure)


def seg_reference(pack, blk, fa):
    """Parse the (patched) reference body with the pack's own segments and chains -> (chains, error)."""
    specs = []
    for s in pack["segments"]:
        if s["kind"] == "repeat":
            ch = s["chain"]
            states = set(ch["start"]) | set(ch["transitions"]) | {u for r in ch["transitions"].values() for u in r}
            ln = s["length"]
            specs.append({"id": s["id"], "kind": "repeat", "units": {u: pack["units"][u] for u in states},
                          "first": sorted(ch["start"]), "last": ch.get("end_states") or sorted(states),
                          "length": {"dist": "fixed", "value": ln["value"]} if ln["kind"] == "fixed" else {}})
        elif s["kind"] == "reference":  # genome bases copied as is: a literal, never counted
            iv = s["builds"][build_of(pack, blk)]
            specs.append({"id": s["id"], "kind": "fixed", "sequence": fa.fetch(blk["chrom"], iv["start0"], iv["end"]),
                          "counted": False})
        else:
            specs.append(dict(s))
    got = parse(ref_body(blk, fa), specs)
    if len(got) != 1:
        return None, f"the reference has {len(got)} (not 1) decompositions into the pack's segments"
    ra, (p,) = blk["reference_allele"], got
    ranges = pack.get("ranges") or {}
    counted = [dict(sp, counted=sp["id"] in ranges.get("counted_segments", [sp["id"]]) and sp.get("counted", True))
               for sp in specs]
    text = structure(specs, p)
    for s in pack["segments"]:  # a reference segment is written `[reference N bp]` in the pack
        if s["kind"] == "reference":
            lit = next(sp["sequence"] for sp in specs if sp["id"] == s["id"])
            text = text.replace(lit, f"[reference {len(lit)} bp]", 1)
    if copies(counted, p) != ra["copies"] or squash(text) != squash(ra["structure"]):
        return None, f"reference parses to {text} ({copies(counted, p)} copies), pack says " \
                     f"{ra['structure']} ({ra['copies']})"
    return {s["id"]: list(u) for s, u in zip(specs, p) if s["kind"] == "repeat"}, None


def smoke(tralala, work, pack_path, build, fa):
    pack = json.loads(Path(pack_path).read_text())
    blk = pack["builds"][build]
    if segmented(pack):
        return smoke_segments(tralala, work, pack_path, pack, build, fa)
    ra = blk["reference_allele"]
    pure = ra.get("tiles_cleanly", True)  # an interrupted pure_str reference cannot be a chain
    ref_chain = chain_of(ra["structure"])
    copy1 = ("chain = { body = [" + ", ".join(f'"{u}"' for u in ref_chain) + "] }") if pure else \
        f"lengths = {{ body = {ra['copies']} }}"
    out, err = run(tralala, work / pack["id"] / build, build, fa, pack_path, copy1 + default_class(pack))
    if err:
        return err
    seqs, truth = out
    s, e, c = blk["start0"], blk["end"], blk["chrom"]
    ref_seq = fa.fetch(c, s - FLANK, e + FLANK)
    errs = []
    for t in truth:
        if t["copy"] == 1 and pure and (t["segments"][0]["chain"] != ref_chain or seqs[t["haplotype"]] != ref_seq):
            errs.append("copy 1 (explicit reference chain) differs from the reference interval")
        if seqs[t["haplotype"]] != flanked(pack, blk, fa, t):
            errs.append(f"copy {t['copy']} is not flank + its truth chain + flank")
    classes = pack.get("allele_classes", [])
    errs += class_runs(tralala, work, pack_path, pack, build, fa, blk)
    ref = "copy 1 = reference" if pure else f"interrupted reference {ra['structure']}: copy 1 not compared"
    return "; ".join(errs) or f"ok ({ref}; copy 2: {truth[-1]['segments'][0]['units']} units" + \
        (f"; {len(classes)} allele classes forced on copy 1" if classes else "") + ")"


def smoke_segments(tralala, work, pack_path, pack, build, fa):
    """Copy 1 = every repeat segment's reference chain; it must equal the (patched) reference byte for byte."""
    blk = pack["builds"][build]
    chains, err = seg_reference(pack, blk, fa)
    if err:
        return err
    copy1 = "chain = { " + ", ".join(f'{k} = [' + ", ".join(f'"{u}"' for u in v) + "]" for k, v in chains.items()) + " }"
    out, err = run(tralala, work / pack["id"] / build, build, fa, pack_path, copy1 + default_class(pack))
    if err:
        return err
    seqs, truth = out
    s, e, c = blk["start0"], blk["end"], blk["chrom"]
    ref_seq = fa.fetch(c, s - FLANK, s) + ref_body(blk, fa) + fa.fetch(c, e, e + FLANK)
    errs = []
    for t in truth:
        if t["copy"] == 1 and seqs[t["haplotype"]] != ref_seq:
            errs.append("copy 1 (explicit reference chains) differs from the reference interval" +
                        (" (patched)" if blk.get("patches") else ""))
        if seqs[t["haplotype"]] != flanked(pack, blk, fa, t):
            errs.append(f"copy {t['copy']} is not flank + its truth chain + flank")
    classes = pack.get("allele_classes", [])
    errs += class_runs(tralala, work, pack_path, pack, build, fa, blk)
    units = {ts["id"]: ts["units"] for ts in truth[-1]["segments"]}
    return "; ".join(errs) or f"ok (copy 1 = reference {blk['reference_allele']['structure']}" + \
        (" (patched)" if blk.get("patches") else "") + f"; copy 2: {units} units" + \
        (f"; {len(classes)} allele classes forced on copy 1" if classes else "") + ")"


def class_runs(tralala, work, pack_path, pack, build, fa, blk):
    """Each allele class forced once on copy 1: truth class, layout and haplotype must match."""
    errs = []
    for cl in pack.get("allele_classes", []):
        out, err = run(tralala, work / pack["id"] / build / f"class-{cl['id']}", build, fa, pack_path,
                       f'class = "{cl["id"]}"')
        if not err:
            t = next(t for t in out[1] if t["copy"] == 1)
            err = f"truth class {t['class']}" if t["class"] != cl["id"] else class_layout(pack, cl["id"], t)
            if not err and out[0][t["haplotype"]] != flanked(pack, blk, fa, t):
                err = "haplotype is not flank + its segments + flank"
        if err:
            errs.append(f"class {cl['id']}: {err}")
    return errs


def segments_of(pack, cls):
    """Base segments with the allele class's replacements (by id), in base order."""
    over = {s["id"]: s for c in pack.get("allele_classes", []) if c["id"] == cls for s in c["segments"]}
    return [over.get(s["id"], s) for s in pack["segments"]]


def build_of(pack, blk):
    """The build name whose block is `blk`."""
    return next(b for b, v in pack["builds"].items() if v is blk)


def flanked(pack, blk, fa, t):
    """flank + haplotype body from truth.json (repeat units; fixed sequences of its class; reference segments
    from the genome, never reverse-complemented) + flank."""
    segs = {s["id"]: s for s in segments_of(pack, t["class"])}
    s, e, c = blk["start0"], blk["end"], blk["chrom"]
    parts = []
    for ts in t["segments"]:
        seg = segs[ts["id"]]
        if seg["kind"] == "reference":
            iv = seg["builds"][build_of(pack, blk)]
            parts.append((fa.fetch(c, iv["start0"], iv["end"]), True))
        else:
            parts.append(("".join(pack["units"][u] for u in ts["chain"]) if ts["repeat"] else seg["sequence"], False))
    if blk.get("reverse"):
        parts = [(q if genomic else revcomp(q), genomic) for q, genomic in reversed(parts)]
    return fa.fetch(c, s - FLANK, s) + "".join(q for q, _ in parts) + fa.fetch(c, e, e + FLANK)


def class_layout(pack, cls, t):
    """Every repeat segment of the class holds only its chain's units, from a start to an end state."""
    segs = segments_of(pack, cls)
    if [ts["id"] for ts in t["segments"]] != [s["id"] for s in segs]:
        return f"segments {[ts['id'] for ts in t['segments']]} != pack order {[s['id'] for s in segs]}"
    for s, ts in zip(segs, t["segments"]):
        if s["kind"] != "repeat":
            continue
        ch = s["chain"]
        states = set(ch["start"]) | set(ch["transitions"]) | {u for row in ch["transitions"].values() for u in row}
        if not ts["chain"] or set(ts["chain"]) - states or ts["chain"][0] not in ch["start"] or \
                ts["chain"][-1] not in ch.get("end_states", states):
            return f"segment {s['id']}: units {sorted(set(ts['chain']))} do not follow its chain"
    return None


def default_class(pack):
    """Weighted allele classes would otherwise replace the base segments the explicit copy-1 chain is for."""
    return '\n  class = "default"' if pack.get("allele_classes") else ""


def run(tralala, d, build, fa, pack_path, copy1):
    """One simulate run; -> ((haplotype sequences, truth), None) or (None, error)."""
    d.mkdir(parents=True, exist_ok=True)
    cfg = d / "run.toml"
    cfg.write_text(RUN.format(out=d / "out", build=build, fasta=fa.path.resolve(), pack=Path(pack_path).resolve(),
                              flank=FLANK, copy1=copy1))
    r = subprocess.run([tralala, "simulate", str(cfg), "--adapters", str(ROOT / "adapters"), "--force"],
                       capture_output=True, text=True)
    if r.returncode:
        return None, f"simulate failed: {r.stderr.strip()[-500:]}"
    seqs, truth = read_fasta(d / "out" / "haplotypes.fa"), json.loads((d / "out" / "truth.json").read_text())
    if sorted(t["copy"] for t in truth) != [1, 2]:
        return None, f"truth.json copies {[t['copy'] for t in truth]}"
    err = check_vcf(d / "out" / "truth.vcf", json.loads(Path(pack_path).read_text())["builds"][build], fa, seqs, truth)
    return ((seqs, truth), None) if not err else (None, err)


def check_vcf(path, blk, fa, seqs, truth):
    """truth.vcf: REF is padding base + reference interval; each GT allele is its copy's body."""
    rec = path.read_text().splitlines()[-1].split("\t")
    s, e = blk["start0"], blk["end"]
    if (rec[0], int(rec[1])) != (blk["chrom"], s) or f";END={e};" not in rec[7]:
        return f"truth.vcf record at {rec[0]}:{rec[1]} {rec[7]}"
    if rec[3] != fa.fetch(blk["chrom"], s - 1, e).upper():
        return "truth.vcf REF is not the reference interval"
    alleles = [rec[3]] + rec[4].split(",")
    for i, gt in enumerate(rec[9].split(":")[0].split("|")):
        body = next(seqs[t["haplotype"]] for t in truth if t["copy"] == i + 1)[FLANK:-FLANK].upper()
        if alleles[int(gt)][1:] != body or (int(gt) == 0) != (body == rec[3][1:]):
            return f"truth.vcf allele {gt} of copy {i + 1} is not that haplotype"
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("packs", nargs="+")
    ap.add_argument("--tralala-sim", "--tralala", dest="tralala", required=True)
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
