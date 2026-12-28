#!/usr/bin/env python3
"""famescore: ws-15 verdict over FAME referee cells (motif-gated class detection) for one caller TAG.

    python3 -I tools/famescore.py TAG --packs DIR CELL...

Reads CELL/runs/<arm>/<cfg>/sweep-*/bench/*.TAG.tralala_pack/calls.vcf (INFO STR_ZYG); the arm is the runs/
subdir, the coverage the cfg name's second-to-last "-" field when it ends in x (e.g. L-10x-0), else 30.
Kinds from truth.json and DIR/<locus>/pack.json: carrier (a pathogenic class at fraction >= 0.5), rare (pathogenic
class only below 0.5), benign (default/benign classes, an allele > 60 units: long), normal. Rules: a carrier's
expected status is zyg.expected (carrier/at_risk for biallelic loci); called unaffected is a FALSE NEGATIVE, another
status misclass, an abstain (zyg.ABSTAIN) tolerated (tol) only at <= 10x, else abstain. benign / normal / rare called
affected, at_risk or carrier is a FALSE POSITIVE; normal/benign should be unaffected (else abstain, a specificity
miss); rare otherwise ok. A truth locus without a call record is no_call.
Prints a (cell, arm, locus, kind, result) tally, a one-line total (with the missing calls.vcf count) and the FN / FP / misclass
list (first 40). A sealed CELL (flagaudit.sealed) is left out of that list: counts only.
"""
import argparse
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
import zyg  # noqa: E402
from flagaudit import sealed  # noqa: E402

POS = {"affected", "at_risk", "carrier"}


def records(path):
    return [ln.split("\t") for ln in path.read_text().splitlines() if ln and ln[0] != "#"]


def coverage(cfg):
    f = cfg.split("-")
    return int(f[-2].rstrip("x")) if len(f) > 1 and f[-2].endswith("x") else 30


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("tag")
    ap.add_argument("--packs", type=Path, required=True)
    ap.add_argument("cells", type=Path, nargs="+")
    a = ap.parse_args()
    packs, tally, bad = {}, collections.Counter(), []
    for cdir in a.cells:
        cell, shut = cdir.name, sealed(cdir)
        sweeps = sorted(cdir.glob("runs/*/*/sweep-*"))
        if not sweeps:
            sys.exit(f"famescore: no sweeps under {cdir}/runs/*/*/")
        for sw in sweeps:
            vs = sorted(sw.glob(f"bench/*.{a.tag}.tralala_pack/calls.vcf"))
            if not vs:
                tally[(cell, "missing")] += 1
                continue
            if len(vs) > 1:
                sys.exit(f"famescore: multiple calls.vcf for tag {a.tag} in {sw}: {', '.join(map(str, vs))}")
            v = vs[0]
            arm, cov = sw.parent.parent.name, coverage(sw.parent.name)
            tj = json.loads((sw / "truth.json").read_text())
            truth = zyg.vcf_records(sw / "truth.vcf")  # keyed by TRID; flank SNP records skipped
            calls = {}
            for f in records(v):
                i = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                calls[i.get("TRID")] = i.get("STR_ZYG", "no_call")
            for loc, (_, fmt) in truth.items():
                if loc not in packs:
                    pf = a.packs / loc / "pack.json"
                    if not pf.is_file():
                        sys.exit(f"famescore: no pack {pf}")
                    packs[loc] = json.loads(pf.read_text())
                pk = packs[loc]
                lab = {c["id"]: c.get("label") for c in pk.get("allele_classes", [])}
                hs = [h for h in tj if h["locus"] == loc]
                patho = [h for h in hs if lab.get(h["class"]) == "pathogenic"]
                u = [int(x) for x in fmt["REPCN"].split("/")]
                if patho and max(h["fraction"] for h in patho) >= 0.5:
                    kind = "carrier"
                    want = zyg.expected(pk, u, zyg.classes_of(sw / "truth.json", loc, len(u)))
                elif patho:
                    kind, want = "rare", "unaffected"
                else:
                    kind, want = ("benign" if max(u) > 60 else "normal"), "unaffected"
                got = calls.get(loc, "no_call")  # no record in an existing calls.vcf: no call, as zyg.py
                if kind == "carrier":
                    r = ("ok" if got == want else "FN" if got == "unaffected"
                         else ("tol" if cov <= 10 else "abstain") if got in zyg.ABSTAIN else "misclass")
                else:
                    r = "FP" if got in POS else "ok" if got == "unaffected" or kind == "rare" else "abstain"
                tally[(cell, arm, loc.split("_")[0], kind, r)] += 1
                if r in ("FN", "FP", "misclass") and not shut:
                    bad.append(f"{r} {cell}/{arm} {sw.parent.name}/{sw.name} {loc} truth {'/'.join(map(str, u))} "
                               f"want {want} got {got}")
    for k in sorted(tally):
        print(*k, tally[k], sep="\t")
    tot = collections.Counter()
    for k, n in tally.items():
        if len(k) == 5:
            tot[k[-1]] += n
    missing = sum(n for k, n in tally.items() if len(k) == 2)
    print(f"# {a.tag}: missing {missing} " + " ".join(f"{r} {n}" for r, n in sorted(tot.items())))
    print(*bad[:40], sep="\n")


if __name__ == "__main__":
    main()
