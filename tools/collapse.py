"""collapse: het->hom call changes between two tralala_caller tags in one set (audit of a caller rule that drops an allele).
Per (run, bam, locus) where BASE calls het and NEW calls hom: LOST = truth het (a true het collapsed), FIXED = truth hom (a
false het removed). LOST_EXP = LOST where the truth long allele is > 2x the short one and the NEW call is below half of it
(an expansion collapsed to normal). Truth is al_units, the allele units score.py judges tralala_caller by; calls are
eh_repcn. Prints period (truth bp / units), truth, BASE, NEW, GQ and FILTER. Sealed sets: counts only.
    python3 -I tools/collapse.py SET BASE NEW"""
import collections
import csv
import glob
import sys
from pathlib import Path

S, A, B = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
sealed = any("_ho" in p or "heldout" in p for p in S.resolve().parts)


def rows(tag):
    out = {}
    for f in glob.glob(f"{S}/**/calls.tralala_caller.{tag}.tsv", recursive=True):
        for r in csv.DictReader(open(f), delimiter="\t"):
            out[(r["run"], r["bam"], r["locus"])] = r
    return out


def units(s):
    try:
        u = [int(x) for x in s.split("/")]
    except (AttributeError, ValueError):
        return None
    return u if len(u) == 2 else None


a, b = rows(A), rows(B)
n = collections.Counter()
for k in sorted(a.keys() & b.keys()):
    x, y = a[k], b[k]
    t, ca, cb = units(y["al_units"]), units(x["eh_repcn"]), units(y["eh_repcn"])
    if not (t and ca and cb) or ca[0] == ca[1] or cb[0] != cb[1]:
        continue
    kind = "FIXED" if t[0] == t[1] else "LOST"
    if kind == "LOST" and max(t) > 2 * min(t) and cb[0] < max(t) / 2:
        kind = "LOST_EXP"
    bp = units(y["truth_al_bp"])
    per = round(sum(bp) / sum(t)) if bp and sum(t) else "?"
    n[kind] += 1
    if not sealed:
        print(f"{kind}\t{k[2]}\tperiod {per}\ttruth {y['al_units']}\t{A} {x['eh_repcn']} GQ {x['gq']} {x['filter']}"
              f"\t{B} {y['eh_repcn']} GQ {y['gq']} {y['filter']}\t{k[0].split('/runs/')[-1]} {k[1]}")
print(f"## {S.name}: het->hom {sum(n.values())}: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
