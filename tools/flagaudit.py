#!/usr/bin/env python3
"""FILTER audits of two tralala_caller arms on benchmark sets (diverse layout: SET/runs/<arm>/<cfg>/calls.tralala_caller.TAG.tsv).

    python3 -I tools/flagaudit.py lowerbound NEW BASE SET...   # LowerBound: is truth >= the call's lower end?
    python3 -I tools/flagaudit.py pass BASE NEW SET... [--floor GQ]   # PASS precision/recall and paired flips

lowerbound: per set x locus x stratum, the NEW calls with FILTER LowerBound; truth (long allele, truth_al_bp) against
the lower end of the long allele's VCF REPCI, in bp: AL - (REPCN - lower) x the first motif's length. The caller TSV
has no REPCI, so the VCF (run/bench/*.NEW.tralala_caller/calls.vcf) is the source: a missing VCF or record is an
error, a "." lower end counts as no_ci, and mixed-length motifs (no single unit bp) count as mixed_motif.
was_PASS / was_exact count flagged calls that were PASS / exact in BASE (BASE "-" skips it).
pass: right = PASS and exact (exact_al_units), wrong = PASS and not exact; --floor projects a PASS floor (GQ below it
is not PASS); paired flips BASE -> NEW. A set with "_ho" or "heldout" in any path part is sealed: counts only.
"""
import argparse
import collections
import csv
import glob
import sys
from pathlib import Path

def calls(set_dir, tag):
    """{(run, locus): row} over a set's call TSVs for one tralala_caller arm; no TSV at all is an error (a typo'd tag)."""
    rows, files = {}, sorted(glob.glob(f"{set_dir}/runs/*/*/calls.tralala_caller.{tag}.tsv"))
    if not files:
        sys.exit(f"flagaudit: no calls.tralala_caller.{tag}.tsv under {set_dir}/runs/*/*")
    for f in files:
        with open(f) as fh:
            rows.update(((r["run"], r["locus"]), r) for r in csv.DictReader(fh, delimiter="\t"))
    return rows


def sealed(set_dir):
    """Held-out (counts only): any path part names it, e.g. tralala-mosaic/mos_ho or work/heldout/lr2."""
    return any("_ho" in p or "heldout" in p for p in Path(set_dir).resolve().parts)


def vcf_lower_bp(run, tag, locus):
    """Lower end of the long allele's REPCI in bp (the caller sorts AL/REPCN/REPCI together, long last); None for a
    "." value, "mixed" when the motifs differ in length. A missing or ambiguous VCF or record is an error."""
    vs = glob.glob(f"{run}/bench/*.{tag}.tralala_caller/calls.vcf")
    if len(vs) != 1:
        sys.exit(f"flagaudit: want one {run}/bench/*.{tag}.tralala_caller/calls.vcf, found {len(vs)}")
    with open(vs[0]) as fh:
        recs = [x for x in (line.split("\t") for line in fh.read().splitlines() if not line.startswith("#"))
                if f"TRID={locus};" in x[7] + ";"]
    if len(recs) != 1:
        sys.exit(f"flagaudit: want one {locus} record in {vs[0]}, found {len(recs)}")
    x = recs[0]
    info = dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
    f = dict(zip(x[8].split(":"), x[9].split(":")))
    al, cn, lo = f["AL"].split(",")[-1], f["REPCN"].split("/")[-1], f["REPCI"].split("/")[-1].split("-")[0]
    if "." in (al, cn, lo) or "" in (al, cn, lo):
        return None
    if len({len(m) for m in info["MOTIFS"].split(",")}) > 1:
        return "mixed"  # the caller's unit bp is not one motif's length here; not judged
    return int(al) - (int(cn) - int(lo)) * len(info["MOTIFS"].split(",")[0])


def lowerbound(new, base, sets):
    agg, out = collections.defaultdict(collections.Counter), []
    for s in sets:
        b = calls(s, base) if base != "-" else {}
        for k, r in calls(s, new).items():
            a = agg[(s, r["locus"], r.get("stratum", ""))]
            a["n"] += 1
            if "LowerBound" not in r["filter"]:
                continue
            a["lb"] += 1
            lo, ts = vcf_lower_bp(r["run"], new, r["locus"]), r["truth_al_bp"].replace(",", "/").split("/")
            t = max(int(x) for x in ts) if "." not in ts and "" not in ts else None  # copy order is not length order
            if lo == "mixed":
                a["mixed"] += 1
            elif lo is None or t is None:
                a["no_ci"] += 1
            elif t >= lo:
                a["inside"] += 1
            else:
                a["outside"] += 1
                if not sealed(s):
                    out.append(f"  outside {r['locus']} {Path(r['run']).parent.name} {r['al_units']} {r['eh_repcn']} "
                               f"truth_bp {t} lower_bp {lo}")
            q = b.get(k)
            a["was_pass"] += bool(q and q["filter"] == "PASS")
            a["was_exact"] += bool(q and q["exact_al_units"] == "1")
    tot = collections.Counter()
    cols = ("n", "lb", "inside", "outside", "no_ci", "mixed", "was_pass", "was_exact")
    print("set\tlocus\tstratum\tn\tLowerBound\ttruth>=lower\ttruth<lower\tno_ci\tmixed_motif\twas_PASS\twas_exact")
    for k, a in sorted(agg.items()):
        tot.update(a)
        if a["lb"] and not sealed(k[0]):  # sealed sets: TOTAL only (score.py --sealed allows no per-stratum detail)
            print("\t".join(k) + "".join(f"\t{a[x]}" for x in cols))
    print(f"TOTAL n={tot['n']} LowerBound={tot['lb']} inside={tot['inside']} outside={tot['outside']} no_ci={tot['no_ci']} "
          f"mixed_motif={tot['mixed']} was_PASS={tot['was_pass']} was_exact={tot['was_exact']}")
    print("\n".join(out))


def passdiff(base, new, sets, floor):
    is_pass = lambda r: r["filter"] == "PASS" and int(r["gq"] or 0) >= floor  # noqa: E731
    is_exact = lambda r: r["exact_al_units"] == "1"  # noqa: E731
    for s in sets:
        d = {t: calls(s, t) for t in (base, new)}
        print(f"== {Path(s).name}{' (sealed: counts only)' if sealed(s) else ''}")
        for t in (base, new):
            r = list(d[t].values())
            ex, p = sum(map(is_exact, r)), sum(map(is_pass, r))
            right = sum(is_pass(x) and is_exact(x) for x in r)
            print(f"  {t:8s} n {len(r):5d} exact {ex:5d} PASS {p:5d} right {right:5d} wrong {p - right:3d}"
                  f"  prec {right / max(p, 1):.4f} recall {right / max(ex, 1):.4f}")
        b, n = d[base], d[new]
        ks = sorted(b.keys() & n.keys())
        flip = lambda f: [k for k in ks if f(b[k], n[k])]  # noqa: E731
        lost = flip(lambda x, y: is_pass(x) and is_exact(x) and not is_pass(y))
        gain = flip(lambda x, y: is_pass(y) and is_exact(y) and not is_pass(x))
        wrem = flip(lambda x, y: is_pass(x) and not is_exact(x) and not is_pass(y))
        wadd = flip(lambda x, y: is_pass(y) and not is_exact(y) and not is_pass(x))
        changed = sum(b[k]["eh_repcn"] != n[k]["eh_repcn"] for k in ks)
        print(f"  {base}->{new} paired {len(ks)}: right PASS lost {len(lost)} gained {len(gain)} | wrong PASS removed "
              f"{len(wrem)} added {len(wadd)} | call changed {changed}")
        if sealed(s):
            continue
        for label, keys in (("lost", lost), ("wrong-left", [k for k in ks if is_pass(n[k]) and not is_exact(n[k])])):
            for k in keys:
                x, y = b[k], n[k]
                print(f"    {label} {Path(k[0]).parent.name} {k[1]} truth {y['al_units']} {base} {x['eh_repcn']} "
                      f"{x['filter']} GQ{x['gq']} | {new} {y['eh_repcn']} {y['filter']} GQ{y['gq']}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    lb = sub.add_parser("lowerbound")
    lb.add_argument("new")
    lb.add_argument("base")
    lb.add_argument("sets", nargs="+")
    pd = sub.add_parser("pass")
    pd.add_argument("base")
    pd.add_argument("new")
    pd.add_argument("sets", nargs="+")
    pd.add_argument("--floor", type=int, default=0, help="project a PASS floor: GQ below it is not PASS (0 = as called)")
    a = ap.parse_args(argv)
    if a.cmd == "lowerbound":
        lowerbound(a.new, a.base, a.sets)
    else:
        passdiff(a.base, a.new, a.sets, a.floor)


if __name__ == "__main__":
    main()
