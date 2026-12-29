"""chgtruth: rows whose REPCN differs between tags A and B, judged against truth.json (pack counted_segments, largest-fraction
component per copy; passenc.py convention): closer / further / same distance (sum |err| over sorted alleles), exact and PASS
per tag, per cell. Aggregates only, plus locus-level lines (no sample IDs; synthetic cells).
A sweep with one tag only, an empty calls file or no truth.json stops it (exit 2).
    python3 -I chgtruth.py A B CELL ...      python3 -I chgtruth.py --selftest"""
import collections
import glob
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from _common import die, done, ident, pair  # noqa: E402


def dist(c, t):
    return sum(abs(x - y) for x, y in zip(sorted(c), sorted(t))) if len(c) == len(t) else None


def calls(f):
    with open(f) as fh:
        h, *xs = [l.split("\t") for l in fh.read().splitlines()]
    rows = {x[h.index("locus")]: dict(zip(h, x)) for x in xs}
    with open(f.replace("calls.tsv", "calls.vcf")) as fh:
        for ln in fh:
            if not ln.startswith("#"):
                v = ln.split("\t")
                if v[2] in rows: rows[v[2]]["filter"] = v[6]
    return rows


def truth(cell, sw):
    cfg = f"{cell}/configs/{sw.split('/')[-3]}/{sw.split('/')[-2]}.toml"; packs = {}
    if os.path.exists(cfg):
        with open(cfg) as fh:
            for ln in fh:
                if ln.startswith("pack"):
                    with open(ln.split('"')[1]) as pfh:
                        pk = json.load(pfh)
                    packs[pk["id"]] = set(pk.get("ranges", {}).get("counted_segments") or [])
    cps = collections.defaultdict(lambda: collections.defaultdict(list))
    with open(f"{sw}/truth.json") as fh:
        rows = json.load(fh)
    for r in rows:
        cs = packs.get(r["locus"])
        cps[r["locus"]][r["copy"]].append((r["fraction"], sum(s["units"] for s in r["segments"] if not cs or s["id"] in cs)))
    return {lc: sorted(max(v)[1] for v in c.values()) for lc, c in cps.items()}


def main(a, b, cells):
    print(ident(__file__))
    tot = collections.Counter(); loc = collections.Counter(); seen = 0; compared = 0
    for cell in cells:
        q = collections.Counter(); name = os.path.basename(cell.rstrip("/"))
        for sw in glob.glob(f"{cell}/runs/*/*/sweep-*"):
            p = pair(sw, a, b, "calls.tsv", __file__)
            if p is None: continue
            if not os.path.exists(f"{sw}/truth.json"): die(f"chgtruth.py: no truth.json in {sw}")
            seen += 1; ra, rb, tt = calls(p[0]), calls(p[1]), truth(cell, sw)
            if not ra or not rb:
                die(f"chgtruth.py: 0 call records in {sw}")
            if ra.keys() != rb.keys():
                die(f"chgtruth.py: locus mismatch in {sw}: only_in_{a}={len(ra.keys() - rb.keys())} only_in_{b}={len(rb.keys() - ra.keys())}")
            for lc in ra.keys() & tt.keys():
                compared += 1
                x, y = ra[lc], rb[lc]
                p = lambda r: [int(v) for v in r["repcn"].split("/")] if r["repcn"] not in (".", "") else None  # noqa: E731
                ca, cb, t = p(x), p(y), tt[lc]
                pa, pb = x.get("filter") == "PASS", y.get("filter") == "PASS"
                if pa != pb:  # PASS gained or lost: is that call right?
                    q[("+PASS" if pb else "-PASS") + (" exact" if (cb if pb else ca) and dist(cb if pb else ca, t) == 0 else " wrong")] += 1
                if x["repcn"] == y["repcn"] and x["gt"] == y["gt"]: continue
                da, db = (dist(ca, t) if ca else None), (dist(cb, t) if cb else None)
                k = "nocall" if da is None or db is None else "closer" if db < da else "further" if db > da else "same"
                q["changed"] += 1; q[k] += 1; q[f"exact {a}"] += da == 0; q[f"exact {b}"] += db == 0
                q[f"PASS {a}"] += x.get("filter") == "PASS"; q[f"PASS {b}"] += y.get("filter") == "PASS"
                q["wrongPASS " + a] += x.get("filter") == "PASS" and da != 0; q["wrongPASS " + b] += y.get("filter") == "PASS" and db != 0
                loc[(name, lc, k)] += 1
        if q: print(name, dict(q))
        tot.update(q)
    done(cells, seen, __file__)
    if compared == 0:
        die(f"chgtruth.py: 0 compared rows in {' '.join(cells)}")
    print("TOTAL", dict(tot))
    for (c, lc, k), n in sorted(loc.items()): print(f"  {c}\t{lc}\t{k}\t{n}")


def selftest():
    assert dist([12, 10], [10, 12]) == 0 and dist([9, 12], [10, 12]) == 1 and dist([5], [5, 6]) is None
    print("selftest ok")


if __name__ == "__main__":
    if len(sys.argv) < 2 or (sys.argv[1] != "--selftest" and len(sys.argv) < 4):
        die(__doc__)
    selftest() if sys.argv[1] == "--selftest" else main(sys.argv[1], sys.argv[2], sys.argv[3:])
