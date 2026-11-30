"""chgtruth: rows whose REPCN differs between tags A and B, judged against truth.json (pack counted_segments, largest-fraction
component per copy; passenc.py convention): closer / further / same distance (sum |err| over sorted alleles), exact and PASS
per tag, per cell. Aggregates only, plus locus-level lines (no sample IDs; synthetic cells).
A sweep with one tag only, an empty calls file or no truth.json stops it (exit 2).
    python3 -I chgtruth.py A B CELL ...      python3 -I chgtruth.py --selftest"""
import collections
import glob
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


def ident():
    """First output line: the script's sha256 and the repo commit, so every verdict names the code that made it."""
    p = Path(__file__).resolve()
    sha = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    try:
        git = subprocess.run(["git", "-C", str(p.parent), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        git = "none"
    return f"# {p.name} sha256:{sha} git:{git}"


def pair(sw, a, b, name):
    """Both tags' `name` file (calls.vcf / calls.tsv) of a sweep. A sweep with neither is not called (skipped, counted); one
    with only one tag, or a missing, empty or header-less file, stops the check (exit 2): a missing call set must never
    read as "no change"."""
    fa, fb = (glob.glob(f"{sw}/bench/*.{t}.tralala_pack/{name}") for t in (a, b))
    if not fa and not fb:
        return None
    for t, f in ((a, fa), (b, fb)):
        head = open(f[0]).readline() if f else ""
        if not head or (name.endswith(".vcf") and not head.startswith("##")):
            sys.exit(f"{Path(__file__).name}: missing or empty {name} for tag {t} in {sw}")
    return fa[0], fb[0]


def done(cells, n):
    """Stop (exit 2) when no sweep of any cell had both tags called."""
    if n == 0:
        sys.exit(f"{Path(__file__).name}: no sweep with calls for both tags in {' '.join(cells)}")



def dist(c, t):
    return sum(abs(x - y) for x, y in zip(sorted(c), sorted(t))) if len(c) == len(t) else None


def calls(f):
    h, *xs = [l.split("\t") for l in open(f).read().splitlines()]
    rows = {x[h.index("locus")]: dict(zip(h, x)) for x in xs}
    for ln in open(f.replace("calls.tsv", "calls.vcf")):
        if not ln.startswith("#"):
            v = ln.split("\t")
            if v[2] in rows: rows[v[2]]["filter"] = v[6]
    return rows


def truth(cell, sw):
    cfg = f"{cell}/configs/{sw.split('/')[-3]}/{sw.split('/')[-2]}.toml"; packs = {}
    if os.path.exists(cfg):
        for ln in open(cfg):
            if ln.startswith("pack"):
                pk = json.load(open(ln.split('"')[1])); packs[pk["id"]] = set(pk.get("ranges", {}).get("counted_segments") or [])
    cps = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in json.load(open(f"{sw}/truth.json")):
        cs = packs.get(r["locus"])
        cps[r["locus"]][r["copy"]].append((r["fraction"], sum(s["units"] for s in r["segments"] if not cs or s["id"] in cs)))
    return {lc: sorted(max(v)[1] for v in c.values()) for lc, c in cps.items()}


def main(a, b, cells):
    print(ident())
    tot = collections.Counter(); loc = collections.Counter(); seen = 0
    for cell in cells:
        q = collections.Counter(); name = os.path.basename(cell.rstrip("/"))
        for sw in glob.glob(f"{cell}/runs/*/*/sweep-*"):
            p = pair(sw, a, b, "calls.tsv")
            if p is None: continue
            if not os.path.exists(f"{sw}/truth.json"): sys.exit(f"chgtruth.py: no truth.json in {sw}")
            seen += 1; ra, rb, tt = calls(p[0]), calls(p[1]), truth(cell, sw)
            for lc in ra.keys() & rb.keys() & tt.keys():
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
    done(cells, seen)
    print("TOTAL", dict(tot))
    for (c, lc, k), n in sorted(loc.items()): print(f"  {c}\t{lc}\t{k}\t{n}")


def selftest():
    assert dist([12, 10], [10, 12]) == 0 and dist([9, 12], [10, 12]) == 1 and dist([5], [5, 6]) is None
    print("selftest ok")


if __name__ == "__main__":
    if len(sys.argv) < 2 or (sys.argv[1] != "--selftest" and len(sys.argv) < 4):
        sys.exit(__doc__)
    selftest() if sys.argv[1] == "--selftest" else main(sys.argv[1], sys.argv[2], sys.argv[3:])
