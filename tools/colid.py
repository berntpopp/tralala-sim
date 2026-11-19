#!/usr/bin/env python3
"""colid: which calls.tsv columns differ between two caller tags, over every sweep of the given sets.

    python3 -I tools/colid.py BASE NEW IGNORE[,IGNORE...] SET...   # IGNORE "none" ignores nothing

Reads the raw pack-mode caller output (SET/runs/*/*/sweep-*/bench/*.TAG.tralala_pack/calls.tsv) row by row (locus) and
counts, per column, the rows whose value differs. An identity check ("only gq and str_flags may move") is "none" after
the allowed columns are ignored. A sweep where neither tag has calls is skipped only when its catalogue left every truth
locus out (catalogs/skipped.tsv), as in mccheck; a sweep with calls for one tag only, a changed locus set, or no rows
compared at all (a wrong tag or path) is an error. Prints column names and counts only, so sealed sets are safe.
"""
import collections
import csv
import json
import sys
from pathlib import Path


def calls(sw, tag):
    f = sorted(sw.glob(f"bench/*.{tag}.tralala_pack/calls.tsv"))
    if len(f) > 1:
        raise SystemExit(f"colid: {sw}: {len(f)} calls.tsv for {tag}")
    return {r["locus"]: r for r in csv.DictReader(f[0].read_text().splitlines(), delimiter="\t")} if f else None


def pair(sw, base, new, tool="colid"):
    """Both tags' rows of one sweep; None for a sweep whose catalogue left every truth locus out; errors otherwise."""
    a, b = calls(sw, base), calls(sw, new)
    if a is None and b is None:
        sk = sw / "catalogs" / "skipped.tsv"
        left_out = {ln.split("\t")[0] for ln in sk.read_text().splitlines()} if sk.is_file() else set()
        if {t["locus"] for t in json.loads((sw / "truth.json").read_text())} <= left_out:
            return None
        raise SystemExit(f"{tool}: {sw}: no calls for {base} or {new} and its loci are not catalogue-skipped")
    if a is None or b is None:
        raise SystemExit(f"{tool}: {sw}: calls for one tag only ({base if a is not None else new})")
    if set(a) != set(b):
        raise SystemExit(f"{tool}: {sw}: locus sets differ between {base} and {new}")
    return a, b


def main(base, new, ignore, sets):
    ign = set() if ignore == "none" else set(ignore.split(","))
    diff, rows = collections.Counter(), 0
    for s in map(Path, sets):
        for sw in sorted(s.glob("runs/*/*/sweep-*")):
            ab = pair(sw, base, new)
            if ab is None:
                continue
            a, b = ab
            for loc in a:
                rows += 1
                for k in (a[loc].keys() | b[loc].keys()) - ign:
                    diff[k] += a[loc].get(k) != b[loc].get(k)
    if not rows:
        raise SystemExit(f"colid: no rows compared for {base} / {new} under {', '.join(map(str, sets))}")
    changed = {k: v for k, v in sorted(diff.items()) if v}
    print(f"rows {rows} differing columns (ignoring {sorted(ign) or 'none'}): {changed or 'none'}")
    return changed


if __name__ == "__main__":
    if len(sys.argv) < 5:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
