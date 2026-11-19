#!/usr/bin/env python3
"""thinchk: a GQ-cap audit. Every row whose gq or str_flags changes BASE -> NEW must be a called +-1-unit het flagged
THIN_PM1 that is either capped (NEW gq 15 < BASE gq) or only flagged (gq unchanged and already <= 15), with the call
(repcn) and every other flag unchanged.

    python3 -I tools/thinchk.py BASE NEW SET...

Reads raw pack-mode caller output (SET/runs/*/*/sweep-*/bench/*.TAG.tralala_pack/calls.tsv). Prints the counts of
capped, flag-only and unexpected rows; unexpected rows are listed for open sets only (sealed sets: counts). Exits 1 when
any row is unexpected.
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from colid import pair  # noqa: E402
from flagaudit import sealed  # noqa: E402

CAP = 15


def flags(v):
    return set(v.split(",")) - {".", "", "THIN_PM1"}


def kind(a, b):
    if "THIN_PM1" not in b["str_flags"].split(",") or flags(a["str_flags"]) != flags(b["str_flags"]):
        return "unexpected"  # only THIN_PM1 may be added; any other flag change is not this cap
    c = b["repcn"].split("/")
    if len(c) != 2 or not all(x.isdigit() for x in c) or abs(int(c[0]) - int(c[1])) != 1 or a["repcn"] != b["repcn"]:
        return "unexpected"
    ga, gb = int(a["gq"]), int(b["gq"])
    if gb == CAP < ga:
        return "capped"
    return "flag_only" if ga == gb <= CAP else "unexpected"


def main(base, new, sets):
    n, compared = {"capped": 0, "flag_only": 0, "unexpected": 0}, 0
    for s in map(Path, sets):
        shut = sealed(s)
        for sw in sorted(s.glob("runs/*/*/sweep-*")):
            ab = pair(sw, base, new, "thinchk")  # one tag only, or differing loci, is an error (as colid)
            if ab is None:
                continue
            a, b = ab
            for loc in a:
                compared += 1
                if all(a[loc][k] == b[loc][k] for k in ("gq", "str_flags", "repcn")):
                    continue
                k = kind(a[loc], b[loc])
                n[k] += 1
                if k == "unexpected" and not shut:
                    print(f"UNEXPECTED\t{sw}\t{loc}\t{a[loc]['repcn']} gq {a[loc]['gq']} {a[loc]['str_flags']}"
                          f" -> {b[loc]['repcn']} gq {b[loc]['gq']} {b[loc]['str_flags']}")
    if not compared:
        raise SystemExit(f"thinchk: no rows compared for {base} / {new} under {', '.join(map(str, sets))}")
    print(f"rows {compared} changed {sum(n.values())}: capped {n['capped']} flag-only {n['flag_only']} unexpected {n['unexpected']}")
    return n


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    sys.exit(1 if main(sys.argv[1], sys.argv[2], sys.argv[3:])["unexpected"] else 0)
