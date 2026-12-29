"""repcigate: REPCI-only change gate between two caller tags (ws-39). Per cell: rows where gt/repcn/str_band/str_zyg
change (must be 0), rows where only repci changes split by whether either tag's VCF FILTER has LowerBound, and on the
changed rows how many truth alleles fall inside the REPCI before and after (alleles paired in sorted order; an open
upper end '.' holds any larger value). Aggregate counts only; sealed sets are refused.
    python3 -I tools/repcigate.py BASE NEW CELLDIR..."""
import csv
import collections
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I drops the script dir
from flagaudit import sealed  # noqa: E402
from somscore import truth  # noqa: E402

HARD = ("gt", "repcn", "str_band", "str_zyg")


def _die(msg):
    print(msg, file=sys.stderr)
    sys.exit(2)


def rows(sweep, tag):
    """-> {locus: row} with the VCF FILTER added, or None if the tag did not run here."""
    f = sorted(glob.glob(f"{sweep}/bench/*.{tag}.tralala_pack/calls.tsv"))
    if not f:
        return None
    filt = {}
    with open(f[0][:-3] + "vcf") as vfh:
        for ln in vfh:
            if not ln.startswith("#"):
                v = ln.split("\t")
                info = dict(kv.split("=", 1) for kv in v[7].split(";") if "=" in kv)
                filt[info.get("TRID", v[2])] = v[6]
    with open(f[0]) as h:
        return {r["locus"]: {**r, "filter": filt.get(r["locus"], ".")} for r in csv.DictReader(h, delimiter="\t")}


def inside(repci, repcn):
    """Truth alleles inside the CI, sorted pairing; '.' or malformed counts as outside, open upper end holds."""
    try:
        t = sorted(int(x) for x in repcn.replace(",", "/").split("/"))
        ci = sorted((int(lo), float("inf") if hi == "." else int(hi))
                    for lo, hi in (iv.split("-") for iv in repci.split("/")))
    except ValueError:
        return 0
    return sum(lo <= a <= hi for a, (lo, hi) in zip(t, ci))


def main(base, new, cells):
    failed = False
    for cell in cells:
        if sealed(cell):
            _die("repcigate: sealed set refused")
        c = collections.Counter()
        for sw in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*")):
            a, b = rows(sw, base), rows(sw, new)
            if a is None and b is None:
                continue
            if a is None or b is None:
                _die(f"repcigate: missing tag {base if a is None else new} in {sw}")
            if a.keys() != b.keys():
                _die(f"repcigate: locus mismatch in {sw}")
            tv = truth(f"{sw}/truth.vcf") if Path(f"{sw}/truth.vcf").is_file() else {}
            for loc in a.keys():
                x, y = a[loc], b[loc]
                c["rows"] += 1
                if any(x[k] != y[k] for k in HARD):
                    c["HARD change"] += 1
                    continue
                if x["repci"] == y["repci"]:
                    continue
                lb = "LowerBound" in x["filter"] or "LowerBound" in y["filter"]
                k = "LB" if lb else "nonLB"
                c[f"repci change {k}"] += 1
                c[f"{k} newly WideCI"] += "WideCI" not in x["filter"] and "WideCI" in y["filter"]
                if loc in tv:
                    c[f"{k} truth alleles"] += 2
                    c[f"{k} in CI before"] += inside(x["repci"], tv[loc][0])
                    c[f"{k} in CI after"] += inside(y["repci"], tv[loc][0])
        if c["rows"] == 0:
            _die(f"repcigate: 0 compared rows in {cell}")
        if c["HARD change"] > 0:
            failed = True
        print(f"{Path(cell).name}: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        _die(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
