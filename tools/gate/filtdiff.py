"""filtdiff: identity check of tralala_pack VCFs between tags A and B over cells: rows whose GT/REPCN differ, and FILTER
transitions (A -> B) counted. Aggregate only. A sweep with one tag only, or an empty calls file, stops it (exit 2).   python3 -I filtdiff.py A B CELL..."""
import collections
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from _common import die, done, ident, pair  # noqa: E402

if len(sys.argv) < 4:
    die(__doc__)
a, b, cells = sys.argv[1], sys.argv[2], sys.argv[3:]
print(ident(__file__))
seen = 0
def recs(v):
    out = {}
    with open(v) as fh:
        for ln in fh:
            if ln[0] == "#": continue
            f = ln.rstrip("\n").split("\t"); info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            out[info.get("TRID", f[2])] = (fmt.get("GT"), fmt.get("REPCN"), f[6])
    return out
for cell in cells:
    n = 0; gt = 0; tr = collections.Counter()
    for sw in glob.glob(f"{cell}/runs/*/*/sweep-*"):
        p = pair(sw, a, b, "calls.vcf", __file__)
        if p is None: continue
        seen += 1; ra, rb = recs(p[0]), recs(p[1])
        if not ra or not rb:
            die(f"filtdiff.py: 0 call records in {sw}")
        if ra.keys() != rb.keys():
            die(f"filtdiff.py: locus mismatch in {sw}: only_in_{a}={len(ra.keys() - rb.keys())} only_in_{b}={len(rb.keys() - ra.keys())}")
        for k in ra.keys():
            n += 1
            if ra[k][:2] != rb[k][:2]: gt += 1
            if ra[k][2] != rb[k][2]: tr[(ra[k][2], rb[k][2])] += 1
    print(cell.rstrip("/").split("/")[-1], "rows", n, "GT/REPCN changed", gt, "FILTER transitions", dict(tr.most_common(8)))
done(cells, seen, __file__)
