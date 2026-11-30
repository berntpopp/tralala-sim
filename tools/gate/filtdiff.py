"""filtdiff: identity check of tralala_pack VCFs between tags A and B over cells: rows whose GT/REPCN differ, and FILTER
transitions (A -> B) counted. Aggregate only. A sweep with one tag only, or an empty calls file, stops it (exit 2).   python3 -I filtdiff.py A B CELL..."""
import collections
import glob
import hashlib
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


if len(sys.argv) < 4:
    sys.exit(__doc__)
a, b, cells = sys.argv[1], sys.argv[2], sys.argv[3:]
print(ident())
seen = 0
def recs(v):
    out = {}
    for ln in open(v):
        if ln[0] == "#": continue
        f = ln.rstrip("\n").split("\t"); info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        out[info.get("TRID", f[2])] = (fmt.get("GT"), fmt.get("REPCN"), f[6])
    return out
for cell in cells:
    n = 0; gt = 0; tr = collections.Counter()
    for sw in glob.glob(f"{cell}/runs/*/*/sweep-*"):
        p = pair(sw, a, b, "calls.vcf")
        if p is None: continue
        seen += 1; ra, rb = recs(p[0]), recs(p[1])
        for k in ra.keys() & rb.keys():
            n += 1
            if ra[k][:2] != rb[k][:2]: gt += 1
            if ra[k][2] != rb[k][2]: tr[(ra[k][2], rb[k][2])] += 1
    print(cell.rstrip("/").split("/")[-1], "rows", n, "GT/REPCN changed", gt, "FILTER transitions", dict(tr.most_common(8)))
done(cells, seen)
