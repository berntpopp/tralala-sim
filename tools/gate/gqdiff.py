"""gqdiff: GQ moves of tralala_pack calls between tags A and B over cells (rows with GT/REPCN unchanged): rows with
GQ changed, |dGQ| >= 20, the largest drop, and PASS rows whose GQ falls below 15. Aggregate only. A sweep with one tag only, or an empty calls file, stops it (exit 2).
    python3 -I gqdiff.py A B CELL..."""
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
        try: gq = int(float(fmt.get("GQ", ".")))
        except ValueError: gq = None
        out[info.get("TRID", f[2])] = (fmt.get("GT"), fmt.get("REPCN"), f[6], gq)
    return out
for cell in cells:
    n = gtc = ch = big = pass15 = 0; drops = []
    for sw in glob.glob(f"{cell}/runs/*/*/sweep-*"):
        p = pair(sw, a, b, "calls.vcf")
        if p is None: continue
        seen += 1; ra, rb = recs(p[0]), recs(p[1])
        for k in ra.keys() & rb.keys():
            n += 1; x, y = ra[k], rb[k]
            if x[:2] != y[:2]: gtc += 1; continue
            if x[3] is None or y[3] is None or x[3] == y[3]: continue
            ch += 1; d = y[3] - x[3]; big += abs(d) >= 20; drops.append(d)
            pass15 += x[2] == "PASS" and y[2] == "PASS" and x[3] >= 15 > y[3]
    print(cell.rstrip("/").split("/")[-1], "rows", n, "GT/REPCN changed", gtc, "GQ changed", ch, "|dGQ|>=20", big,
          "min dGQ", min(drops, default=0), "max dGQ", max(drops, default=0), "PASS GQ>=15 -> <15", pass15)
done(cells, seen)
