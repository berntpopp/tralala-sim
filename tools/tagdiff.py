"""tagdiff: every tralala_pack calls.tsv row that differs between two caller tags, per cell (all loci, all sweeps).
A row is (repcn, repci, str_zyg, str_flags), keyed by locus, columns found by header name. Counts: rows (loci in A),
changed (differs, or only in A or only in B), missing (sweeps with a tag-A file and no tag-B file). A cell with no
tag-A rows is NO DATA and missing sweeps fail closed with exit code 2, so an empty or incomplete cell is never read as "0 changes". Sealed sets (heldout):
counts only.
    python3 -I tools/tagdiff.py TAG_A TAG_B CELLDIR..."""
import csv
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I drops the script dir
from flagaudit import sealed as is_sealed  # noqa: E402

KEYS = ("repcn", "repci", "str_zyg", "str_flags")
SHOW = 15


def rows(p):
    with open(p) as f:
        return {r["locus"]: tuple(r[k] for k in KEYS) for r in csv.DictReader(f, delimiter="\t")}


def cell(c, a, b):
    sealed = is_sealed(c)
    n = ch = miss = 0
    seen_b = set()
    for pa in sorted(glob.glob(f"{c}/runs/*/*/sweep-*/bench/*.{a}.tralala_pack/calls.tsv")):
        pb = pa.replace(f".{a}.tralala_pack/", f".{b}.tralala_pack/")
        if not Path(pb).exists():
            miss += 1
            continue
        seen_b.add(pb)
        ra, rb = rows(pa), rows(pb)
        n += len(ra)
        sw = pa.split("/runs/")[1].split("/bench")[0]
        for k in sorted(ra.keys() | rb.keys()):
            if ra.get(k) != rb.get(k):
                ch += 1
                if not sealed and ch <= SHOW:
                    print(f"  {sw} {k}: {ra.get(k)} -> {rb.get(k)}")
    for pb in sorted(glob.glob(f"{c}/runs/*/*/sweep-*/bench/*.{b}.tralala_pack/calls.tsv")):
        if pb not in seen_b:
            miss += 1
    name = Path(c).name
    if n == 0:
        print(f"{name}: NO DATA for tag {a} (missing {miss})")
        return False
    print(f"{name}: rows {n}, changed {ch}, missing {miss}")
    return miss == 0


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    A, B, cells = sys.argv[1], sys.argv[2], sys.argv[3:]
    ok = [cell(c, A, B) for c in cells]
    sys.exit(0 if all(ok) else 2)
