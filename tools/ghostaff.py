"""ghostaff: calls at loci NOT simulated in a sweep (truth = reference) that report STR_ZYG=affected or a pathogenic
band, per cell, tag and locus, split PASS / filtered. Catches whole-pack leaks into unsimulated loci, which
truth-keyed scorers skip. Aggregate counts only; sealed sets are refused.
    python3 -I tools/ghostaff.py TAG[,TAG...] CELLDIR..."""
import collections
import glob
import json
import sys
from pathlib import Path


def count(cell, tags):
    """-> (records at unsimulated loci per tag, Counter{(tag, locus, 'PASS'|'filtered'): affected records})."""
    n, hit = collections.Counter(), collections.Counter()
    for sw in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*")):
        try:
            with open(f"{sw}/truth.json") as fh:
                sim = {h["locus"] for h in json.load(fh)}
        except (OSError, ValueError):
            continue
        for t in tags:
            for vcf in glob.glob(f"{sw}/bench/*.{t}.tralala_pack/calls.vcf"):
                with open(vcf) as fh:
                    for ln in fh:
                        if ln.startswith("#"):
                            continue
                        f = ln.rstrip("\n").split("\t")
                        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                        loc = info.get("TRID", f[2])
                        if loc in sim:
                            continue
                        n[t] += 1
                        if info.get("STR_ZYG") == "affected" or "pathogenic" in info.get("STR_BAND", ""):
                            hit[(t, loc, "PASS" if f[6] == "PASS" else "filtered")] += 1
    return n, hit


def main(tags, cells):
    for cell in cells:
        if any("_ho" in p or "heldout" in p for p in Path(cell).resolve().parts):
            sys.exit("ghostaff: sealed set refused")
        n, hit = count(cell, tags)
        print(Path(cell).name, {t: n[t] for t in tags}, dict(sorted(hit.items())))


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    main(sys.argv[1].split(","), sys.argv[2:])
