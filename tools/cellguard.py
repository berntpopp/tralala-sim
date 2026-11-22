"""cellguard: fail loudly when a cell cannot be scored. Every sweep with a truth.json must be a complete run
(provenance.json, written last by `tralala simulate`), have reads (BAM or FASTQ) and, per TAG, a non-empty
calls.vcf. Empty sweeps otherwise score as "0 changed" (a silent false 0). Aggregate counts only; exit 1 on any gap.
    python3 -I tools/cellguard.py TAG[,TAG...] CELLDIR..."""
import collections
import glob
import os
import sys
from pathlib import Path


def gaps(cell, tags):
    """-> (sweeps with truth, Counter{problem: n})."""
    n, bad = 0, collections.Counter()
    for sw in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*")):
        if not os.path.isfile(f"{sw}/truth.json"):
            continue
        n += 1
        if not os.path.isfile(f"{sw}/provenance.json"):
            bad["incomplete run (no provenance.json)"] += 1
        if not glob.glob(f"{sw}/reads/*.bam") and not glob.glob(f"{sw}/reads/*.f*q*"):
            bad["no reads"] += 1
        for t in tags:
            v = glob.glob(f"{sw}/bench/*.{t}.tralala_pack/calls.vcf")
            if not v or os.path.getsize(v[0]) == 0:
                bad[f"no calls.vcf for {t}"] += 1
    return n, bad


def main(tags, cells):
    failed = False
    for cell in cells:
        n, bad = gaps(cell, tags)
        if n == 0:
            bad["no sweeps with truth.json"] += 1
        failed |= bool(bad)
        print(f"{Path(cell).name}: sweeps {n}" + (f" GAPS {dict(bad)}" if bad else " ok"))
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1].split(","), sys.argv[2:]))
