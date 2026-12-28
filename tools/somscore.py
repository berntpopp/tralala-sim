"""somscore: per sweep and simulated locus, the truth (REPCN, motif counts MC) next to each caller tag's tralala_pack
call (repcn, repci, str_zyg, str_flags; columns by header name). The loci are the truth.vcf records with a TRID; a tag
with no calls.tsv prints MISSING, a locus absent from it prints NOCALL. Sealed sets (heldout) are refused.
    python3 -I tools/somscore.py CELLDIR TAG..."""
import csv
import glob
import sys
from pathlib import Path

KEYS = ("repcn", "repci", "str_zyg", "str_flags")


def truth(vcf):
    """-> {TRID: (REPCN, MC)} from the first sample's FORMAT."""
    out = {}
    with open(vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            if "TRID" in info:
                fmt = dict(zip(f[8].split(":"), f[9].split(":")))
                out[info["TRID"]] = (fmt.get("REPCN", "."), fmt.get("MC", "."))
    return out


def calls(sweep, tag):
    f = sorted(glob.glob(f"{sweep}/bench/*.{tag}.tralala_pack/calls.tsv"))
    if not f:
        return None
    with open(f[0]) as h:
        return {r["locus"]: " ".join(r[k] for k in KEYS) for r in csv.DictReader(h, delimiter="\t")}


def main(cell, tags):
    if any("_ho" in p or "heldout" in p for p in Path(cell).resolve().parts):
        sys.exit("somscore: sealed set, per-row truth is not printed")
    for sw in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*")):
        name = "/".join(Path(sw).parts[-2:])
        got = {t: calls(sw, t) for t in tags}
        for locus, (cn, mc) in sorted(truth(f"{sw}/truth.vcf").items()):
            cols = [f"{t}: " + ("MISSING" if c is None else c.get(locus, "NOCALL")) for t, c in got.items()]
            print(" | ".join([f"{name} {locus} T={cn} MC={mc}", *cols]))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
