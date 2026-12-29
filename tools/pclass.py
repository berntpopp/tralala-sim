"""pclass: ws-28 r4 gate. Per cell: VCF records of NEW identical to BASE after removing PARTIAL_CLASS_* tokens
(must be all), and PARTIAL_CLASS_<class> flag accuracy vs truth.json haplotype classes: recall on loci whose truth
has a non-default class (flag names a truth class), false-flag rate on loci whose truth is all default/hprc, with n
and bootstrap 95 % CIs. Aggregate counts only; sealed sets are refused.
    python3 -I tools/pclass.py BASE NEW CELLDIR..."""
import glob
import json
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I drops the script dir
from flagaudit import sealed  # noqa: E402

DEFAULT = {"default", "hprc"}
TOKEN = re.compile(r"PARTIAL_CLASS_([A-Za-z0-9_]+)")


def _die(msg):
    print(msg, file=sys.stderr)
    sys.exit(2)


def records(vcf):
    """-> {TRID: record line} for a calls.vcf."""
    out = {}
    with open(vcf) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            out[info.get("TRID", f[2])] = ln.rstrip("\n")
    return out


def strip(line):
    """The record with PARTIAL_CLASS_* tokens removed from every comma list in INFO and the sample columns; a list
    left empty becomes '.' (what a record without the flag writes)."""
    def clean(v):
        if not TOKEN.search(v):
            return v
        kept = [x for x in v.split(",") if not TOKEN.fullmatch(x)]
        return ",".join(kept) or "."
    f = line.split("\t")
    # an INFO key whose only value was the token is dropped (a record without the flag omits the key)
    info = ";".join(k + "=" + clean(v) if "=" in kv else kv
                    for kv in f[7].split(";") for k, _, v in [kv.partition("=")]
                    if not ("=" in kv and TOKEN.search(v) and clean(v) == ".")) if len(f) > 7 else None
    if info is not None:
        f[7] = info
    for i in range(9, len(f)):
        f[i] = ":".join(clean(v) for v in f[i].split(":"))
    return "\t".join(f)


def ci(hits, n, rng):
    """Bootstrap 95 % CI of a proportion hits/n."""
    if n == 0:
        return (0.0, 0.0)
    xs = [1] * hits + [0] * (n - hits)
    b = sorted(sum(rng.choices(xs, k=n)) / n for _ in range(2000))
    return (b[50], b[1949])


def main(base, new, cells):
    rng = random.Random(1)
    failed = False
    for cell in cells:
        if sealed(cell):
            _die("pclass: sealed set refused")
        same = diff = 0
        nondef = nondef_hit = dflt = dflt_flag = 0
        for sw in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*")):
            a = sorted(glob.glob(f"{sw}/bench/*.{base}.tralala_pack/calls.vcf"))
            b = sorted(glob.glob(f"{sw}/bench/*.{new}.tralala_pack/calls.vcf"))
            if not a and not b:
                continue
            if not a or not b:
                _die(f"pclass: missing tag {base if not a else new} in {sw}")
            if not Path(f"{sw}/truth.json").is_file():
                _die(f"pclass: missing truth.json in {sw}")
            ra, rb = records(a[0]), records(b[0])
            if ra.keys() != rb.keys():
                _die(f"pclass: locus mismatch in {sw}")
            classes = {}
            with open(f"{sw}/truth.json") as tfh:
                for h in json.load(tfh):
                    if ".stutter_" not in h["haplotype"]:
                        classes.setdefault(h["locus"], set()).add(h.get("class", "default"))
            for loc in ra.keys():
                if strip(rb[loc]) == strip(ra[loc]):
                    same += 1
                else:
                    diff += 1
                flags = {f.lower() for f in TOKEN.findall(rb[loc])}  # the caller writes the class upper-case
                truth = {c.lower() for c in classes.get(loc, {"default"})}
                if truth - DEFAULT:
                    nondef += 1
                    nondef_hit += bool(flags & (truth - DEFAULT))
                else:
                    dflt += 1
                    dflt_flag += bool(flags)
        if same + diff == 0:
            _die(f"pclass: 0 compared rows in {cell}")
        if diff > 0:
            failed = True
        print(f"{Path(cell).name}: identical-after-strip {same}, differ {diff} | non-default truth n {nondef} "
              f"flag recall {nondef_hit}/{nondef} CI {ci(nondef_hit, nondef, rng)} | default truth n {dflt} "
              f"false flags {dflt_flag}/{dflt} CI {ci(dflt_flag, dflt, rng)}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        _die(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
