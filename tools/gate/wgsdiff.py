"""wgsdiff: fail-closed VCF identity check between BASE and CAND calls on real or synthetic WGS.
Compares GT, REPCN, FILTER, GQ and locus membership (only_in_BASE / only_in_CAND). Aggregate output only.
Exit codes: 0 = identical, 1 = changed (any field or membership diff), 2 = invalid/missing/empty VCF.
    python3 -I tools/gate/wgsdiff.py BASE.vcf CAND.vcf"""
import collections
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from _common import die, ident, read_calls  # noqa: E402


def parse(vcf):
    out = {}
    for ln in read_calls(vcf, __file__).splitlines():
        if not ln or ln[0] == "#":
            continue
        f = ln.split("\t")
        if len(f) < 10:
            die(f"wgsdiff.py: malformed VCF record in {vcf}")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        key = info.get("TRID") or (f[2] if f[2] != "." else f"{f[0]}:{f[1]}")
        try:
            gq = int(float(fmt.get("GQ", ".")))
        except ValueError:
            gq = None
        out[key] = (fmt.get("GT"), fmt.get("REPCN"), f[6], gq)
    if not out:
        die(f"wgsdiff.py: 0 call records in {vcf}")
    return out


def main(base, cand):
    ra, rb = parse(Path(base)), parse(Path(cand))
    only_a = len(ra.keys() - rb.keys())
    only_b = len(rb.keys() - ra.keys())
    shared = ra.keys() & rb.keys()
    gt_ch = flt_ch = gq_ch = max_dgq = 0
    tr = collections.Counter()
    for k in shared:
        xa, xb = ra[k], rb[k]
        if xa[:2] != xb[:2]:
            gt_ch += 1
        if xa[2] != xb[2]:
            flt_ch += 1
            tr[(xa[2], xb[2])] += 1
        if xa[3] != xb[3]:
            gq_ch += 1
            if xa[3] is not None and xb[3] is not None:
                max_dgq = max(max_dgq, abs(xb[3] - xa[3]))
    changed = any((only_a, only_b, gt_ch, flt_ch, gq_ch))
    print(ident(__file__))
    print(f"rows {len(shared)} only_in_BASE {only_a} only_in_CAND {only_b} "
          f"gt_repcn_changed {gt_ch} filter_changed {flt_ch} gq_changed {gq_ch} "
          f"max_abs_dgq {max_dgq} FILTER_transitions {dict(tr.most_common(8))}")
    print("WGSDIFF", "CHANGED" if changed else "IDENTICAL")
    sys.exit(1 if changed else 0)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        die(__doc__)
    main(sys.argv[1], sys.argv[2])
