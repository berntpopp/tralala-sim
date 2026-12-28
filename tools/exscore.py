#!/usr/bin/env python3
"""exscore: capture-exome cell scorecard (ws-13), per locus, for one caller TAG.

    python3 -I tools/exscore.py CELL TAG --packs DIR [--arm reseq2]

Reads CELL/runs/ARM/*/sweep-*/bench/*.TAG.tralala_pack/calls.vcf (INFO STR_ZYG) against the sweep's truth.vcf
(REPCN, records keyed by TRID as zyg.vcf_records) and truth.json (allele class per copy, zyg.classes_of); a truth locus without a call record is no_call; the expected status is zyg.expected with DIR/<locus>/pack.json.
Controls (expected unaffected) are split by the call into wrong (affected / at_risk / carrier), inconclusive and
no_call; expanded sweeps (expected not unaffected) are FLAGGED, NOCALL or MISSED (called unaffected). Acceptance
(user, 2026-11-19): STR_ZYG != unaffected in <= 2 % of controls per locus; every capture-detectable carrier flagged.
A sweep without calls.vcf is counted as missing. A sealed CELL (flagaudit.sealed) prints counts only, no expanded rows.
"""
import argparse
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
import zyg  # noqa: E402
from flagaudit import sealed  # noqa: E402


def records(path):
    return [ln.split("\t") for ln in path.read_text().splitlines() if ln and not ln.startswith("#")]


def pack(packs, loc):
    f = packs / loc / "pack.json"
    if not f.is_file():
        sys.exit(f"exscore: no pack {f}")
    return json.loads(f.read_text())


def verdict(got):
    return "MISSED" if got == "unaffected" else "NOCALL" if got in ("no_call", "missing") else "FLAGGED"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cell", type=Path)
    ap.add_argument("tag")
    ap.add_argument("--packs", type=Path, required=True)
    ap.add_argument("--arm", default="reseq2")
    a = ap.parse_args()
    ctl, exp, missing = collections.defaultdict(collections.Counter), collections.defaultdict(list), 0
    sweeps = sorted(a.cell.glob(f"runs/{a.arm}/*/sweep-*"))
    if not sweeps:
        sys.exit(f"exscore: no sweeps under {a.cell}/runs/{a.arm}/*/")
    for sw in sweeps:
        vs = sorted(sw.glob(f"bench/*.{a.tag}.tralala_pack/calls.vcf"))
        if not vs:
            missing += 1
            continue
        if len(vs) > 1:
            sys.exit(f"exscore: multiple calls.vcf for tag {a.tag} in {sw}: {', '.join(map(str, vs))}")
        v = vs[0]
        calls = {}
        for f in records(v):
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            calls[info.get("TRID")] = (info.get("STR_ZYG", "no_call"), f[6])
        for loc, (_, fmt) in zyg.vcf_records(sw / "truth.vcf").items():  # keyed by TRID; flank SNP records skipped
            units = [int(x) for x in fmt["REPCN"].split("/")]
            classes = zyg.classes_of(sw / "truth.json", loc, len(units))
            got, filt = calls.get(loc, ("no_call", "."))  # no record in an existing calls.vcf: no call, as zyg.py
            want = zyg.expected(pack(a.packs, loc), units, classes)
            if want == "unaffected":
                ctl[loc][got] += 1
            else:
                exp[loc].append((fmt["REPCN"], want, got, filt))
    shut = sealed(a.cell)
    print(f"# {a.cell.name} {a.tag} (missing calls: {missing})" + (" (sealed: counts only)" if shut else ""))
    print("locus\tcontrols\tnot_unaffected%\tsplit\tby_status")
    for loc in sorted(set(ctl) | set(exp)):
        c = ctl[loc]
        n = sum(c.values())
        d = n or 1  # a locus with expansions only has no controls: 0, not 1
        wrong = c["affected"] + c["at_risk"] + c["carrier"]
        inc = sum(c[x] for x in zyg.ABSTAIN if x != "no_call")  # "indeterminate" from callers before 50bf84f
        print(f"{loc}\t{n}\t{100 * (n - c['unaffected']) / d:.1f}\twrong {100 * wrong / d:.1f}% inconclusive "
              f"{100 * inc / d:.1f}% no_call {100 * c['no_call'] / d:.1f}%\t{dict(c)}")
        if shut:
            k = collections.Counter(verdict(r[2]) for r in exp[loc])
            if exp[loc]:
                print(f"  expanded {len(exp[loc])} FLAGGED {k['FLAGGED']} NOCALL {k['NOCALL']} MISSED {k['MISSED']}")
            continue
        for r in exp[loc]:
            print(f"  expanded {r[0]} truth {r[1]} call {r[2]} {r[3]} {verdict(r[2])}")


if __name__ == "__main__":
    main()
