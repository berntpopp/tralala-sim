#!/usr/bin/env python3
"""Clinical-band (status) accuracy of callers on a diverse-layout set (report only, never a gate).

    python3 -I tools/status.py SET CALLER:TAG ...   # CALLER tralala_caller | expansionhunter | ...; TAG "-" = untagged

Per row, the truth band and the called band of the LONG allele from the pack's ranges.bands (pack units). tralala_caller
calls (al_units) move to pack units by the truth's offset (al_units - truth_repcn, per allele, sorted). Reports per truth
band n / band-correct, missed pathogenic (truth pathogenic, call below) and false pathogenic (truth below, call
pathogenic), and on the expanded strata (EXPANDED) within10pct and ci_contains; reseq2 arm only (runs/reseq2/*). The
caller TSV has no REPCI, so a tralala_caller ci_contains comes from the sweep's VCF (run/bench/*.TAG.tralala_caller/
calls.vcf, long allele, an open upper end contains); other callers use the TSV's ci_contains. A sealed SET
(flagaudit.sealed) prints pooled lines only.
"""
import collections
import csv
import glob
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from flagaudit import sealed  # noqa: E402

EXPANDED = {"exp_in_read", "beyond_2x", "beyond_5x", "very_long", "hom_expanded"}
BANDS = {}  # pack bands per config dir


def bands(set_dir, cfg):
    if cfg not in BANDS:
        t = (Path(set_dir) / "configs" / cfg.parent.name / f"{cfg.name}.toml").read_text()
        p = json.loads(Path(re.search(r'(?m)^pack\s*=\s*"([^"]+)"', t).group(1)).read_text())
        BANDS[cfg] = (p.get("ranges") or {}).get("bands") or []
    return BANDS[cfg]


def band(bs, v):
    for b in bs:
        if v >= b["min"] and (b["max"] is None or v <= b["max"]):
            return "pathogenic" if b["label"].startswith("pathogenic") else b["label"]
    return "outside"


def vcf_ci(run, tag, locus):
    """Long-allele REPCI (lo, hi or None for an open end) from the sweep's VCF; None for a "." interval. A missing VCF
    or not exactly one record for the locus is an error."""
    vs = glob.glob(f"{run}/bench/*.{tag}.tralala_caller/calls.vcf")
    if len(vs) != 1:
        sys.exit(f"status: want one {run}/bench/*.{tag}.tralala_caller/calls.vcf, found {len(vs)}")
    recs = [x for x in (line.split("\t") for line in Path(vs[0]).read_text().splitlines() if not line.startswith("#"))
            if f"TRID={locus};" in x[7] + ";"]
    if len(recs) != 1:
        sys.exit(f"status: want one {locus} record in {vs[0]}, found {len(recs)}")
    x = recs[0]
    ci = dict(zip(x[8].split(":"), x[9].split(":"))).get("REPCI", ".").split("/")[-1].split("-")
    if ci[0] in (".", ""):
        return None
    return int(ci[0]), None if len(ci) < 2 or ci[1] in (".", "") else int(ci[1])


def contains(ci, t):
    return ci is not None and ci[0] <= t and (ci[1] is None or t <= ci[1])


def ints(x):
    return [int(v) for v in x.split("/")]


def report(set_dir, spec):
    S = Path(set_dir)
    strata = {f"{r['sweep_dir']}/sweep-{int(r['index']):04d}": r["stratum"]
              for r in csv.DictReader((S / "strata.tsv").read_text().splitlines(), delimiter="\t")}
    caller, tag = spec.split(":")
    fn = f"calls.{caller}.tsv" if tag == "-" else f"calls.{caller}.{tag}.tsv"
    files = sorted(glob.glob(f"{S}/runs/reseq2/*/{fn}"))  # the reseq2 arm, as in every rung report so far
    if not files:
        sys.exit(f"status: no {fn} under {S}/runs/reseq2/*")
    per, crit = collections.defaultdict(lambda: [0, 0]), collections.Counter()
    exp, shut = collections.defaultdict(lambda: [0, 0, 0]), sealed(S)
    for f in files:
        bs = bands(S, Path(f).parent)
        if not bs:  # a pack without clinical bands has no status to judge
            continue
        for r in csv.DictReader(Path(f).read_text().splitlines(), delimiter="\t"):
            if r["truth_repcn"] in (".", ""):
                continue
            tr = ints(r["truth_repcn"])
            try:
                ca = ints(r["eh_repcn"])
                if caller == "tralala_caller":
                    ca = [c - (a - t) for c, a, t in zip(sorted(ca), sorted(ints(r["al_units"])), sorted(tr), strict=True)]
            except ValueError:
                ca = None  # no call, or a call with a different allele count than truth (bench.tolerant: not ok)
            tb, cb = band(bs, max(tr)), band(bs, max(ca)) if ca else "no_call"
            per[tb][0] += 1
            per[tb][1] += tb == cb
            crit["missed"] += tb == "pathogenic" and cb != "pathogenic"
            crit["false"] += tb != "pathogenic" and cb == "pathogenic"
            crit["truth_path"] += tb == "pathogenic"
            crit["truth_not"] += tb != "pathogenic"
            if r["run"] not in strata:
                sys.exit(f"status: {r['run']} not in {S}/strata.tsv")
            st = strata[r["run"]]
            if st in EXPANDED:
                e = exp["ALL" if shut else st]
                e[0] += 1
                e[1] += r.get("within10pct") == "1"
                if caller == "tralala_caller":
                    e[2] += ca is not None and contains(vcf_ci(r["run"], tag, r["locus"]), max(ints(r["al_units"])))
                else:
                    e[2] += r.get("ci_contains") == "1"
    crit_s = f"missed_path {crit['missed']}/{crit['truth_path']} false_path {crit['false']}/{crit['truth_not']}"
    if shut:
        n, ok, a = sum(v[0] for v in per.values()), sum(v[1] for v in per.values()), exp["ALL"]
        return [f"{spec:26s} pooled status {ok}/{n} = {ok / max(n, 1):.3f} | {crit_s} | expanded within10 {a[1]}/{a[0]} "
                f"ci {a[2]}/{a[0]}"]
    return [f"{spec:26s} " + " ".join(f"{b}:{v[1]}/{v[0]}" for b, v in sorted(per.items())) + f" | {crit_s}",
            " " * 27 + "expanded: " + " ".join(f"{s} w10 {v[1]}/{v[0]} ci {v[2]}/{v[0]}" for s, v in sorted(exp.items()))]


def main(argv=None):
    a = sys.argv[1:] if argv is None else argv
    if len(a) < 2:
        sys.exit(__doc__)
    for spec in a[1:]:
        print("\n".join(report(a[0], spec)))


if __name__ == "__main__":
    main()
