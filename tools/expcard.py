#!/usr/bin/env python3
"""expcard: expansion-only scorecard of tralala_caller TAG against ExpansionHunter, per set and per motif class.

    python3 -I tools/expcard.py TAG SET...

An expanded row has the truth long allele in a pathogenic or premutation band of its pack, or longer than 150 bp.
Per caller: band right / missed pathogenic / false pathogenic; the long allele's median |err|/truth and median signed
err/truth (undersizing < 0), within 10 %, CI contains truth (tralala: the VCF REPCI; EH: ci_contains); PASS right and
wrong (exact) for tralala (the EH score TSV has no FILTER). Bands and the al_units offset follow status.py; EH splits a
compound locus into per-motif sub-loci (HD_HTT_cag, ...) and is matched to the sub-locus holding the largest truth
allele (the counted segment). A set without EH calls (e.g. gcab) reports tralala only. Motif class comes from the
counted repeat (the first repeat segment's chain end state): GC-polyAla/GCN, CAG/CTG, AT-rich (GAA, ATTCT, AAGGG,
FAME pentamers), other. Rows of catalogue-skipped loci and benign allele classes are set apart and counted, as
status.py does. A sealed set prints pooled lines only, and then so does TOTAL.
"""
import collections
import csv
import json
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from flagaudit import sealed  # noqa: E402
from status import band, contains, ints, vcf_ci  # noqa: E402

AT_RICH = {"GAA", "TTC", "ATTCT", "AGAAT", "AAGGG", "CCCTT", "AAAAG", "TTTCA", "TTTTA", "TAAAA", "AAAAT", "TGGAA", "TTTAT"}
KEYS = ("right", "missed", "false", "w10", "ci", "pass_right", "pass_wrong")


def motif_class(motif):
    m = motif.upper()
    if len(m) == 3 and (m.startswith("GC") or m in {"GGC", "CGC", "AGC", "TGC"}):
        return "GC-polyAla/GCN"
    if m in ("CAG", "CTG"):
        return "CAG/CTG"
    return "AT-rich" if m in AT_RICH else "other"


def primary(pack):
    """The counted repeat's motif: the end state of the first repeat segment's chain (units maps are alphabetical and
    hold interruption units, e.g. ATN1 {CAA, CAG})."""
    for s in pack.get("segments") or []:
        ends = ((s.get("chain") or {}).get("end_states") or []) if s.get("kind") == "repeat" else []
        if ends:
            return ends[0]
    return ""


def packs(cfg, cache={}):  # noqa: B006 - a per-process memo of config -> {locus: (bands, primary motif)}
    if cfg not in cache:
        out = {}
        for p in re.findall(r'(?m)^pack\s*=\s*"([^"]+)"', Path(cfg).read_text()):
            d = json.loads(Path(p).read_text())
            out[d["id"]] = ((d.get("ranges") or {}).get("bands") or [], primary(d))
        cache[cfg] = out
    return cache[cfg]


def skipped(run):
    sk = Path(run) / "catalogs" / "skipped.tsv"
    return {ln.split("\t")[0] for ln in sk.read_text().splitlines()} if sk.is_file() else set()


def benign_runs(s, f, pk):
    """Runs whose stratum is a benign allele class of their pack (status.py: judged by label, not scored here)."""
    st = s / "strata.tsv"
    if not st.is_file():
        return set()
    labels = {c["id"] for p in re.findall(r'(?m)^pack\s*=\s*"([^"]+)"', (s / "configs" / f.parent.parent.name / f"{f.parent.name}.toml").read_text())
              for c in json.loads(Path(p).read_text()).get("allele_classes") or [] if c.get("label") == "benign"}
    return {f"{r['sweep_dir']}/sweep-{int(r['index']):04d}" for r in csv.DictReader(st.read_text().splitlines(), delimiter="\t")
            if r["stratum"].startswith("class:") and r["stratum"][6:] in labels}


def eh_rows(cfgdir):
    f = cfgdir / "calls.expansionhunter.tsv"
    if not f.is_file():
        return None
    eh = collections.defaultdict(list)
    for x in csv.DictReader(f.read_text().splitlines(), delimiter="\t"):
        eh[x["run"]].append(x)
    return eh


def eh_row(eh, run, loc):
    rows = [x for x in eh[run] if x["locus"] == loc] or [x for x in eh[run] if x["locus"].startswith(loc + "_")]
    rows = [x for x in rows if x["truth_repcn"] not in (".", "")]
    return max(rows, key=lambda x: max(ints(x["truth_repcn"])), default=None)


def record(caller, row, r, tr, bs, tag):
    ca = None
    if row is not None:
        try:
            ca = ints(row["eh_repcn"])
            if caller == "tralala":  # al_units -> pack units by the truth offset, as status.py
                ca = [x - (a - t) for x, a, t in zip(sorted(ca), sorted(ints(r["al_units"])), sorted(tr), strict=True)]
        except ValueError:
            ca = None
    tb, cb = band(bs, max(tr)), band(bs, max(ca)) if ca else "no_call"
    rt = ints(row["truth_repcn"]) if caller == "EH" and row is not None else tr  # EH sub-locus truth, same pack units
    err = (max(ca) - max(rt)) / max(rt) if ca else None
    if caller == "tralala":
        ci = ca is not None and contains(vcf_ci(r["run"], tag, r["locus"]), max(ints(r["al_units"])))
    else:
        ci = row is not None and row.get("ci_contains") == "1"
    p = caller == "tralala" and row.get("filter") == "PASS"
    return {"right": cb == tb, "missed": tb == "pathogenic" and cb != "pathogenic",
            "false": tb != "pathogenic" and cb == "pathogenic", "err": err,
            "w10": row is not None and row.get("within10pct") == "1", "ci": ci,
            "pass_right": p and row.get("exact") == "1", "pass_wrong": p and row.get("exact") != "1"}


def line(k, recs):
    errs = [x["err"] for x in recs if x["err"] is not None]
    g = {key: sum(bool(x[key]) for x in recs) for key in KEYS}
    med = f"{statistics.median(abs(e) for e in errs):.2f} signed {statistics.median(errs):+.2f}" if errs else "NA"
    pas = f"PASS right {g['pass_right']} wrong {g['pass_wrong']}" if k[1] == "tralala" else "PASS n/a"
    return (f"  {k[0]:15s} {k[1]:7s} n {len(recs):4d} band {g['right']:4d} missed {g['missed']:3d} false {g['false']:3d}"
            f" | med|err| {med} w10 {g['w10']:4d} ci {g['ci']:4d} w10|ci {sum(bool(x['w10'] or x['ci']) for x in recs):4d}"
            f" | {pas}")


def main(tag, sets):
    tot, any_sealed, apart = collections.defaultdict(list), False, collections.Counter()
    for s in map(Path, sets):
        shut, per = sealed(s), collections.defaultdict(list)
        any_sealed |= shut
        files = sorted(s.glob(f"runs/reseq2/*/calls.tralala_caller.{tag}.tsv"))
        if not files:
            raise SystemExit(f"expcard: no calls.tralala_caller.{tag}.tsv under {s}/runs/reseq2/*")
        for f in files:
            pk = packs(s / "configs" / f.parent.parent.name / f"{f.parent.name}.toml")
            eh, benign = eh_rows(f.parent), benign_runs(s, f, pk)
            for r in csv.DictReader(f.read_text().splitlines(), delimiter="\t"):
                if r["truth_repcn"] in (".", "") or r["locus"] not in pk or not pk[r["locus"]][0]:
                    continue
                if r["locus"] in skipped(r["run"]) or r["run"].rstrip("/") in benign:  # set apart, as status.py
                    apart["catalogue-skipped" if r["locus"] in skipped(r["run"]) else "benign-class"] += 1
                    continue
                bs, motif = pk[r["locus"]]
                tr = ints(r["truth_repcn"])
                tbp = max(ints(r["truth_al_bp"])) if r["truth_al_bp"] not in (".", "") else 0
                if not (band(bs, max(tr)) in ("pathogenic", "premutation") or tbp > 150):
                    continue
                arms = [("tralala", r)] + ([("EH", eh_row(eh, r["run"], r["locus"]))] if eh is not None else [])
                for caller, row in arms:
                    rec = record(caller, row, r, tr, bs, tag)
                    for k in (("ALL", caller), (motif_class(motif), caller)):
                        per[k].append(rec)
                        tot[k].append(rec)
        print(f"## {s}" + (" (sealed: pooled only)" if shut else ""))
        for k in sorted(per, key=lambda k: (k[0] != "ALL", k)):
            if not shut or k[0] == "ALL":
                print(line(k, per[k]))
    print("## TOTAL" + (" (a sealed set is pooled in: ALL lines only)" if any_sealed else ""))
    for k in sorted(tot, key=lambda k: (k[0] != "ALL", k)):
        if not any_sealed or k[0] == "ALL":
            print(line(k, tot[k]))
    if apart:
        print("rows set apart (not scored): " + ", ".join(f"{k} {v}" for k, v in sorted(apart.items())))


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2:])
