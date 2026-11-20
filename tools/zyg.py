#!/usr/bin/env python3
"""STR_ZYG scoring: the caller's clinical status (INFO STR_ZYG, pack mode) against the status the pack's rules give the
simulated genotype.

    python3 -I tools/zyg.py WORK --packs PACKS --tag TAG [--rows FILE]

WORK has the diverse layout (strata.tsv; sweep dirs with truth.vcf and bench/<bam>.<TAG>.tralala_pack/calls.vcf).
Expected status per locus, from truth REPCN and the pack (docs/locus-pack.md, Zygosity and Precedence): each allele is
P (pathogenic, contraction_pathogenic), R (risk, reduced_penetrance, premutation) or other, by its class's bands, else
ranges.bands, else (no bands at all) its class label; a benign class is normal at any length. need(rule) is 1 for monoallelic or a haploid locus, 2 for biallelic.
affected: P alleles >= need(zygosity_rule); at_risk: P + R alleles >= need(risk_zygosity_rule, default
zygosity_rule), a P allele counting toward the risk rule as in the caller's clinical.rs (GLS: one P under a biallelic
disease rule and a monoallelic risk rule is at_risk); carrier: biallelic rule, diploid, and one P, or no P and one R with no allele uncertain (or in no band),
as the caller's clinical.rs zygosity() counts risk alleles; else unaffected. A call of
inconclusive (indeterminate before caller 50bf84f) or no call counts as abstained, not wrong; no calls.vcf at all (caller crash) counts as failed.
Prints per stratum: n, agree, abstain, wrong, failed.
"""
import argparse
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ABSTAIN = ("inconclusive", "indeterminate", "no_call")  # caller STR_ZYG; "indeterminate" before the rename (caller 50bf84f)

P_LABELS = {"pathogenic", "contraction_pathogenic"}
R_LABELS = {"risk", "reduced_penetrance", "premutation"}  # premutation counts as at_risk (tralala #32)


def band(bands, n):
    return next((b["label"] for b in bands if b["min"] <= n and (b["max"] is None or n <= b["max"])), None)


def expected(pack, units, classes):
    """Clinical status of one genotype: units and classes per allele (truth order)."""
    r = pack.get("ranges") or {}
    cls = {c["id"]: c for c in pack.get("allele_classes", [])}

    def label(n, c):  # docs/locus-pack.md Precedence (#86)
        k = cls.get(c, {})
        if k.get("label") == "benign":
            return "normal"
        if k.get("bands") or r.get("bands"):
            return band(k.get("bands") or r["bands"], n)
        return k.get("label") or "normal"  # no bands anywhere: the class label; reference allele normal
    labels = [label(n, c) for n, c in zip(units, classes)]
    n_p = sum(x in P_LABELS for x in labels)
    n_r = sum(x in R_LABELS for x in labels)
    rule = r.get("zygosity_rule", "monoallelic")
    risk_rule = r.get("risk_zygosity_rule", rule)

    def need(x):
        return 1 if x == "monoallelic" or len(units) == 1 else 2
    if n_p >= need(rule):
        return "affected"
    if n_p + n_r >= need(risk_rule):  # P counts toward the risk rule (caller clinical.rs)
        return "at_risk"
    if rule == "biallelic" and len(units) == 2 and (
            n_p == 1 or n_r == 1 and all(x not in (None, "uncertain") for x in labels)):
        return "carrier"
    return "unaffected"


def vcf_records(path):
    out = {}
    for ln in Path(path).read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        key = info.get("TRID") or (f[2] if f[2] != "." else None)  # flank SNP / flank_deletion records: ID "."
        if key:
            out[key] = (info, dict(zip(f[8].split(":"), f[9].split(":"))))
    return out


def classes_of(truth_json, lid, ploidy):
    """Allele class names in copy order from truth.json (a list of haplotype records: locus, copy, class,
    fraction); a somatic copy takes its largest component."""
    best = {}
    for h in json.loads(Path(truth_json).read_text()):
        if h["locus"] == lid and h["fraction"] >= best.get(h["copy"], (-1, ""))[0]:
            best[h["copy"]] = (h["fraction"], h["class"])
    if len(best) != ploidy:
        sys.exit(f"zyg: {truth_json}: {len(best)} copies of {lid}, REPCN has {ploidy}")
    return [best[c][1] for c in sorted(best)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work", type=Path)
    ap.add_argument("--packs", required=True, help="pack dir(s), colon-separated")
    ap.add_argument("--tag", required=True, help="tralala_pack tag, e.g. it4R19")
    ap.add_argument("--rows", type=Path)
    a = ap.parse_args()
    packs = {}
    for d in a.packs.split(":"):
        for f in Path(d).glob("*/pack.json"):
            p = json.loads(f.read_text())
            packs[p["id"]] = p
    rows, table = [], defaultdict(Counter)
    for s in (a.work / "strata.tsv").read_text().splitlines()[1:]:
        sweep_dir, idx, stratum = s.split("\t")[:3]
        d = Path(sweep_dir) / f"sweep-{int(idx):04d}"
        if not d.is_dir() and (Path(sweep_dir) / "truth.vcf").exists():  # a single-run dir (gate4.py) is its own sweep
            d = Path(sweep_dir)
        if not (d / "truth.vcf").exists():
            sys.exit(f"zyg: {d / 'truth.vcf'} missing")
        truth = vcf_records(d / "truth.vcf")
        found = sorted((d / "bench").glob(f"*.{a.tag}.tralala_pack/calls.vcf"))
        calls = {}
        for c in found:
            calls.update(vcf_records(c))
        for lid, (_, fmt) in sorted(truth.items()):
            if lid not in packs:
                sys.exit(f"zyg: no pack {lid} under {a.packs}")
            units = [int(x) for x in fmt["REPCN"].split("/")]
            want = expected(packs[lid], units, classes_of(d / "truth.json", lid, len(units)))
            got = calls.get(lid, ({}, {}))[0].get("STR_ZYG", "no_call")
            verdict = ("failed" if not found else "agree" if got == want  # failed: no calls.vcf (caller crash)
                       else "abstain" if got in ABSTAIN else "wrong")
            table[stratum][verdict] += 1
            rows.append([str(d), lid, stratum, fmt["REPCN"], want, got, verdict])
    print("stratum\tn\tagree\tabstain\twrong\tfailed")
    for st, c in sorted(table.items()):
        print(f"{st}\t{sum(c.values())}\t{c['agree']}\t{c['abstain']}\t{c['wrong']}\t{c['failed']}")
    if a.rows:
        a.rows.write_text("".join("\t".join(r) + "\n" for r in
                                  [["sweep", "locus", "stratum", "truth_repcn", "expected", "called", "verdict"]] + rows))


if __name__ == "__main__":
    main()
