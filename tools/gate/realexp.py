"""Sealed Tier-C real short-read expansion holdout gate (#64): aggregate-only clinical status, bounds & Wilson CIs.
    python3 -I tools/gate/realexp.py TRUTH.tsv --unlock-tier-c --tag-sha SHA [--min-sensitivity 0.5] [--audit-log PATH]
Exit codes: 0 = PASS (0 wrong-status PASS, >=1 callable positive, sensitivity >= floor), 1 = FAIL, 2 = sealed / invalid."""
import argparse
import collections
import csv
import datetime
import math
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from _common import die, ident, read_calls  # noqa: E402

ZYG = {"unaffected", "carrier", "affected", "at_risk"}
NEG = {"unaffected", "normal"}
LB_FLTS = {"LowerBound", "LOWER_BOUND_SIZE"}
REQ_COLS = {"sample", "locus", "truth_status", "vcf"}
BAND_SEV = {
    "normal": 0, "intermediate": 1, "premutation": 2, "reduced_penetrance": 3,
    "risk": 3, "uncertain": 4, "pathogenic": 5, "contraction_pathogenic": 5,
}
TAG_RE = re.compile(r"^v\d+\.\d+\.\d+(?:[-+][0-9A-Za-z._-]+)?$")
SHA_RE = re.compile(r"^[0-9a-f]{7,40}$")
SRC_VER_RE = re.compile(r"(?:^|[^0-9A-Za-z])(v\d+\.\d+\.\d+(?:[-+][0-9A-Za-z._-]+)?)")


def wilson95(k, n):
    if n <= 0:
        return (0.0, 1.0)
    z2 = 1.959963984540054 ** 2
    p, den = k / n, 1.0 + z2 / n
    mid = (p + z2 / (2.0 * n)) / den
    half = math.sqrt(z2 * (p * (1.0 - p) + z2 / (4.0 * n)) / n) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


def fmt_ci(label, k, n):
    lo, hi = wilson95(k, n)
    return f"{label} {k}/{n} {k / n:.4f} CI95 [{lo:.4f}, {hi:.4f}]"


def opt_float(tok):
    if tok in ("", "."):
        return None
    try:
        return float(tok)
    except ValueError:
        return None


def parse_bounds(s_min, s_max):
    a, b = (s_min or "").strip(), (s_max or "").strip()
    a, b = (None if a in ("", ".") else a), (None if b in ("", ".") else b)
    if a is None and b is None:
        return None
    if a is not None and a.startswith(">"):
        return (float(a[1:]), None, True)
    lo = float(a) if a is not None else None
    hi = None if b in (None, ">", "inf", "+inf") else float(b)
    if lo is not None and hi is not None and lo > hi:
        raise ValueError("min > max")
    return (lo, hi, False)


def git_has_ref(tag, is_tag, repo):
    ref = f"refs/tags/{tag}" if is_tag else f"{tag}^{{commit}}"
    try:
        r = subprocess.run(["git", "-C", str(repo), "rev-parse", "--verify", "--quiet", ref],
                           capture_output=True, text=True)
        return r.returncode == 0
    except OSError:
        return False


def verify_tag_sha(tag, vcf_metas, repo=None):
    is_tag, is_sha = bool(TAG_RE.match(tag)), bool(SHA_RE.match(tag))
    if not (is_tag or is_sha):
        die("realexp.py: invalid --tag-sha format (expected vX.Y.Z[-suffix] or 7-40 hex SHA)")
    if not vcf_metas:
        return
    src_sets = [m["versions"] for m in vcf_metas if m["versions"]]
    if len(src_sets) > 1 and any(s != src_sets[0] for s in src_sets[1:]):
        die("realexp.py: inconsistent VCF ##source= provenance across inputs")
    if is_tag and src_sets and tag not in src_sets[0]:
        die("realexp.py: --tag-sha does not match VCF ##source= provenance")
    sha_sets = [m["shas"] for m in vcf_metas if m["shas"]]
    if is_sha and sha_sets and not all(any(s.startswith(tag) or tag.startswith(s) for s in ss) for ss in sha_sets):
        die("realexp.py: --tag-sha does not match VCF git provenance")
    if is_tag:
        vcf_ok = all(tag in m["versions"] or tag in m["tags"] for m in vcf_metas)
    else:
        vcf_ok = all(any(s.startswith(tag) or tag.startswith(s) for s in m["shas"]) for m in vcf_metas)
    git_dir = repo if repo is not None else Path(__file__).resolve().parent
    if not (vcf_ok or git_has_ref(tag, is_tag, git_dir)):
        die("realexp.py: --tag-sha not verified against git tag/commit or VCF provenance header")


def parse_vcf(path):
    recs, meta = {}, {"versions": set(), "shas": set(), "tags": set()}
    for ln in read_calls(path, __file__).splitlines():
        if not ln:
            continue
        if ln[0] == "#":
            if ln.startswith("##source="):
                val = ln.split("=", 1)[1].strip()
                meta["versions"].update(SRC_VER_RE.findall(val))
                for tok in re.split(r"[^0-9A-Za-z]+", val):
                    if SHA_RE.match(tok):
                        meta["shas"].add(tok)
            elif ln.startswith(("##tralala_sha=", "##tralala_git=")):
                val = ln.split("=", 1)[1].strip()
                if SHA_RE.match(val):
                    meta["shas"].add(val)
            elif ln.startswith("##tralala_tag="):
                val = ln.split("=", 1)[1].strip()
                if val:
                    meta["tags"].add(val)
            continue
        f = ln.split("\t")
        if len(f) < 10:
            die(f"realexp.py: malformed VCF record in {path}")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        key = info.get("TRID") or (f[2] if f[2] != "." else f"{f[0]}:{f[1]}")
        vals = [v for v in (opt_float(x) for x in fmt.get("REPCN", ".").split("/")) if v is not None]
        ci_tok = fmt.get("REPCI", ".").split("/")[-1]
        ci_lo, ci_hi = (map(opt_float, ci_tok.split("-", 1)) if "-" in ci_tok else (None, None))
        bands = [x.strip().lower() for x in (fmt.get("STR_BAND") or info.get("STR_BAND", "")).split(",") if x.strip() not in ("", ".")]
        worst_band = max(bands, key=lambda b: BAND_SEV.get(b, 4)) if bands else None
        fl_src = ",".join(filter(None, (info.get("STR_FLAGS", ""), fmt.get("STR_FLAGS", ""))))
        flags = set(f[6].split(";")) | {x.strip() for x in fl_src.split(",") if x.strip() not in ("", ".")}
        zyg = (fmt.get("STR_ZYG") or info.get("STR_ZYG", "")).strip().lower()
        recs[key] = (flags, f[6] == "PASS", max(vals) if vals else None, ci_lo, ci_hi,
                     None if zyg in ("", ".") else zyg, worst_band)
    if not recs:
        die(f"realexp.py: 0 call records in {path}")
    return recs, meta


def score_row(rec, ts, bounds):
    if rec is None or (rec[2] is None and rec[5] is None and rec[6] is None):
        cs = "no_call"
    elif ts in ZYG:
        cs = rec[5] or "no_call"
    else:
        got = rec[6] or "no_call"
        cs = "pathogenic" if ts == "pathogenic" and got.startswith("pathogenic") else got
    in_b = False
    if bounds is not None and rec is not None and rec[2] is not None:
        lo, hi, gt = bounds
        cn, ci_lo, ci_hi, lo_v = rec[2], rec[3], rec[4], (-math.inf if lo is None else lo)
        if hi is None:
            above = (lambda x: x > lo_v) if gt else (lambda x: x >= lo_v)
            in_b = above(cn) or (ci_lo is not None and (ci_hi is None or above(ci_hi)))
        else:
            in_b = (lo_v <= cn <= hi) or (ci_lo is not None and ci_lo <= hi and (ci_hi is None or ci_hi >= lo_v))
    return cs, in_b


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("truth", type=Path)
    ap.add_argument("--unlock-tier-c", action="store_true")
    ap.add_argument("--tag-sha", default="")
    ap.add_argument("--min-sensitivity", type=float, default=0.5)
    ap.add_argument("--repo", type=Path, default=None)
    ap.add_argument("--audit-log", type=Path, default=None)
    args = ap.parse_args(argv)
    if not (args.unlock_tier_c or os.environ.get("UNLOCK_TIER_C_RELEASE_SCORE") == "1"):
        die("realexp.py: Tier-C holdout is sealed; pass --unlock-tier-c or set UNLOCK_TIER_C_RELEASE_SCORE=1")
    tag = args.tag_sha.strip()
    if not tag:
        die("realexp.py: --tag-sha is required for Tier-C holdout audit provenance")
    if not (0.0 < args.min_sensitivity <= 1.0):
        die("realexp.py: --min-sensitivity must be in (0.0, 1.0]")
    verify_tag_sha(tag, [], args.repo)
    if not args.truth.is_file():
        die(f"realexp.py: missing truth table {args.truth}")
    with args.truth.open(newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if not rd.fieldnames or not REQ_COLS.issubset(rd.fieldnames):
            die(f"realexp.py: truth TSV missing required columns {sorted(REQ_COLS)}")
        rows = list(rd)
    if not rows:
        die(f"realexp.py: 0 rows in truth table {args.truth}")
    vcfs, metas, c = {}, [], collections.Counter()
    for row in rows:
        vp = Path(row["vcf"].strip())
        if vp not in vcfs:
            recs, meta = parse_vcf(vp)
            vcfs[vp] = recs
            metas.append(meta)
    verify_tag_sha(tag, metas, args.repo)
    for row in rows:
        ts = row["truth_status"].strip().lower()
        if not ts:
            die("realexp.py: empty truth_status in truth table")
        try:
            bounds = parse_bounds(row.get("truth_min"), row.get("truth_max"))
        except ValueError:
            die("realexp.py: invalid numeric bound in truth table")
        rec = vcfs[Path(row["vcf"].strip())].get(row["locus"].strip())
        if rec is None:
            die("realexp.py: truth locus missing from calls VCF")
        cs, in_b = score_row(rec, ts, bounds)
        ok = cs == ts
        grp = "neg" if ts in NEG else "pos"
        c["n"] += 1
        c["nocall"] += cs == "no_call"
        c["ok"] += ok
        c[f"{grp}_n"] += 1
        c[f"{grp}_ok"] += ok
        c["pos_pass"] += bool(grp == "pos" and rec[1] and cs != "no_call")
        c["wrong_pass"] += bool(rec[1] and not ok)
        if bounds is not None:
            c["b_n"] += 1
            c["b_ok"] += in_b
        if rec[0] & LB_FLTS:
            c["lb_n"] += 1
            lbv = rec[3] if rec[3] is not None else rec[2]
            c["lb_ok" if (lbv is not None and (bounds is None or bounds[1] is None or lbv <= bounds[1])) else "lb_bad"] += 1
        for col, pref in (("eh_status", "eh"), ("trgt_status", "trgt")):
            v = (row.get(col) or "").strip().lower()
            if v not in ("", "."):
                c[f"{pref}_n"] += 1
                c[f"{pref}_ok"] += v == ts
    reasons = []
    if c["wrong_pass"]:
        reasons.append("wrong_pass")
    if c["pos_pass"] == 0:
        reasons.append("zero_callable_positives")
    if c["pos_n"] == 0 or (c["pos_ok"] / c["pos_n"]) < args.min_sensitivity:
        reasons.append("sensitivity_below_floor")
    verdict, rc = ("FAIL", 1) if reasons else ("PASS", 0)
    print(ident(__file__))
    print(
        f"#### realexp tag={tag} rows={c['n']} nocall={c['nocall']} "
        f"wrong_pass={c['wrong_pass']} callable_pos={c['pos_pass']} min_sens={args.min_sensitivity:.2f}"
    )
    print(fmt_ci("status", c["ok"], c["n"]))
    for lbl, p in (("sensitivity", "pos"), ("specificity", "neg"), ("bounds", "b")):
        if c[f"{p}_n"]:
            print(fmt_ci(lbl, c[f"{p}_ok"], c[f"{p}_n"]))
    print(f"lowerbound total={c['lb_n']} consistent={c['lb_ok']} overshoot={c['lb_bad']}")
    for lbl, p in (("compare_eh", "eh"), ("compare_trgt", "trgt")):
        if c[f"{p}_n"]:
            print(fmt_ci(lbl, c[f"{p}_ok"], c[f"{p}_n"]))
    if reasons:
        print(f"fail_reasons {','.join(reasons)}")
    print(f"REALEXP {verdict}")
    audit = args.audit_log or (args.truth.parent / "holdout_audit.log")
    audit.parent.mkdir(parents=True, exist_ok=True)
    utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    with audit.open("a") as afh:
        afh.write(
            f"{utc}\ttag={tag}\trows={c['n']}\tcallable_pos={c['pos_pass']}\t"
            f"status_ok={c['ok']}\twrong_pass={c['wrong_pass']}\trc={rc}\tREALEXP {verdict}\n"
        )
    sys.exit(rc)


if __name__ == "__main__":
    main()
