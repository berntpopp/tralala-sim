"""Sealed Tier-C trio Mendelian concordance gate (A7): aggregate-only overlapping-CI MIE, sex/PAR, 3-platform de novo & GQ bins.
    python3 -I tools/gate/triomie.py --proband P.vcf --mother M.vcf --father F.vcf --unlock-tier-c --tag-sha SHA
Exit codes: 0 = PASS, 1 = FAIL (0 evaluated or discordant PASS MIE rate > max), 2 = sealed / invalid."""
import argparse
import collections
import datetime
import math
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from _common import die, ident, read_calls  # noqa: E402

UNRES_FLTS = {"LowerBound", "LOWER_BOUND_SIZE", "BIALLELIC_RIDGE", "SumRidge"}
TAG_RE = re.compile(r"^v\d+\.\d+\.\d+(?:[-+][0-9A-Za-z._-]+)?$")
SHA_RE = re.compile(r"^[0-9a-f]{7,40}$")
SRC_VER_RE = re.compile(r"(?:^|[^0-9A-Za-z])(v\d+\.\d+\.\d+(?:[-+][0-9A-Za-z._-]+)?)")
CONTIG_RE = re.compile(r"##contig=<[^>]*ID=([^,>]+)[^>]*length=(\d+)")
SEX_RE = re.compile(r"##tralala_sex=<[^>]*Value=([^,>]+)(?:[^>]*Source=([^,>]+))?")
GQ_BINS = ((0, 19, "0-19"), (20, 29, "20-29"), (30, 39, "30-39"), (40, 59, "40-59"), (60, None, "60+"))
# 0-based half-open PAR1/PAR2 matching tralala-core/src/catalog/ploidy.rs (GRCh37, GRCh38, CHM13v2.0).
PAR_BY_BUILD = {
    "grch37": {"X": ((60_000, 2_699_520), (154_931_043, 155_260_560)), "Y": ((10_000, 2_649_520), (59_034_049, 59_363_566))},
    "grch38": {"X": ((10_000, 2_781_479), (155_701_382, 156_030_895)), "Y": ((10_000, 2_781_479), (56_887_902, 57_217_415))},
    "chm13": {"X": ((0, 2_394_410), (153_925_834, 154_259_566)), "Y": ((0, 2_458_320), (62_122_809, 62_460_029))},
}
PAR_BY_LEN = {
    ("X", 155_270_560): PAR_BY_BUILD["grch37"]["X"], ("Y", 59_373_566): PAR_BY_BUILD["grch37"]["Y"],
    ("X", 156_040_895): PAR_BY_BUILD["grch38"]["X"], ("Y", 57_227_415): PAR_BY_BUILD["grch38"]["Y"],
    ("X", 154_259_566): PAR_BY_BUILD["chm13"]["X"], ("Y", 62_460_029): PAR_BY_BUILD["chm13"]["Y"],
}


def wilson95(k, n):
    if n <= 0:
        return (0.0, 1.0)
    z2 = 1.959963984540054 ** 2
    p, den = k / n, 1.0 + z2 / n
    mid = (p + z2 / (2.0 * n)) / den
    half = math.sqrt(z2 * (p * (1.0 - p) + z2 / (4.0 * n)) / n) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


def opt_float(tok):
    if tok in ("", "."):
        return None
    try:
        return float(tok)
    except ValueError:
        return None


def git_has_ref(tag, is_tag, repo):
    ref = f"refs/tags/{tag}" if is_tag else f"{tag}^{{commit}}"
    try:
        return subprocess.run(["git", "-C", str(repo), "rev-parse", "--verify", "--quiet", ref],
                              capture_output=True, text=True).returncode == 0
    except OSError:
        return False


def verify_tag_sha(tag, metas, repo=None):
    is_tag, is_sha = bool(TAG_RE.match(tag)), bool(SHA_RE.match(tag))
    if not (is_tag or is_sha):
        die("triomie.py: invalid --tag-sha format (expected vX.Y.Z[-suffix] or 7-40 hex SHA)")
    if not metas:
        return
    src_sets = [m["versions"] for m in metas if m["versions"]]
    if len(src_sets) > 1 and any(s != src_sets[0] for s in src_sets[1:]):
        die("triomie.py: inconsistent VCF ##source= provenance across trio inputs")
    if is_tag and src_sets and tag not in src_sets[0]:
        die("triomie.py: --tag-sha does not match VCF ##source= provenance")
    sha_sets = [m["shas"] for m in metas if m["shas"]]
    if is_sha and sha_sets and not all(any(s.startswith(tag) or tag.startswith(s) for s in ss) for ss in sha_sets):
        die("triomie.py: --tag-sha does not match VCF git provenance")
    vcf_ok = (all(tag in m["versions"] or tag in m["tags"] for m in metas) if is_tag
              else all(any(s.startswith(tag) or tag.startswith(s) for s in m["shas"]) for m in metas))
    git_dir = repo if repo is not None else Path(__file__).resolve().parent
    if not (vcf_ok or git_has_ref(tag, is_tag, git_dir)):
        die("triomie.py: --tag-sha not verified against git tag/commit or VCF provenance header")


def parse_cis(fmt):
    raw_ci, raw_cn = fmt.get("REPCI", "."), fmt.get("REPCN", ".")
    cis, open_hi = [], False
    if raw_ci not in ("", "."):
        for tok in re.split(r"[/|]", raw_ci):
            if "-" not in tok:
                continue
            lo_s, hi_s = tok.split("-", 1)
            lo, hi = opt_float(lo_s), opt_float(hi_s)
            if lo is None:
                continue
            if hi is None and hi_s.strip() in ("", ".", "inf", "+inf"):
                open_hi = True
            cis.append((lo, hi))
    if not cis and raw_cn not in ("", "."):
        for tok in re.split(r"[/|]", raw_cn):
            v = opt_float(tok)
            if v is not None:
                cis.append((v, v))
    return cis, open_hi


def parse_vcf(path):
    recs = {}
    meta = {"versions": set(), "shas": set(), "tags": set(), "contigs": {}, "sex": None, "sex_src": None}
    for ln in read_calls(path, __file__).splitlines():
        if not ln:
            continue
        if ln[0] == "#":
            if ln.startswith("##source="):
                val = ln.split("=", 1)[1].strip()
                meta["versions"].update(SRC_VER_RE.findall(val))
                meta["shas"].update(t for t in re.split(r"[^0-9A-Za-z]+", val) if SHA_RE.match(t))
            elif ln.startswith(("##tralala_sha=", "##tralala_git=")):
                val = ln.split("=", 1)[1].strip()
                if SHA_RE.match(val):
                    meta["shas"].add(val)
            elif ln.startswith("##tralala_tag="):
                val = ln.split("=", 1)[1].strip()
                if val:
                    meta["tags"].add(val)
            elif ln.startswith("##contig="):
                cm = CONTIG_RE.search(ln)
                if cm:
                    meta["contigs"][cm.group(1)] = int(cm.group(2))
            elif ln.startswith("##tralala_sex="):
                sm = SEX_RE.search(ln)
                if sm:
                    meta["sex"], meta["sex_src"] = sm.group(1).strip().upper(), (sm.group(2) or "").strip().lower()
            continue
        f = ln.split("\t")
        if len(f) < 10:
            die("triomie.py: malformed VCF record")
        info_toks = [x.strip() for x in f[7].split(";") if x.strip() not in ("", ".")]
        info = dict(kv.split("=", 1) for kv in info_toks if "=" in kv)
        if "VMUT_TRID" in info or f[2].endswith(":VNTRMUT"):
            continue
        info_flags = {kv for kv in info_toks if "=" not in kv}
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        key = info.get("TRID") or (f[2] if f[2] != "." else f"{f[0]}:{f[1]}")
        try:
            pos = int(f[1])
        except ValueError:
            die("triomie.py: malformed VCF record")
        end = int(info["END"]) if "END" in info and info["END"].isdigit() else pos
        cis, open_hi = parse_cis(fmt)
        gq_f = opt_float(fmt.get("GQ", "."))
        flts = set(f[6].split(";")) | info_flags
        for src in (info.get("STR_FLAGS", ""), fmt.get("STR_FLAGS", "")):
            flts.update(x.strip() for x in src.split(",") if x.strip() not in ("", "."))
        if fmt.get("BIALLELIC_RIDGE", "").strip().lower() in ("1", "true", "yes"):
            flts.add("BIALLELIC_RIDGE")
        recs[key] = {
            "chrom": f[0], "pos": pos, "end": max(end, pos), "is_pass": f[6] == "PASS",
            "cis": cis, "unres": bool(flts & UNRES_FLTS) or open_hi,
            "gq": None if gq_f is None else int(gq_f),
        }
    if not recs:
        die("triomie.py: 0 call records in VCF")
    return recs, meta


def chrom_kind(chrom, pos, end, contigs, build):
    c = chrom[3:] if chrom.startswith("chr") else chrom
    if c in ("M", "MT"):
        return "MT"
    if c in ("X", "Y"):
        contig_len = contigs.get(chrom) or contigs.get(f"chr{c}") or contigs.get(c)
        pars = PAR_BY_LEN.get((c, contig_len), PAR_BY_BUILD[build][c])
        s0, e0 = pos - 1, max(end, pos)
        if any(s <= s0 and e0 <= e for s, e in pars):
            return "PAR"
        return c
    return "AUTO"


def overlaps(a, b):
    return (a[1] is None or b[0] <= a[1]) and (b[1] is None or a[0] <= b[1])


def cis_match(a, b):
    if len(a) == 1 and len(b) == 1:
        return overlaps(a[0], b[0])
    a2 = (a[0], a[0]) if len(a) == 1 else a[:2]
    b2 = (b[0], b[0]) if len(b) == 1 else b[:2]
    return (overlaps(a2[0], b2[0]) and overlaps(a2[1], b2[1])) or (overlaps(a2[0], b2[1]) and overlaps(a2[1], b2[0]))


def eval_locus(rp, rm, rf, kind, sex):
    if kind == "Y" and sex == "XX":
        return "skip", None
    req = ((rp, rm) if (kind == "MT" or (kind == "X" and sex == "XY"))
           else (rp, rf) if (kind == "Y" and sex == "XY") else (rp, rm, rf))
    if any(r is None or not r["cis"] for r in req):
        return "nocall", None
    if any(r["unres"] for r in req):
        return "unres", None
    if not all(r["is_pass"] for r in req):
        return "filtered", None
    gq = None if any(r["gq"] is None for r in req) else min(r["gq"] for r in req)
    p_cis = rp["cis"]
    if len(req) == 2:
        par = req[1]["cis"]
        ok = any(all(overlaps(pa, ma) for pa in p_cis) for ma in par)
    else:
        p0, p1 = (p_cis[0], p_cis[0]) if len(p_cis) == 1 else p_cis[:2]
        m_cis, f_cis = rm["cis"], rf["cis"]
        ok = ((any(overlaps(p0, m) for m in m_cis) and any(overlaps(p1, f) for f in f_cis))
              or (any(overlaps(p1, m) for m in m_cis) and any(overlaps(p0, f) for f in f_cis)))
    return ("ok" if ok else "mie"), gq


def gq_bin_label(gq):
    if gq is None:
        return "NA"
    for lo, hi, lbl in GQ_BINS:
        if gq >= lo and (hi is None or gq <= hi):
            return lbl
    return "0-19"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--proband", type=Path, required=True)
    ap.add_argument("--mother", type=Path, required=True)
    ap.add_argument("--father", type=Path, required=True)
    ap.add_argument("--peer-platform", nargs=3, action="append", default=[], metavar=("P", "M", "F"))
    ap.add_argument("--sex", choices=("XY", "XX"), default=None)
    ap.add_argument("--build", choices=tuple(PAR_BY_BUILD), default="grch38")
    ap.add_argument("--max-mie-rate", type=float, default=0.005)
    ap.add_argument("--denovo-min-platforms", type=int, default=None)
    ap.add_argument("--unlock-tier-c", action="store_true")
    ap.add_argument("--tag-sha", default="")
    ap.add_argument("--repo", type=Path, default=None)
    ap.add_argument("--audit-log", type=Path, default=None)
    args = ap.parse_args(argv)
    if not (args.unlock_tier_c or os.environ.get("UNLOCK_TIER_C_RELEASE_SCORE") == "1"):
        die("triomie.py: Tier-C holdout is sealed; pass --unlock-tier-c or set UNLOCK_TIER_C_RELEASE_SCORE=1")
    tag = args.tag_sha.strip()
    if not tag:
        die("triomie.py: --tag-sha is required for Tier-C holdout audit provenance")
    if not (0.0 < args.max_mie_rate <= 1.0):
        die("triomie.py: --max-mie-rate must be in (0.0, 1.0]")
    if args.denovo_min_platforms is not None and args.denovo_min_platforms < 2:
        die("triomie.py: --denovo-min-platforms must be >= 2")
    verify_tag_sha(tag, [], args.repo)
    p_recs, p_meta = parse_vcf(args.proband)
    m_recs, m_meta = parse_vcf(args.mother)
    f_recs, f_meta = parse_vcf(args.father)
    verify_tag_sha(tag, [p_meta, m_meta, f_meta], args.repo)
    peers = [(parse_vcf(Path(a))[0], parse_vcf(Path(b))[0], parse_vcf(Path(c))[0]) for a, b, c in args.peer_platform]
    sex = args.sex
    if sex is None:
        if p_meta["sex"] in ("XY", "XX") and p_meta["sex_src"] != "fallback":
            sex = p_meta["sex"]
        elif p_meta["sex_src"] == "fallback":
            die("triomie.py: refusing fallback proband sex; pass --sex XY|XX explicitly")
        else:
            die("triomie.py: missing or unsupported ##tralala_sex= header; pass --sex XY|XX explicitly")
    contigs = {**f_meta["contigs"], **m_meta["contigs"], **p_meta["contigs"]}
    req_dn = args.denovo_min_platforms or (min(3, 1 + len(peers)) if peers else 0)
    c = collections.Counter()
    by_cls = collections.defaultdict(collections.Counter)
    by_gq = collections.defaultdict(collections.Counter)
    for k in sorted(set(p_recs) | set(m_recs) | set(f_recs)):
        rp, rm, rf = p_recs.get(k), m_recs.get(k), f_recs.get(k)
        ref = rp or rm or rf
        kind = chrom_kind(ref["chrom"], ref["pos"], ref["end"], contigs, args.build)
        st, gq = eval_locus(rp, rm, rf, kind, sex)
        if st == "skip":
            continue
        if st in ("nocall", "unres", "filtered"):
            c[st] += 1
            if st == "unres":
                by_cls[kind]["unres"] += 1
            continue
        c["eval"] += 1
        by_cls[kind]["eval"] += 1
        lbl = gq_bin_label(gq)
        by_gq[lbl]["n"] += 1
        if st == "mie":
            confirmed = 0
            if peers and req_dn > 1:
                for pp, pm, pf in peers:
                    pst, _ = eval_locus(pp.get(k), pm.get(k), pf.get(k), kind, sex)
                    if pst == "mie" and cis_match(rp["cis"], pp[k]["cis"]):
                        confirmed += 1
            if peers and 1 + confirmed >= req_dn:
                c["denovo"] += 1
                by_cls[kind]["denovo"] += 1
                by_gq[lbl]["denovo"] += 1
            else:
                c["mie"] += 1
                by_cls[kind]["mie"] += 1
                by_gq[lbl]["mie"] += 1
    denom = c["eval"] - c["denovo"]
    rate = (c["mie"] / denom) if denom > 0 else 0.0
    lo, hi = wilson95(c["mie"], denom)
    reasons = []
    if c["eval"] == 0:
        reasons.append("zero_evaluated")
    elif denom > 0 and rate > args.max_mie_rate:
        reasons.append("mie_rate_exceeded")
    verdict, rc = ("FAIL", 1) if reasons else ("PASS", 0)
    print(ident(__file__))
    print(
        f"#### triomie tag={tag} sex={sex} build={args.build} peers={len(peers)} "
        f"evaluated={c['eval']} mie={c['mie']} denovo={c['denovo']} "
        f"unresolvable={c['unres']} filtered={c['filtered']} nocall={c['nocall']}"
    )
    print(f"mie_rate {c['mie']}/{denom} {rate:.6f} CI95 [{lo:.6f}, {hi:.6f}] max={args.max_mie_rate:.6f}")
    for cls in ("AUTO", "X", "Y", "PAR", "MT"):
        if by_cls[cls]:
            bc = by_cls[cls]
            print(f"class {cls} evaluated={bc['eval']} mie={bc['mie']} denovo={bc['denovo']} unresolvable={bc['unres']}")
    for lbl in [b[2] for b in GQ_BINS] + ["NA"]:
        if by_gq[lbl]["n"]:
            bg = by_gq[lbl]
            bd = bg["n"] - bg["denovo"]
            br = (bg["mie"] / bd) if bd > 0 else 0.0
            blo, bhi = wilson95(bg["mie"], bd)
            ep = f"{-10.0 * math.log10(br):.1f}" if br > 0.0 else "inf"
            print(f"gq_bin {lbl} n={bg['n']} mie={bg['mie']} denovo={bg['denovo']} rate={br:.6f} CI95 [{blo:.6f}, {bhi:.6f}] emp_phred={ep}")
    if reasons:
        print(f"fail_reasons {','.join(reasons)}")
    print(f"TRIOMIE {verdict}")
    audit = args.audit_log or (args.proband.parent / "holdout_audit.log")
    audit.parent.mkdir(parents=True, exist_ok=True)
    utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    with audit.open("a") as afh:
        afh.write(
            f"{utc}\ttag={tag}\tsex={sex}\tevaluated={c['eval']}\tmie={c['mie']}\t"
            f"denovo={c['denovo']}\tunresolvable={c['unres']}\trc={rc}\tTRIOMIE {verdict}\n"
        )
    sys.exit(rc)


if __name__ == "__main__":
    main()
