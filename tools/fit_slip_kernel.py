#!/usr/bin/env python3
"""Offline slip-kernel fitter for long_slip_kernel_table.rs (strictly SPLIT=train chr1-18).

Reads per-read slip tables (gzipped TSV from m5ext.py) and/or caller --read-evidence JSONs
with their TRGT catalog BEDs, filters strictly to chr1-18 (refusing chr19-22,X leakage),
computes empirical 9-bucket slip PMFs (0.5 Laplace pseudo-count), checks which extended
unit bins clear >= 5,000 spanning reads, fits the 1-parameter tail extension up to 60u
(flat plateau past trained max on ONT; linear off-rate tail on HiFi), and fits per-locus
slip-odds multiplier priors by EM.

Usage:
    python3 -I tools/fit_slip_kernel.py --selftest
    python3 -I tools/fit_slip_kernel.py fit --catalog train.trgt.bed \
        --ont-tsv kernel.ont.tsv.gz --hifi-tsv kernel.hifi.tsv.gz \
        [--extra-json ont:extra.json:extra.bed ...] [--emit-rust]
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

TRAIN_CHR_RE = re.compile(r"^chr([1-9]|1[0-8])$")
THETAS = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0)
FLOOR = 1e-4
PSEUDO = 0.5
MIN_EXT_READS = 5000
MAX_DOMAIN_UNITS = 60

# Base bin edges matching long_slip_kernel_table.rs (20 rows/tech).
BASE_BINS = {
    (2, "ac"): [(1, 9), (10, 11), (12, 13), (14, 15), (16, 17), (18, 20), (21, 25)],
    (2, "ag"): [(1, 9), (10, 11), (12, 13), (14, 25)],
    (2, "at"): [(1, 9), (10, 11), (12, 25)],
    (3, "any"): [(1, 9), (10, 12), (13, 17)],
    (4, "any"): [(1, 9), (10, 12), (13, 17)],
}


def motif_class(motif: str) -> tuple[int, str]:
    """Return (period, motif_class) matching long_slip_kernel::motif_class."""
    p = len(motif)
    if p != 2:
        return (p, "any")
    bases = "".join(sorted(set(motif.upper())))
    if bases == "AT":
        return (2, "at")
    if bases in ("AG", "CT"):
        return (2, "ag")
    return (2, "ac")


def parse_catalog(path: Path) -> tuple[dict[str, tuple[str, int, str, int]], int]:
    """Parse TRGT BED keeping strictly chr1-18 single-motif loci; return (map, skipped_non_train)."""
    out: dict[str, tuple[str, int, str, int]] = {}
    skipped = 0
    with path.open() as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            cols = ln.rstrip("\n").split("\t")
            chrom, s, e = cols[0], int(cols[1]), int(cols[2])
            if not TRAIN_CHR_RE.match(chrom):
                skipped += 1
                continue
            info = dict(kv.split("=", 1) for kv in cols[3].split(";") if "=" in kv)
            motifs = info["MOTIFS"].split(",")
            if len(motifs) != 1:
                continue
            m = motifs[0]
            p, mc = motif_class(m)
            if p < 2 or p > 6:
                continue
            out[info["ID"]] = (chrom, p, mc, (e - s) // p)
    return out, skipped


def clip_slip(slip: int) -> int:
    """Bucket index 0..=8 for slip <=-4, -3..=3, >=+4."""
    return max(0, min(8, slip + 4))


def pmf_from_counts(counts: list[int]) -> list[float]:
    """9-bucket PMF with 0.5 Laplace pseudo-count per bucket."""
    tot = sum(counts) + 9.0 * PSEUDO
    return [(c + PSEUDO) / tot for c in counts]


def read_slip_tsv(
    tsv_path: Path,
    catalog: dict[str, tuple[str, int, str, int]],
    depth_filter: str = "full",
) -> tuple[dict[tuple[int, str, int], list[int]], dict[str, tuple[int, str, int, list[int]]], int]:
    """Load per-read slips from gzipped TSV, strictly filtering to chr1-18 catalog loci."""
    by_unit: dict[tuple[int, str, int], list[int]] = defaultdict(lambda: [0] * 9)
    by_locus: dict[str, tuple[int, str, int, list[int]]] = {}
    skipped = 0
    opener = gzip.open if str(tsv_path).endswith(".gz") else open
    with opener(tsv_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx_dp = header.index("depth")
        idx_loc = header.index("locus")
        idx_ru = header.index("ref_units")
        idx_sl = header.index("slip")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if f[idx_dp] != depth_filter:
                continue
            lid = f[idx_loc]
            meta = catalog.get(lid)
            if meta is None:
                skipped += 1
                continue
            _, p, mc, _ = meta
            ru = int(f[idx_ru])
            b = clip_slip(int(f[idx_sl]))
            by_unit[(p, mc, ru)][b] += 1
            entry = by_locus.get(lid)
            if entry is None:
                entry = (p, mc, ru, [0] * 9)
                by_locus[lid] = entry
            entry[3][b] += 1
    return by_unit, by_locus, skipped


def read_evidence_json(
    json_path: Path,
    cat_path: Path,
) -> tuple[dict[tuple[int, str, int], list[int]], dict[str, tuple[int, str, int, list[int]]], int]:
    """Load per-read spanning slips from caller --read-evidence JSON (chr1-18 hom-ref only)."""
    cat, skipped_cat = parse_catalog(cat_path)
    by_unit: dict[tuple[int, str, int], list[int]] = defaultdict(lambda: [0] * 9)
    by_locus: dict[str, tuple[int, str, int, list[int]]] = {}
    data = json.loads(json_path.read_text())
    for loc in data.get("loci", []):
        lid = loc["locus_id"]
        meta = cat.get(lid)
        if meta is None:
            continue
        _, p, mc, ru = meta
        for r in loc.get("read_evidence", []):
            if r.get("kind") != "spanning" or r.get("units") is None:
                continue
            b = clip_slip(int(r["units"]) - ru)
            by_unit[(p, mc, ru)][b] += 1
            entry = by_locus.get(lid)
            if entry is None:
                entry = (p, mc, ru, [0] * 9)
                by_locus[lid] = entry
            entry[3][b] += 1
    return by_unit, by_locus, skipped_cat


def merge_counts(
    dst_u: dict[tuple[int, str, int], list[int]],
    dst_l: dict[str, tuple[int, str, int, list[int]]],
    src_u: dict[tuple[int, str, int], list[int]],
    src_l: dict[str, tuple[int, str, int, list[int]]],
) -> None:
    """Merge unit and per-locus count tables."""
    for k, arr in src_u.items():
        tgt = dst_u[k]
        for i in range(9):
            tgt[i] += arr[i]
    for lid, (p, mc, ru, arr) in src_l.items():
        if lid not in dst_l:
            dst_l[lid] = (p, mc, ru, list(arr))


def fit_rows(
    by_unit: dict[tuple[int, str, int], list[int]],
) -> tuple[list[dict], dict[tuple[int, str], dict]]:
    """Build empirical rows for BASE_BINS + report candidate extended bins (>= MIN_EXT_READS)."""
    rows: list[dict] = []
    ext_summary: dict[tuple[int, str], dict] = {}
    for (p, mc), bins in sorted(BASE_BINS.items()):
        max_base = bins[-1][1]
        for lo, hi in bins:
            agg = [0] * 9
            u_sum = 0
            n_tot = 0
            for (kp, kmc, ru), arr in by_unit.items():
                if kp == p and kmc == mc and lo <= ru <= hi:
                    c = sum(arr)
                    u_sum += ru * c
                    n_tot += c
                    for i in range(9):
                        agg[i] += arr[i]
            rows.append(
                {
                    "period": p,
                    "motif": mc,
                    "min_units": lo,
                    "max_units": hi,
                    "reads": n_tot,
                    "mean_u": (u_sum / n_tot) if n_tot else 0.5 * (lo + hi),
                    "probs": pmf_from_counts(agg),
                }
            )
        # Inspect extended range (max_base+1 ..= MAX_DOMAIN_UNITS)
        ext_agg = [0] * 9
        ext_u_sum = 0
        ext_n = 0
        for (kp, kmc, ru), arr in by_unit.items():
            if kp == p and kmc == mc and max_base < ru <= MAX_DOMAIN_UNITS:
                c = sum(arr)
                ext_u_sum += ru * c
                ext_n += c
                for i in range(9):
                    ext_agg[i] += arr[i]
        ext_summary[(p, mc)] = {
            "range": (max_base + 1, MAX_DOMAIN_UNITS),
            "reads": ext_n,
            "clears_5k": ext_n >= MIN_EXT_READS,
            "mean_u": (ext_u_sum / ext_n) if ext_n else 0.0,
            "off_rate": (1.0 - pmf_from_counts(ext_agg)[4]) if ext_n else 0.0,
        }
    # Check p5 and p6 empirical read counts
    for p in (5, 6):
        agg = [0] * 9
        n_tot = 0
        for (kp, _kmc, ru), arr in by_unit.items():
            if kp == p and 1 <= ru <= MAX_DOMAIN_UNITS:
                n_tot += sum(arr)
                for i in range(9):
                    agg[i] += arr[i]
        ext_summary[(p, "any")] = {
            "range": (1, MAX_DOMAIN_UNITS),
            "reads": n_tot,
            "clears_5k": n_tot >= MIN_EXT_READS,
            "off_rate": (1.0 - pmf_from_counts(agg)[4]) if n_tot else 0.0,
            "probs": pmf_from_counts(agg) if n_tot else [],
        }
    return rows, ext_summary


def fit_hifi_linear_slope(rows: list[dict]) -> dict[tuple[int, str], float]:
    """Fit 1-parameter weighted linear off-rate slope per unit (d_off / du) across each class's rows."""
    by_cls: dict[tuple[int, str], list[dict]] = defaultdict(list)
    for r in rows:
        by_cls[(r["period"], r["motif"])].append(r)
    slopes: dict[tuple[int, str], float] = {}
    for key, rs in sorted(by_cls.items()):
        # Use read-weighted linear regression of off = 1 - P(0) vs mean_u
        pts = [(r["mean_u"], 1.0 - r["probs"][4], max(1.0, float(r["reads"]))) for r in rs if r["reads"] > 0]
        if len(pts) < 2:
            slopes[key] = 0.0
            continue
        w_sum = sum(w for _, _, w in pts)
        mx = sum(x * w for x, _, w in pts) / w_sum
        my = sum(y * w for _, y, w in pts) / w_sum
        num = sum(w * (x - mx) * (y - my) for x, y, w in pts)
        den = sum(w * (x - mx) ** 2 for x, _, w in pts)
        slopes[key] = max(0.0, num / den) if den > 1e-12 else 0.0
    return slopes


def fit_theta_prior(
    by_locus: dict[str, tuple[int, str, int, list[int]]],
    rows: list[dict],
    min_reads: int = 10,
    iters: int = 60,
) -> list[float]:
    """EM fit of per-locus slip-odds multiplier prior over THETAS on chr1-18 hom-ref loci."""
    by_cls: dict[tuple[int, str], list[dict]] = defaultdict(list)
    for r in rows:
        by_cls[(r["period"], r["motif"])].append(r)

    def lookup(p: int, mc: str, ru: int) -> list[float] | None:
        rs = by_cls.get((p, mc))
        if not rs:
            return None
        for r in rs:
            if ru <= r["max_units"]:
                return r["probs"]
        return rs[-1]["probs"]

    locus_lls: list[list[float]] = []
    for _lid, (p, mc, ru, counts) in sorted(by_locus.items()):
        if sum(counts) < min_reads:
            continue
        probs = lookup(p, mc, ru)
        if probs is None:
            continue
        off = max(1.0 - probs[4], FLOOR)
        lls = []
        for th in THETAS:
            off_t = th * off / (1.0 - off + th * off)
            lp0 = math.log(max(1.0 - off_t, FLOOR))
            ll = counts[4] * lp0
            scale = off_t / off
            for i in range(9):
                if i != 4 and counts[i] > 0:
                    ll += counts[i] * math.log(max(probs[i] * scale, FLOOR))
            lls.append(ll)
        locus_lls.append(lls)

    if not locus_lls:
        return [1.0 / len(THETAS)] * len(THETAS)

    pi = [1.0 / len(THETAS)] * len(THETAS)
    for _ in range(iters):
        acc = [0.0] * len(THETAS)
        for lls in locus_lls:
            terms = [math.log(max(w, 1e-12)) + ll for w, ll in zip(pi, lls)]
            m = max(terms)
            exps = [math.exp(t - m) for t in terms]
            s = sum(exps)
            for j, e in enumerate(exps):
                acc[j] += e / s
        n = float(len(locus_lls))
        pi = [a / n for a in acc]
    return pi


def eval_qual_phi(params: tuple[float, float, float], mean_err: float | None) -> float:
    """Per-read ONT slip-odds multiplier phi(mean_err); missing qual (*) returns 1.0."""
    if mean_err is None or mean_err < 0.0:
        return 1.0
    base, amp, half_err = params
    if amp <= 0.0:
        return 1.0
    return base + amp * mean_err / (mean_err + half_err)


def fit_ont_qual_phi(
    records: list[tuple[str, int, str, int, int, float | None]],
    rows: list[dict],
) -> tuple[tuple[float, float, float], float, int]:
    """Fit ONT per-read quality multiplier phi(e) = base + amp * e / (e + k) strictly on chr1-18.

    Records are (chrom, period, motif_class, ref_units, obs_units, mean_err_or_None).
    Returns ((base, amp, half_err), empirical_E_phi, skipped_non_train).
    """
    by_cls: dict[tuple[int, str], list[dict]] = defaultdict(list)
    for r in rows:
        by_cls[(r["period"], r["motif"])].append(r)

    def off0_for(p: int, mc: str, ru: int) -> float | None:
        tp = 4 if p in (5, 6) else p
        rs = by_cls.get((tp, mc))
        if not rs:
            return None
        probs = rs[-1]["probs"]
        for r in rs:
            if ru <= r["max_units"]:
                probs = r["probs"]
                break
        return max(1.0 - probs[4], FLOOR)

    errs: list[float] = []
    offs: list[float] = []
    slips: list[int] = []
    skipped = 0
    for chrom, p, mc, ru, ou, merr in records:
        if not TRAIN_CHR_RE.match(chrom):
            skipped += 1
            continue
        if merr is None or merr < 0.0:
            continue
        o0 = off0_for(p, mc, ru)
        if o0 is None:
            continue
        errs.append(merr)
        offs.append(o0)
        slips.append(1 if ou != ru else 0)

    if not errs:
        return (1.0, 0.0, 0.001), 1.0, skipped

    n = float(len(errs))
    best_ll = float("-inf")
    best_params = (1.0, 0.0, 0.001)
    for amp in (2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        for k in (0.0002, 0.0004, 0.0007, 0.001, 0.0015, 0.002, 0.003, 0.005):
            raw = [1.0 + amp * e / (e + k) for e in errs]
            mr = sum(raw) / n
            ll = 0.0
            for o0, sl, rv in zip(offs, slips, raw):
                ph = rv / mr
                p_slip = ph * o0 / (1.0 - o0 + ph * o0)
                ll += math.log(max(p_slip, FLOOR)) if sl else math.log(max(1.0 - p_slip, FLOOR))
            if ll > best_ll:
                best_ll = ll
                best_params = (1.0 / mr, amp / mr, k)
    e_phi = sum(eval_qual_phi(best_params, e) for e in errs) / n
    return best_params, e_phi, skipped


def read_ont_qual_tsv(tsv_path: Path) -> list[tuple[str, int, str, int, int, float | None]]:
    """Read per-read ONT quality TSV (chrom, locus, period, motif, ref_units, obs_units, mean_err)."""
    out: list[tuple[str, int, str, int, int, float | None]] = []
    opener = gzip.open if str(tsv_path).endswith(".gz") else open
    with opener(tsv_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ic = header.index("chrom")
        ip = header.index("period")
        im = header.index("motif")
        ir = header.index("ref_units")
        io = header.index("obs_units")
        ie = header.index("mean_err")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            merr = None if f[ie] in ("", "*", "None") else float(f[ie])
            out.append((f[ic], int(f[ip]), f[im], int(f[ir]), int(f[io]), merr))
    return out


def format_rust_table(name: str, rows: list[dict]) -> str:
    """Format Rust SlipRow array snippet matching long_slip_kernel_table.rs."""
    motif_enum = {"any": "SlipMotif::Any", "ac": "SlipMotif::Ac", "ag": "SlipMotif::Ag", "at": "SlipMotif::At"}
    lines = [f"#[rustfmt::skip]", f"const {name}: [SlipRow; super::SLIP_ROWS] = ["]
    for r in rows:
        ps = ", ".join(f"{x:.4f}" for x in r["probs"])
        lines.append(f"    // {r['reads']} reads")
        lines.append(
            f"    row({r['period']}, {motif_enum[r['motif']]}, {r['min_units']}, {r['max_units']}, [{ps}]),"
        )
    lines.append("];")
    return "\n".join(lines)


def run_fit(args: argparse.Namespace) -> int:
    """Execute offline kernel fit strictly on chr1-18 inputs."""
    cat, skipped_cat = parse_catalog(Path(args.catalog))
    print(f"# catalog={args.catalog} train_chr1_18_loci={len(cat)} skipped_non_train={skipped_cat}")
    extras: dict[str, list[tuple[Path, Path]]] = defaultdict(list)
    for spec in args.extra_json or []:
        tech, jpath, cpath = spec.split(":", 2)
        extras[tech].append((Path(jpath), Path(cpath)))

    for tech, tsv_arg in [("ont", args.ont_tsv), ("hifi", args.hifi_tsv)]:
        if not tsv_arg:
            continue
        by_u, by_l, skipped = read_slip_tsv(Path(tsv_arg), cat)
        for jpath, cpath in extras.get(tech, []):
            eu, el, es = read_evidence_json(jpath, cpath)
            merge_counts(by_u, by_l, eu, el)
            skipped += es
        rows, ext = fit_rows(by_u)
        pi = fit_theta_prior(by_l, rows)
        slopes = fit_hifi_linear_slope(rows)
        total_reads = sum(r["reads"] for r in rows)
        print(f"\n=== {tech.upper()} (chr1-18 ONLY; base_reads={total_reads}, skipped_non_train={skipped}) ===")
        print("theta_prior:", [round(x, 4) for x in pi])
        print("linear_off_slope_per_unit:", {f"p{k[0]}_{k[1]}": round(v, 5) for k, v in slopes.items()})
        print("extended_bins (>=5k gate):")
        for (p, mc), info in sorted(ext.items()):
            print(
                f"  p={p} {mc:3s} u={info['range'][0]}..={info['range'][1]}: "
                f"reads={info['reads']} clears_5k={info['clears_5k']} off_rate={info['off_rate']:.4f}"
            )
        if tech == "ont" and args.ont_qual_tsv:
            qrecs = read_ont_qual_tsv(Path(args.ont_qual_tsv))
            qphi, e_phi, qskip = fit_ont_qual_phi(qrecs, rows)
            print(
                f"ont_qual_phi (chr1-18 ONLY, skipped_non_train={qskip}): "
                f"{[round(x, 4) for x in qphi]} E[phi]={e_phi:.6f}"
            )
        if args.emit_rust:
            print("\n" + format_rust_table(tech.upper(), rows))
    return 0


def selftest() -> int:
    """Deterministic self-test verifying chr1-18 guard, PMF math, slope fit, and EM prior."""
    assert TRAIN_CHR_RE.match("chr1") and TRAIN_CHR_RE.match("chr18")
    assert not TRAIN_CHR_RE.match("chr19") and not TRAIN_CHR_RE.match("chr22") and not TRAIN_CHR_RE.match("chrX")
    assert motif_class("CA") == (2, "ac")
    assert motif_class("TC") == (2, "ag")
    assert motif_class("TA") == (2, "at")
    assert motif_class("CAG") == (3, "any")
    assert motif_class("AAAAT") == (5, "any")
    pmf = pmf_from_counts([0, 0, 0, 10, 80, 10, 0, 0, 0])
    assert abs(sum(pmf) - 1.0) < 1e-12
    assert pmf[4] > 0.75
    # Synthetic linear slope test: off(u) = 0.01 * u
    syn_rows = [
        {"period": 2, "motif": "ac", "min_units": 1, "max_units": 10, "reads": 10000, "mean_u": 10.0,
         "probs": [0.0, 0.0, 0.0, 0.05, 0.90, 0.05, 0.0, 0.0, 0.0]},
        {"period": 2, "motif": "ac", "min_units": 11, "max_units": 20, "reads": 10000, "mean_u": 20.0,
         "probs": [0.0, 0.0, 0.0, 0.10, 0.80, 0.10, 0.0, 0.0, 0.0]},
    ]
    sl = fit_hifi_linear_slope(syn_rows)
    assert abs(sl[(2, "ac")] - 0.01) < 1e-9, sl
    # EM prior sanity: 50 clean loci matching base row -> mode near theta=1.0
    by_loc = {f"chr1_{i}": (2, "ac", 10, [0, 0, 0, 2, 36, 2, 0, 0, 0]) for i in range(50)}
    pi = fit_theta_prior(by_loc, syn_rows)
    assert abs(sum(pi) - 1.0) < 1e-9 and pi[2] > 0.5, pi
    # ONT qual phi sanity: chr1-18 leakage guard, E[phi] ~= 1.0, qual=* -> 1.0, low-Q > high-Q
    q_recs: list[tuple[str, int, str, int, int, float | None]] = []
    for i in range(400):
        # High-Q (Q35, e=3.16e-4): 10% slip; Low-Q (Q11, e=7.94e-2): 50% slip
        if i < 300:
            q_recs.append(("chr1", 2, "ac", 10, 11 if i % 10 == 0 else 10, 10.0 ** -3.5))
        else:
            q_recs.append(("chr18", 2, "ac", 10, 11 if i % 2 == 0 else 10, 10.0 ** -1.1))
    # Inject chr19/chrX holdout rows with inverted signal to verify strict chr1-18 filtering
    for bad_chr in ("chr19", "chr22", "chrX"):
        for _ in range(500):
            q_recs.append((bad_chr, 2, "ac", 10, 11, 10.0 ** -4.0))
    q_recs.append(("chr2", 2, "ac", 10, 10, None))
    qphi, e_phi, qskip = fit_ont_qual_phi(q_recs, syn_rows)
    assert qskip == 1500, f"expected 1500 skipped non-train rows, got {qskip}"
    assert abs(e_phi - 1.0) < 1e-6, f"expected E[phi]~=1, got {e_phi}"
    assert eval_qual_phi(qphi, None) == 1.0
    assert eval_qual_phi(qphi, 10.0 ** -1.1) > eval_qual_phi(qphi, 10.0 ** -3.5) * 1.5, qphi
    print("fit_slip_kernel.py selftest ok")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--selftest", action="store_true", help="Run built-in unit self-test")
    sub = ap.add_subparsers(dest="cmd")
    f = sub.add_parser("fit", help="Fit slip kernels strictly on chr1-18 inputs")
    f.add_argument("--catalog", required=True, help="TRGT BED catalog for TSV loci")
    f.add_argument("--ont-tsv", help="Gzipped per-read ONT slip TSV (m5ext.py format)")
    f.add_argument("--ont-qual-tsv", help="Gzipped per-read ONT quality TSV for phi(mean_err) fit")
    f.add_argument("--hifi-tsv", help="Gzipped per-read HiFi slip TSV (m5ext.py format)")
    f.add_argument(
        "--extra-json",
        action="append",
        help="Additional read-evidence JSON as TECH:JSON:CATALOG (repeatable)",
    )
    f.add_argument("--emit-rust", action="store_true", help="Print Rust SlipRow arrays")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if args.cmd == "fit":
        return run_fit(args)
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
