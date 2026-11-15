"""Read realism: compare a real and a simulated BAM/CRAM over the repeat loci of a BED, per locus and pooled.

    python3 -I tools/realism.py --bed loci.bed --real HG002.bam --sim a.bam --sim b.bam \
        [--real2 other_real.bam] [--reference hg38.fa] [--window 1500] [--tsv out.tsv] \
        [--truth-real real.tsv --truth-sim sim.tsv]

BED: chrom, start0, end (the repeat interval), name. Each locus is read as start0 - window .. end + window with
`samtools view` (primary alignments only: unmapped, secondary, supplementary, duplicate and QC-fail records are
skipped). Several --real (or --sim) files are one sample: each should hold different loci (one tralala run per
pack), as depths are summed. Reads are classed `flank` (not within 50 bp of the repeat) or `repeat`; error,
clip and MAPQ metrics on `flank` reads do not depend on the genotype, the `*_in_repeat` ones do (indels there
are mostly real allele differences).

Distances follow pulsar-sim's realism gates: two-sample KS distance and W1 / IQR(real) (range when IQR = 0)
for continuous metrics, Jensen-Shannon divergence in bits for categorical ones; gate KS <= 0.10 and
W1/IQR <= 0.10, JSD <= 0.02. `floor` is the same distance between two real runs (--real2) or, without one,
between two halves of the real reads split by read name (sampling noise at half the depth, so a slight
overestimate); a sim distance near the floor is as good as real data gets.
"""
import argparse
import math
import re
import subprocess
import sys
import zlib
from collections import Counter, defaultdict

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
MD = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")
SKIP = 0x4 | 0x100 | 0x800 | 0x400 | 0x200  # unmapped, secondary, supplementary, duplicate, QC fail
NEAR = 50  # bp around the repeat that still counts as `repeat` class; also the fixed-end tolerance
ANCHOR = 10  # ref bases a spanning read must align on each side of the repeat
PAD = 5  # the span is read over the repeat +- PAD (minus 2 PAD): aligners left-align an expansion onto the anchor base
GC_BIN = 100  # flank bin size for the GC-depth relation
CATS = {
    "mapq": ["0", "1-19", "20-39", "40-59", "60+"],
    "softclipped": ["no", "yes"],
    "mismatches_per_read": ["0", "1", "2", ">=3"],
    "indels_per_read": ["0", "1", ">=2"],
    "repeat_len_dev_bp": ["0", "1-2", "3-5", ">=6"],
    "repeat_len_err_bp": ["<=-6", "-5..-3", "-2..-1", "0", "+1..+2", "+3..+5", ">=+6"],
    "gc_bin": ["<0.35", "0.35-0.45", "0.45-0.55", "0.55-0.65", ">=0.65"],
}


def parse_bed(path):
    loci = []
    for line in open(path):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            sys.exit(f"realism: {path}: BED needs chrom, start0, end, name: {line!r}")
        loci.append((f[0], int(f[1]), int(f[2]), f[3]))
    if not loci:
        sys.exit(f"realism: {path}: no loci")
    return loci


def parse_read(line, rs, re_):
    """One SAM text record -> dict of the per-read facts the metrics need, or None if skipped by flag.
    Mismatch positions come from =/X CIGAR ops, else the MD tag, else are unknown (mm_pos None)."""
    f = line.rstrip("\n").split("\t")
    flag = int(f[1])
    if flag & SKIP or f[5] == "*":
        return None
    pos = int(f[3]) - 1
    r, q, qlen, sclip, blocks, ins, dels, xpos = pos, 0, 0, 0, [], [], [], []
    q_at = {}  # query offset of the first base aligned at or after ref rs - PAD / re_ + PAD
    has_eqx = False
    for n, op in CIGAR.findall(f[5]):
        n = int(n)
        if op in "M=X":
            for x in (rs - PAD, re_ + PAD):
                if x not in q_at and x < r + n:
                    q_at[x] = q + max(0, x - r)
            blocks.append((r, r + n))
            if op == "X":
                xpos.extend(range(r, r + n))
            has_eqx |= op in "=X"
            r, q, qlen = r + n, q + n, qlen + n
        elif op == "I":
            ins.append(r)
            q, qlen = q + n, qlen + n
        elif op in "DN":
            for x in (rs - PAD, re_ + PAD):
                if x not in q_at and x < r + n:
                    q_at[x] = q
            if op == "D":
                dels.append(r)
            r += n
        elif op == "S":
            sclip += n
            q, qlen = q + n, qlen + n
        elif op == "H":
            qlen += n
    mm_pos = xpos if has_eqx else None
    nm = None
    for t in f[11:]:
        if t.startswith("MD:Z:") and mm_pos is None:
            mm_pos, mr = [], pos
            for num, dl, mm in MD.findall(t[5:]):
                if num:
                    mr += int(num)
                elif dl:
                    mr += len(dl) - 1
                else:
                    mm_pos.append(mr)
                    mr += 1
        elif t.startswith("NM:i:"):
            nm = int(t[5:])
    span = None
    if pos <= rs - PAD - ANCHOR and r >= re_ + PAD + ANCHOR and rs - PAD in q_at and re_ + PAD in q_at:
        span = q_at[re_ + PAD] - q_at[rs - PAD] - 2 * PAD
    return {"name": f[0], "flag": flag, "pos": pos, "end": r, "mapq": int(f[4]), "tlen": abs(int(f[8])),
            "qlen": qlen, "sclip": sclip, "blocks": blocks, "ins": ins, "dels": dels, "mm": mm_pos, "nm": nm,
            "span": span}


def fetch(paths, locus, window, reference):
    chrom, rs, re_, _ = locus
    region = f"{chrom}:{max(1, rs - window + 1)}-{re_ + window}"
    reads = []
    for p in paths:
        cmd = ["samtools", "view"] + (["-T", reference] if reference else []) + [p, region]
        out = subprocess.run(cmd, capture_output=True, text=True)
        if out.returncode:
            sys.exit(f"realism: {' '.join(cmd)} failed: {out.stderr.strip()}")
        reads += [x for x in (parse_read(line, rs, re_) for line in out.stdout.splitlines()) if x]
    return reads


def mapped_reads(paths):
    """Mapped records over all contigs (idxstats, includes secondary/supplementary): the on-target denominator."""
    total = 0
    for p in paths:
        cmd = ["samtools", "idxstats", p]  # index only, CRAM needs no reference here
        out = subprocess.run(cmd, capture_output=True, text=True)
        if out.returncode:
            sys.exit(f"realism: {' '.join(cmd)} failed: {out.stderr.strip()}")
        total += sum(int(line.split("\t")[2]) for line in out.stdout.splitlines() if line)
    return total


def gc_of(reference, locus, window):
    """GC fraction of each GC_BIN flank bin, keyed by bin start; None without --reference."""
    if not reference:
        return None
    chrom, rs, re_, _ = locus
    a, b = max(0, rs - window), re_ + window
    out = subprocess.run(["samtools", "faidx", reference, f"{chrom}:{a + 1}-{b}"], capture_output=True, text=True)
    if out.returncode:
        sys.exit(f"realism: samtools faidx {reference} failed: {out.stderr.strip()}")
    seq = "".join(out.stdout.splitlines()[1:]).upper()
    gc = {}
    for s in flank_bins(locus, window):
        chunk = seq[s - a:s - a + GC_BIN]
        acgt = sum(chunk.count(c) for c in "ACGT")
        if acgt >= GC_BIN // 2:
            gc[s] = (chunk.count("G") + chunk.count("C")) / acgt
    return gc


def flank_bins(locus, window):
    _, rs, re_, _ = locus
    left = range(max(0, rs - window), rs - NEAR - GC_BIN + 1, GC_BIN)
    right = range(re_ + NEAR, re_ + window - GC_BIN + 1, GC_BIN)
    return list(left) + list(right)


def bin_of(metric, v):
    if metric == "mapq":
        return 0 if v == 0 else 1 if v < 20 else 2 if v < 40 else 3 if v < 60 else 4
    if metric == "gc_bin":
        return min(4, max(0, int((v - 0.25) / 0.1)))
    if metric == "repeat_len_err_bp":  # signed: a biased length shows here, not in the spread around the mode
        return sum(v >= e for e in (-5, -2, 0, 1, 3, 6))
    edges = {"mismatches_per_read": (1, 2, 3), "indels_per_read": (1, 2), "repeat_len_dev_bp": (1, 3, 6)}[metric]
    return sum(v >= e for e in edges)


def locus_features(reads, locus, window, gc, truth=None):
    """Continuous metrics -> {metric: [values]}, categorical -> {metric: Counter(bin)}, per-locus scalars ->
    {metric: value}. truth: the sample's allele lengths (bp over the BED interval), for the signed length error."""
    chrom, rs, re_, _ = locus
    cont, cat, scal = defaultdict(list), defaultdict(Counter), {}
    lo, hi = rs - window, re_ + window
    depth = [0] * (hi - lo + 1)
    spans = []
    for x in reads:
        cls = "repeat" if x["pos"] < re_ + NEAR and x["end"] > rs - NEAR else "flank"
        aligned = sum(b - a for a, b in x["blocks"])
        if not aligned or not x["qlen"]:  # no aligned reference base or query (all-clip CIGAR): no rates
            continue
        for a, b in x["blocks"]:
            a, b = max(a, lo), min(b, hi)
            if a < b:
                depth[a - lo] += 1
                depth[b - lo] -= 1
        cont["read_length"].append(x["qlen"])
        cat[f"mapq_{cls}"][bin_of("mapq", x["mapq"])] += 1
        cat[f"softclipped_{cls}"][int(x["sclip"] > 0)] += 1
        cont[f"softclip_frac_{cls}"].append(x["sclip"] / x["qlen"])
        if cls == "flank":
            if x["flag"] & 0x1 and x["flag"] & 0x2 and x["flag"] & 0x40 and x["tlen"]:
                cont["insert_size"].append(x["tlen"])
            nind = len(x["ins"]) + len(x["dels"])
            cont["indel_rate_flank"].append(nind / aligned)
            cat["indels_per_read_flank"][bin_of("indels_per_read", nind)] += 1
            if x["mm"] is not None:
                cont["mismatch_rate_flank"].append(len(x["mm"]) / aligned)
                cat["mismatches_per_read_flank"][bin_of("mismatches_per_read", len(x["mm"]))] += 1
        else:
            in_rep = sum(max(0, min(b, re_) - max(a, rs)) for a, b in x["blocks"])
            if in_rep >= 10:
                if x["mm"] is not None:
                    cont["mismatch_rate_in_repeat"].append(sum(rs <= p < re_ for p in x["mm"]) / in_rep)
                cont["indel_rate_in_repeat"].append(sum(rs <= p <= re_ for p in x["ins"] + x["dels"]) / in_rep)
        if x["span"] is not None:
            spans.append(x["span"])
    # stutter / error proxy: a spanning read's repeat length vs the nearer of the locus's two commonest lengths
    # (the second only with >= 2 reads and >= 20 % of them, so one outlier is not an allele)
    if spans:
        top = Counter(spans).most_common(2)
        modes = [v for i, (v, n) in enumerate(top) if i == 0 or (n >= 2 and n >= 0.2 * len(spans))]
        for s in spans:
            d = min(abs(s - m) for m in modes)
            cont["repeat_len_dev_bp"].append(d)
            cat["repeat_len_dev_bp_cat"][bin_of("repeat_len_dev_bp", d)] += 1
    if spans and truth:
        errs = [min((s - t for t in truth), key=abs) for s in spans]
        cont["repeat_len_err_bp"].extend(errs)
        for e in errs:
            cat["repeat_len_err_bp_cat"][bin_of("repeat_len_err_bp", e)] += 1
        scal["repeat_len_bias_bp"] = median(errs)
    for i in range(1, len(depth)):
        depth[i] += depth[i - 1]
    bins = flank_bins(locus, window)
    flank = [depth[s - lo + k] for s in bins for k in range(GC_BIN)]
    rep = depth[rs - lo:re_ - lo]
    fmean = sum(flank) / len(flank) if flank else 0.0
    if reads:
        scal["flank_depth"] = fmean
        scal["repeat_flank_depth_ratio"] = (sum(rep) / len(rep)) / fmean if rep and fmean else float("nan")
        for key, val in (("start", "pos"), ("end", "end")):
            pos = Counter(x[val] for x in reads)
            mode = pos.most_common(1)[0][0]
            scal[f"fixed_{key}_frac"] = sum(n for p, n in pos.items() if abs(p - mode) <= NEAR) / len(reads)
        if fmean:
            cont["flank_depth_norm"].extend(d / fmean for d in flank[::10])
            if gc:
                for s in bins:
                    if s in gc:
                        b = bin_of("gc_bin", gc[s])
                        cont[f"gc_depth_norm[{CATS['gc_bin'][b]}]"].append(
                            sum(depth[s - lo:s - lo + GC_BIN]) / GC_BIN / fmean)
    return cont, cat, scal


def ks(a, b):
    a, b = sorted(a), sorted(b)
    i = j = 0
    d = 0.0
    while i < len(a) and j < len(b):
        x = min(a[i], b[j])
        while i < len(a) and a[i] == x:
            i += 1
        while j < len(b) and b[j] == x:
            j += 1
        d = max(d, abs(i / len(a) - j / len(b)))
    return d


def w1_iqr(sim, real):
    """Wasserstein-1 between the empirical distributions, over IQR(real) (range if IQR = 0)."""
    s, r = sorted(sim), sorted(real)
    xs = sorted(set(s) | set(r))
    w, i, j = 0.0, 0, 0
    for k in range(len(xs) - 1):
        while i < len(s) and s[i] <= xs[k]:
            i += 1
        while j < len(r) and r[j] <= xs[k]:
            j += 1
        w += abs(i / len(s) - j / len(r)) * (xs[k + 1] - xs[k])
    scale = quantile(r, 0.75) - quantile(r, 0.25) or r[-1] - r[0]
    return w / scale if scale else (0.0 if w == 0 else math.inf)


def quantile(sorted_vals, q):
    return sorted_vals[min(len(sorted_vals) - 1, int(q * len(sorted_vals)))]


def jsd(p, q):
    tp, tq = sum(p), sum(q)
    p, q = [x / tp for x in p], [x / tq for x in q]
    m = [(a + b) / 2 for a, b in zip(p, q)]
    kl = lambda u: sum(a * math.log2(a / b) for a, b in zip(u, m) if a > 0)  # noqa: E731
    return (kl(p) + kl(q)) / 2


def cat_labels(metric):
    for k, v in CATS.items():
        if metric.startswith(k):
            return v
    raise KeyError(metric)


def side(reads_by_locus, loci, window, gcs, truths=None):
    """Features of one sample: {scope: (cont, cat, scal)} for each locus and `pooled` (scalars pooled into a
    continuous across-locus distribution)."""
    out = {}
    pc, pk, ps = defaultdict(list), defaultdict(Counter), defaultdict(list)
    for locus in loci:
        c, k, s = locus_features(reads_by_locus[locus[3]], locus, window, gcs[locus[3]], (truths or {}).get(locus[3]))
        out[locus[3]] = (c, k, s)
        for m, v in c.items():
            pc[m].extend(v)
        for m, v in k.items():
            pk[m].update(v)
        for m, v in s.items():
            if not math.isnan(v):
                ps[m].append(v)
    pc.update({f"per_locus_{m}": v for m, v in ps.items()})
    out["pooled"] = (pc, pk, {})
    return out


def distance(kind, metric, a, b):
    """(ks, w1/iqr) or jsd of sim-like `a` against real-like `b`; None if either side is too small."""
    if kind == "cont":
        if len(a) < 5 or len(b) < 5:
            return None
        return ks(a, b), w1_iqr(a, b)
    labels = cat_labels(metric)
    pa, pb = [a.get(i, 0) for i in range(len(labels))], [b.get(i, 0) for i in range(len(labels))]
    if sum(pa) < 5 or sum(pb) < 5:
        return None
    return (jsd(pa, pb),)


def median(v):
    v = sorted(v)
    return v[len(v) // 2] if v else float("nan")


def compare(real, sim, floor_a, floor_b, scopes):
    rows = []
    for scope in scopes:
        (rc, rk, rs), (sc, sk, ss) = real[scope], sim[scope]
        fa, fb = floor_a[scope], floor_b[scope]
        for kind, ri, si, ai, bi in (("cont", rc, sc, fa[0], fb[0]), ("cat", rk, sk, fa[1], fb[1])):
            for m in sorted(set(ri) | set(si)):
                d = distance(kind, m, si.get(m, []) if kind == "cont" else si.get(m, Counter()),
                             ri.get(m, []) if kind == "cont" else ri.get(m, Counter()))
                if d is None:
                    continue
                fl = distance(kind, m, ai.get(m, []) if kind == "cont" else ai.get(m, Counter()),
                              bi.get(m, []) if kind == "cont" else bi.get(m, Counter()))
                if kind == "cont":
                    rv, sv = ri[m], si[m]
                    gate = d[0] <= 0.10 and d[1] <= 0.10
                    rows.append((scope, m, "cont", len(rv), len(sv), f"{median(rv):.4g}", f"{median(sv):.4g}",
                                 f"{d[0]:.4f}", f"{d[1]:.4f}", "", fmt_floor(fl), "pass" if gate else "FAIL"))
                else:
                    labels = cat_labels(m)
                    probs = lambda c: ",".join(f"{c.get(i, 0) / sum(c.values()):.3f}" for i in range(len(labels)))  # noqa: E731
                    rows.append((scope, m, "cat:" + "|".join(labels), sum(ri[m].values()), sum(si[m].values()),
                                 probs(ri[m]), probs(si[m]), "", "", f"{d[0]:.5f}", fmt_floor(fl),
                                 "pass" if d[0] <= 0.02 else "FAIL"))
        for m in sorted(set(rs) & set(ss)):
            rows.append((scope, m, "scalar", 1, 1, f"{rs[m]:.4g}", f"{ss[m]:.4g}", "", "", "", "", ""))
    return rows


def fmt_floor(fl):
    return "" if fl is None else "/".join(f"{x:.4f}" for x in fl)


HEADER = ("scope", "metric", "kind", "n_real", "n_sim", "real_center", "sim_center", "d_ks", "w1_iqr", "jsd_bits",
          "floor", "gate")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bed", required=True)
    ap.add_argument("--real", action="append", required=True)
    ap.add_argument("--sim", action="append", required=True)
    ap.add_argument("--real2", action="append", help="second real run, for the real-vs-real floor")
    ap.add_argument("--reference", help="FASTA (CRAM decoding and the GC-depth relation)")
    ap.add_argument("--window", type=int, default=1500, help="flank bp each side of the repeat (default 1500)")
    ap.add_argument("--tsv", help="write every row here (default: stdout)")
    for side_ in ("real", "sim"):
        ap.add_argument(f"--truth-{side_}", help=f"TSV: BED name, {side_} sample's allele lengths in bp over the BED "
                        "interval (comma list); adds the signed per-read length error vs the nearer allele")
    a = ap.parse_args(argv)
    tr = lambda f: {ln.split("\t")[0]: [int(x) for x in ln.split("\t")[1].split(",")]  # noqa: E731
                    for ln in open(f).read().splitlines() if ln and not ln.startswith("#")} if f else None
    loci = parse_bed(a.bed)
    if len({x[3] for x in loci}) != len(loci):
        sys.exit("realism: BED names must be unique")
    gcs = {x[3]: gc_of(a.reference, x, a.window) for x in loci}
    get = lambda paths: {x[3]: fetch(paths, x, a.window, a.reference) for x in loci}  # noqa: E731
    real_reads, sim_reads = get(a.real), get(a.sim)
    t_real = tr(a.truth_real)
    real, sim = side(real_reads, loci, a.window, gcs, t_real), side(sim_reads, loci, a.window, gcs, tr(a.truth_sim))
    if a.real2:
        fa, fb = real, side(get(a.real2), loci, a.window, gcs, t_real)
    else:  # split-half floor; both mates of a pair land in the same half
        half = lambda h: {k: [x for x in v if zlib.crc32(x["name"].encode()) % 2 == h] for k, v in real_reads.items()}  # noqa: E731
        fa, fb = side(half(0), loci, a.window, gcs, t_real), side(half(1), loci, a.window, gcs, t_real)
    rows = compare(real, sim, fa, fb, ["pooled"] + [x[3] for x in loci])
    n_real, n_sim = sum(map(len, real_reads.values())), sum(map(len, sim_reads.values()))
    on = [("pooled", "on_target_frac", "scalar", 1, 1, f"{n_real / max(1, mapped_reads(a.real)):.4g}",
           f"{n_sim / max(1, mapped_reads(a.sim)):.4g}", "", "", "", "", "")]
    out = open(a.tsv, "w") if a.tsv else sys.stdout
    print("\t".join(HEADER), file=out)
    for r in on + rows:
        print("\t".join(map(str, r)), file=out)
    if a.tsv:
        out.close()
        worst = sorted((r for r in rows if r[0] == "pooled" and r[11] == "FAIL"),
                       key=lambda r: -float(r[7] or r[9]))
        print(f"realism: {len(loci)} loci, {n_real} real / {n_sim} sim reads; pooled FAIL: "
              + ", ".join(r[1] for r in worst), file=sys.stderr)


if __name__ == "__main__":
    main()
