"""gcband: fragment-GC survival of a paired-end BAM/CRAM by GC bin, aggregate only (the `pcr_free` gc preset fit).

Observed = proper-pair leftmost mates (TLEN > 0, MAPQ >= MAPQ, no dup/secondary/supplementary/unmapped), fragment GC
from the reference over [pos, pos + TLEN). Expected = one length-matched random placement per observed fragment on
the same chromosome, kept only on non-N sequence inside 1 kb bins that hold an observed start (a mappability proxy).
O/E per bin is normalised to the 0.40-0.50 bin; 95 % CI from 200 bootstraps over 1 Mb blocks.
With REGIONS=<bed> (simulated cells: reads exist only inside the simulated intervals) observed and expected fragments
must lie wholly inside one interval, the expected ones uniform over the union of intervals. On a sim cell this
recovers the configured `gc` curve within 0.01 (gaarep, 20 sweeps). Drawing each expected placement inside the
observed fragment's own interval does not: fragment GC follows interval GC, so it attenuates toward 1 (0.96 for 0.82).
EDGES=e1,e2,... sets the bin edges (must include 0.4 and 0.5: the base bin); RATIO=a:b[:c] prints the pooled survival of
GC in [a, c) (c default: no cap) over [b, a) with its block-bootstrap CI (default 0.9:0.85, when all are edges). The cap
drops the top bins, where whole-genome counts are few and mapping artefacts (poly-G) can dominate.
SINGLE=1 (long reads): every primary read counts, its reference span from the CIGAR is the "fragment" (no pairing).
    [SINGLE=1] [REGIONS=bed] [MAPQ=30] [EDGES=..] [RATIO=a:b[:c]] python3 -I gcband.py BAM[,BAM...] REF CHROM[,CHROM...]|all [MAXFRAG]"""
import array
import bisect
import collections
import itertools
import os
import random
import re
import subprocess
import sys

EDGES = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9]


def fmt(x):
    """Two decimals, three when needed (0.875 must not print as 0.88)."""
    s = f"{x:.3f}"
    return s[:-1] if s.endswith("0") else s


def names(edges):
    return [f"<{fmt(edges[0])}"] + [f"{fmt(a)}-{fmt(b)}" for a, b in zip(edges, edges[1:])] + [f">={fmt(edges[-1])}"]


def set_edges(edges):
    """Rebind the bins (EDGES, NAMES, BASE = the 0.40-0.50 bin); the base bin must exist."""
    global EDGES, NAMES, BASE
    if 0.4 not in edges or 0.5 not in edges or edges.index(0.5) != edges.index(0.4) + 1 or edges != sorted(edges):
        sys.exit("EDGES must be increasing and contain 0.4 and 0.5 next to each other")
    EDGES, NAMES, BASE = edges, names(edges), edges.index(0.4) + 1


set_edges(EDGES)


def gbin(g):
    return next((i for i, e in enumerate(EDGES) if g < e), len(EDGES))


def read_bed(path):
    iv = collections.defaultdict(list)
    for ln in open(path):
        if ln.startswith(("#", "track", "browser")) or not ln.strip():
            continue
        c, a, b = ln.split()[:3]
        iv[c].append((int(a), int(b)))
    for c in iv:
        iv[c].sort()
    return iv


def inside(v, q, length):
    """True if [q, q + length) lies wholly inside one of the sorted, non-overlapping intervals v."""
    i = bisect.bisect_right(v, (q, float("inf"))) - 1
    return i >= 0 and v[i][0] <= q and q + length <= v[i][1]


def oe(obs, exp, blocks):
    """Per-bin O/E over the given blocks, normalised to the BASE bin; also the pooled counts."""
    o = collections.Counter()
    e = collections.Counter()
    for b in blocks:
        for i in range(len(NAMES)):
            o[i] += obs[(*b, i)]
            e[i] += exp[(*b, i)]
    r = [o[i] / e[i] if e[i] else float("nan") for i in range(len(NAMES))]
    return [x / r[BASE] for x in r], o, e


def prefix(seq, want):
    acc = array.array("I", [0])
    acc.extend(itertools.accumulate(1 if c in want else 0 for c in seq))
    return acc


def span(cigar):
    """Reference length of a CIGAR (M, D, N, =, X)."""
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MDN=X")


def tally(bams, ref, chroms, iv, mapq, maxfrag, rng):
    single = os.environ.get("SINGLE") == "1"
    obs = collections.Counter()
    exp = collections.Counter()   # (chrom, Mb block, bin) -> n
    for chrom in chroms:
        fa = subprocess.run(["samtools", "faidx", ref, chrom], capture_output=True, check=True).stdout
        seq = b"".join(fa.split(b"\n")[1:]).upper()
        n = len(seq)
        gc, nn = prefix(seq, (71, 67)), prefix(seq, (78,))
        del seq
        frags = []
        mapped = set()
        v = iv.get(chrom, [])
        for bam in bams:
            cmd = ["samtools", "view", "-T", ref, *([] if single else ["-f", "2"]), "-F", "0xF0C", "-q", str(mapq),
                   *(["-L", os.environ["REGIONS"]] if iv else []), bam, chrom]
            with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
                for ln in p.stdout:
                    f = ln.split("\t", 9)
                    pos, length = int(f[3]) - 1, span(f[5]) if single else int(f[8])
                    if length <= 0 or length > maxfrag or pos + length > n or (iv and not inside(v, pos, length)):
                        continue
                    mapped.add(pos // 1000)
                    if not nn[pos + length] - nn[pos]:
                        frags.append((pos, length))
            if p.returncode:
                sys.exit(f"samtools view failed on {chrom}")
        if iv:   # uniform over the union of intervals; accepted only if the fragment fits (exact uniform)
            cum = list(itertools.accumulate(b - a for a, b in v))

            def draw(_length):
                u = rng.randrange(cum[-1])
                i = bisect.bisect_right(cum, u)
                return v[i][0] + u - (cum[i - 1] if i else 0)
        longest = max((b - a for a, b in v), default=n)
        for pos, length in frags:
            if length > longest:
                continue
            obs[(chrom, pos // 1_000_000, gbin((gc[pos + length] - gc[pos]) / length))] += 1
            for _ in range(200):   # rejection sampling of one matched expected placement
                q = draw(length) if iv else rng.randrange(0, n - length)
                if (inside(v, q, length) if iv else q // 1000 in mapped) and not nn[q + length] - nn[q]:
                    exp[(chrom, q // 1_000_000, gbin((gc[q + length] - gc[q]) / length))] += 1
                    break
        print(f"# {chrom}: fragments {len(frags)}", file=sys.stderr)
    return obs, exp


def ratio(obs, exp, blocks, a, b, c=float("inf")):
    """Pooled O/E of GC in [a, c) over GC in [b, a): survival above a relative to the band below it."""
    _, o, e = oe(obs, exp, blocks)
    hi = [i for i in range(len(NAMES)) if i > 0 and EDGES[i - 1] >= a and (EDGES[i] <= c if i < len(EDGES) else c == float("inf"))]
    mid = [i for i in range(len(NAMES)) if 0 < i < len(EDGES) and EDGES[i - 1] >= b and EDGES[i] <= a]
    num, den = sum(o[i] for i in hi) / max(1, sum(e[i] for i in hi)), sum(o[i] for i in mid) / max(1, sum(e[i] for i in mid))
    return num / den if den else float("nan")


def ci(v):
    v = sorted(x for x in v if x == x)
    return f"[{v[int(0.025 * len(v))]:.3f}, {v[int(0.975 * len(v)) - 1]:.3f}]" if v else "-"


def report(obs, exp, rng, reps=200, rat=None):
    blocks = sorted({k[:2] for k in obs} | {k[:2] for k in exp})
    point, o, e = oe(obs, exp, blocks)
    draws = [[rng.choice(blocks) for _ in blocks] for _ in range(reps)]
    boots = [oe(obs, exp, d)[0] for d in draws]
    out = ["bin\tn_obs\tn_exp\tOE_norm\tci95"]
    for i, nm in enumerate(NAMES):
        out.append(f"{nm}\t{o[i]}\t{e[i]}\t{point[i]:.3f}\t{ci(b[i] for b in boots)}")
    if rat:
        a, b, c = (*rat, float("inf"))[:3]
        r = ratio(obs, exp, blocks, a, b, c)
        top = f">={a}" if c == float("inf") else f"{a}-{c}"
        out.append(f"ratio {top} / {b}-{a}\t{r:.3f}\t{ci(ratio(obs, exp, d, a, b, c) for d in draws)}")
    return "\n".join(out)


def main(argv):
    bams, ref, chroms = argv[1].split(","), argv[2], argv[3].split(",")
    maxfrag = int(argv[4]) if len(argv) > 4 else 1000
    if os.environ.get("EDGES"):
        set_edges([float(x) for x in os.environ["EDGES"].split(",")])
    rat = tuple(float(x) for x in os.environ.get("RATIO", "0.9:0.85").split(":"))
    rat = rat if len(rat) in (2, 3) and all(x in EDGES for x in rat) else None
    iv = read_bed(os.environ["REGIONS"]) if os.environ.get("REGIONS") else {}
    if chroms == ["all"]:
        chroms = sorted(iv)
    rng = random.Random(20261123)
    obs, exp = tally(bams, ref, chroms, iv, int(os.environ.get("MAPQ", "30")), maxfrag, rng)
    print(report(obs, exp, rng, rat=rat))


if __name__ == "__main__":
    main(sys.argv)
