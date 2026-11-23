"""gcband: fragment-GC survival of a paired-end BAM/CRAM by GC bin, aggregate only (the `pcr_free` gc preset fit).

Observed = proper-pair leftmost mates (TLEN > 0, MAPQ >= MAPQ, no dup/secondary/supplementary/unmapped), fragment GC
from the reference over [pos, pos + TLEN). Expected = one length-matched random placement per observed fragment on
the same chromosome, kept only on non-N sequence inside 1 kb bins that hold an observed start (a mappability proxy).
O/E per bin is normalised to the 0.40-0.50 bin; 95 % CI from 200 bootstraps over 1 Mb blocks.
With REGIONS=<bed> (simulated cells: reads exist only inside the simulated intervals) observed and expected fragments
must lie wholly inside one interval, the expected ones uniform over the union of intervals. On a sim cell this
recovers the configured `gc` curve within 0.01 (gaarep, 20 sweeps). Drawing each expected placement inside the
observed fragment's own interval does not: fragment GC follows interval GC, so it attenuates toward 1 (0.96 for 0.82).
    [REGIONS=bed] [MAPQ=30] python3 -I gcband.py BAM[,BAM...] REF CHROM[,CHROM...]|all [MAXFRAG]"""
import array
import bisect
import collections
import itertools
import os
import random
import subprocess
import sys

EDGES = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9]
NAMES = ["<0.30", "0.30-0.40", "0.40-0.50", "0.50-0.60", "0.60-0.70", "0.70-0.80", "0.80-0.85", "0.85-0.90", ">=0.90"]
BASE = 2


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


def tally(bams, ref, chroms, iv, mapq, maxfrag, rng):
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
            cmd = ["samtools", "view", "-T", ref, "-f", "2", "-F", "0xF0C", "-q", str(mapq),
                   *(["-L", os.environ["REGIONS"]] if iv else []), bam, chrom]
            with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
                for ln in p.stdout:
                    f = ln.split("\t", 9)
                    pos, length = int(f[3]) - 1, int(f[8])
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


def report(obs, exp, rng, reps=200):
    blocks = sorted({k[:2] for k in obs} | {k[:2] for k in exp})
    point, o, e = oe(obs, exp, blocks)
    boots = [oe(obs, exp, [rng.choice(blocks) for _ in blocks])[0] for _ in range(reps)]
    out = ["bin\tn_obs\tn_exp\tOE_norm\tci95"]
    for i, nm in enumerate(NAMES):
        v = sorted(b[i] for b in boots if b[i] == b[i])
        ci = f"[{v[int(0.025 * len(v))]:.3f}, {v[int(0.975 * len(v)) - 1]:.3f}]" if v else "-"
        out.append(f"{nm}\t{o[i]}\t{e[i]}\t{point[i]:.3f}\t{ci}")
    return "\n".join(out)


def main(argv):
    bams, ref, chroms = argv[1].split(","), argv[2], argv[3].split(",")
    maxfrag = int(argv[4]) if len(argv) > 4 else 1000
    iv = read_bed(os.environ["REGIONS"]) if os.environ.get("REGIONS") else {}
    if chroms == ["all"]:
        chroms = sorted(iv)
    rng = random.Random(20261123)
    obs, exp = tally(bams, ref, chroms, iv, int(os.environ.get("MAPQ", "30")), maxfrag, rng)
    print(report(obs, exp, rng))


if __name__ == "__main__":
    main(sys.argv)
