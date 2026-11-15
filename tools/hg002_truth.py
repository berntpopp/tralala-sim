#!/usr/bin/env python3
"""Real-data check against a GIAB tandem-repeat benchmark (HG002 TR v1.0.1): truth alleles, then a caller's score.

    python3 -I tools/hg002_truth.py truth --catalog trgt.bed --vcf HG002_TR.vcf.gz --tier1 Tier1.bed.gz > truth.tsv
    python3 -I tools/hg002_truth.py score --catalog trgt.bed --truth truth.tsv RUN_DIR... > score.tsv

`truth`: per catalogue locus (TRGT BED: chrom, start0, end, ID=..;MOTIFS=..) inside one Tier1 region, the allele
lengths in bp over the interval: its length plus the length change of every benchmark variant within PAD bp of it
(aligners and assemblers left-align an expansion onto the base before the repeat, so a strict overlap misses it).
A haplotype is one GT index; haploid GT (chrX in XY) gives one allele; no variant means the reference length.
`score`: each RUN_DIR holds a caller's calls.vcf (FORMAT AL, by record ID); per allele (sorted pairing) exact is
|call - truth| < L/2 and within1 is <= 1.5 L (L = first motif's length); a false het is a hom truth (alleles within
L/2, or haploid) called as two alleles >= L/2 apart. 95 % bootstrap CIs over loci (1,000 resamples, fixed seed).
Needs `tabix` on PATH for `truth`.
"""
import argparse
import random
import subprocess
import sys
from pathlib import Path

PAD, SEED, B = 5, 20261115, 1000


def catalog(path):
    """{id: (chrom, start0, end, first motif length)} from a TRGT BED."""
    out = {}
    for ln in Path(path).read_text().splitlines():
        f = ln.split("\t")
        info = dict(kv.split("=", 1) for kv in f[3].split(";") if "=" in kv)
        out[info["ID"]] = (f[0], int(f[1]), int(f[2]), len(info["MOTIFS"].split(",")[0]))
    return out


def tabix(path, region):
    r = subprocess.run(["tabix", str(path), region], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"hg002_truth: tabix {path} {region} failed: {r.stderr.strip()}")
    return r.stdout.splitlines()


def alleles(records, s, e, pad=PAD, ploidy=2):
    """Allele bp over [s, e) from VCF lines (POS 1-based, REF, ALT, GT in column 10); with no variant nearby, `ploidy`
    reference alleles (1 on a haploid contig: chrX/chrY of a male sample)."""
    hap = None
    for v in records:
        f = v.split("\t")
        pos0, ref, alts = int(f[1]) - 1, f[3], f[4].split(",")
        if pos0 >= e + pad or pos0 + len(ref) <= s - pad:
            continue
        gt = f[9].split(":")[0].replace("|", "/").split("/")
        hap = hap or [0] * len(gt)
        for i, g in enumerate(gt[:len(hap)]):
            if g not in (".", "0"):
                hap[i] += len(alts[int(g) - 1]) - len(ref)
    return sorted(e - s + d for d in (hap or [0] * ploidy))


def truth(a):
    for lid, (c, s, e, _) in sorted(catalog(a.catalog).items()):
        if not any(int(x.split("\t")[1]) <= s and int(x.split("\t")[2]) >= e for x in tabix(a.tier1, f"{c}:{s + 1}-{e}")):
            print(f"hg002_truth: {lid} not inside one Tier1 region, no truth", file=sys.stderr)
            continue
        # ponytail: a whole haploid contig, PARs included; upgrade: PAR intervals per build
        ploidy = 1 if c in a.haploid.split(",") else 2
        print(f"{lid}\t" + ",".join(map(str, alleles(tabix(a.vcf, f"{c}:{s + 1 - a.pad}-{e + a.pad}"), s, e, a.pad, ploidy))))


def calls(vcf):
    out = {}
    for ln in Path(vcf).read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        al = dict(zip(f[8].split(":"), f[9].split(":"))).get("AL", ".")
        out[f[2]] = sorted(int(x) for x in al.split(",") if x not in (".", "")) or None
    return out


def judge(t, c, L):
    """(exact, within1, false_het, no_call) for one locus."""
    if not c:
        return 0, 0, 0, 1
    if len(t) == 1 and len(c) == 2 and abs(c[0] - c[1]) < L / 2:
        c = c[:1]
    fhet = int((len(t) == 1 or abs(t[0] - t[1]) < L / 2) and len(c) == 2 and abs(c[0] - c[1]) >= L / 2)
    if len(c) != len(t):
        return 0, 0, fhet, 0
    d = [abs(x - y) for x, y in zip(c, t)]
    return int(all(v < L / 2 for v in d)), int(all(v <= 1.5 * L for v in d)), fhet, 0


def score(a):
    cat = catalog(a.catalog)
    tr = {ln.split("\t")[0]: sorted(int(x) for x in ln.split("\t")[1].split(","))
          for ln in Path(a.truth).read_text().splitlines() if ln}
    rng = random.Random(SEED)
    print("run\tn_loci\texact\texact_ci\twithin1\twithin1_ci\tfalse_het\tfalse_het_ci\tno_call")
    for d in a.runs:
        c = calls(Path(d) / "calls.vcf")
        rows = [judge(tr[k], c.get(k), cat[k][3]) for k in sorted(tr)]
        n = len(rows)

        def ci(i):
            m = sorted(sum(rows[rng.randrange(n)][i] for _ in range(n)) for _ in range(B))
            return f"{m[int(0.025 * B)]}-{m[int(0.975 * B) - 1]}"
        print("\t".join(map(str, [Path(d).name, n, sum(r[0] for r in rows), ci(0), sum(r[1] for r in rows), ci(1),
                                  sum(r[2] for r in rows), ci(2), sum(r[3] for r in rows)])))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("truth")
    t.add_argument("--catalog", required=True)
    t.add_argument("--vcf", required=True)
    t.add_argument("--tier1", required=True)
    t.add_argument("--haploid", default="chrX,chrY", help="contigs with one copy (HG002 is male; default chrX,chrY)")
    t.add_argument("--pad", type=int, default=PAD, help="count variants within this many bp of the interval (default 5; "
                   "15 also takes an indel a caller realigns into the repeat from just outside the catalogue edge)")
    t.set_defaults(fn=truth)
    s = sub.add_parser("score")
    s.add_argument("--catalog", required=True)
    s.add_argument("--truth", required=True)
    s.add_argument("runs", nargs="+")
    s.set_defaults(fn=score)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
