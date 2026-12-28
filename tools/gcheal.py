#!/usr/bin/env python3
"""gcheal: remove ReSeq2's excess in-tract damage at GC-rich repeat tracts from one sweep (issue #129, route B of
docs/proposals/gc-run-damage.md). Opt-in post-processing for new cells only; frozen sets are never rewritten.

    python3 -I tools/gcheal.py SWEEP_DIR LOCUS OUT_DIR [--reads DIR] [--sub 0.002] [--gc-run]

A read is *damaged* when it has >= 10 edits against its true haplotype window (banded edit distance, band 12). Reads whose
haplotype window overlaps the locus tract are 'crossing'; reads >= 20 bp clear of it are 'flank'. Each damaged crossing
read is redrawn, with probability p = max(0, 1 - flank_share / cross_share) for this sweep, as its haplotype window with
substitutions at --sub; the name and quality string are kept, so only the damage changes. Each read draws from its own
RNG seeded by SHA-256 of its name and mate (names carry the run id), never from processing order, so the output is
deterministic. 'Crossing' uses the locus tract from truth.json, as the prototype did, not a separate GC-run scan.
PCR stutter molecules (manifest molecule 'stutter:...') are read against their stutter haplotype, which the run keeps as
work/reseq2/<hap>/<hap>.fa; their share grows with allele length (about 65 % of a 500-unit allele's fragments).
With --gc-run the sweep is healed only when a GC run (a window of >= 30 bp with G+C >= 0.8, as the proposal defines it)
overlaps a locus haplotype tract; otherwise nothing is written and the source reads (--reads, default reads/) stay the record.
Reads come from --reads (default the sweep's reads/), so the steps of a multi-locus sweep chain one locus after another;
the manifest is always the sweep's own, and reads an earlier step dropped are simply absent.
Hard errors: no locus haplotype, no crossing or no flank reads, mismatched FASTQs, or OUT_DIR = a source reads directory.
Writes OUT_DIR/L0.reseq2.R1.fastq and R2.fastq (realign them with the cell's aligner) and prints the counts.
"""
import argparse
import csv
import hashlib
import json
import random
from pathlib import Path

RL, BAND, DAMAGED = 151, 12, 10
RUN_BP, RUN_GC = 30, 0.8
COMP = str.maketrans("ACGTN", "TGCAN")


def lev(a, b, band=BAND):
    """Banded Levenshtein distance; band + 1 when the true distance exceeds the band."""
    inf = band + 1
    prev = {j: j for j in range(0, min(len(b), band) + 1)}
    for i in range(1, len(a) + 1):
        cur = {}
        for j in range(max(0, i - band), min(len(b), i + band) + 1):
            if j == 0:
                cur[j] = i
                continue
            cur[j] = min(prev.get(j, inf) + 1, cur.get(j - 1, inf) + 1, prev.get(j - 1, inf) + (a[i - 1] != b[j - 1]))
        prev = cur
    return min(prev.get(len(b), inf), inf)


def gc_run(seq):
    """True when some window of RUN_BP bases has a G+C share >= RUN_GC."""
    gc = [c in "GCgc" for c in seq]
    return any(sum(gc[i:i + RUN_BP]) >= RUN_GC * RUN_BP for i in range(len(gc) - RUN_BP + 1))


def records(path):
    with open(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s, _, q = fh.readline().rstrip("\n"), fh.readline(), fh.readline().rstrip("\n")
            yield h[1:].split()[0], s, q


def haplotypes(sweep, locus):
    """{hap: sequence} and {hap: (tract start, end)} for the locus haplotypes of a sweep (hard error when none)."""
    hs, cur = {}, None
    with open(sweep / "haplotypes.fa") as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip()
                hs[cur] = []
            else:
                hs[cur].append(line.strip())
    hs = {k: "".join(v) for k, v in hs.items()}
    tr = {}
    with open(sweep / "truth.json") as fh:
        truth_rows = json.load(fh)
    for h in truth_rows:
        u = [m for m in h["map"] if "symbol" in m] if h["locus"] == locus else []
        if u:
            tr[h["haplotype"]] = (u[0]["hap"][0], u[-1]["hap"][1])
    if not tr:
        raise SystemExit(f"gcheal: no {locus} haplotype in {sweep}/truth.json")
    return hs, tr


def fragments(sweep, hs, tr):
    """{read_id: (hap, start, end, strand)} of body and PCR stutter molecules; adds stutter haplotypes to hs and tr."""
    frag = {}
    with open(sweep / "reads" / "L0.reseq2.manifest.tsv") as mfh:
        for m in csv.DictReader(mfh, delimiter="\t"):
            mol = m.get("molecule", ".")
            if m["hap"] not in tr or m["hap_start"] == "." or not (mol == "." or mol.startswith("stutter:")):
                continue  # skip adapter-only and chimeras
            h = m["hap"]
            if mol != ".":  # a PCR stutter molecule: its coordinates are on the stutter haplotype the run wrote under work/
                f = m["orig_name"].split(":")
                if (len(f) < 4 or m["hap"] + ".stutter_" not in f[2] or not f[1].isdigit() or not f[3].isdigit()
                        or (min(int(f[1]), int(f[3])) - 1, max(int(f[1]), int(f[3]))) != (int(m["hap_start"]), int(m["hap_end"]))):
                    raise SystemExit(f"gcheal: stutter row {m['read_id']}: orig_name {m['orig_name']} does not match its hap "
                                     f"and coordinates (offset or amplicon sweeps are not supported)")
                h = f[2]
                if h not in hs:
                    fa = sweep / "work" / "reseq2" / h / f"{h}.fa"
                    if not fa.is_file():
                        raise SystemExit(f"gcheal: stutter molecule {m['read_id']} needs {fa}, which is missing")
                    with open(fa) as sfh:
                        hs[h] = "".join(ln.strip() for ln in sfh if not ln.startswith(">"))
                    a, b = tr[m["hap"]]
                    tr[h] = (a, b + len(hs[h]) - len(hs[m["hap"]]))  # stutter adds or drops whole units inside the tract
            frag[m["read_id"]] = (h, int(m["hap_start"]), int(m["hap_end"]), m["strand"])
    return frag


def heal(sweep, locus, out, sub=0.002, need_gc_run=False, reads=None):
    sweep, out = Path(sweep), Path(out)
    src = Path(reads) if reads else sweep / "reads"
    if out.resolve() in (src.resolve(), (sweep / "reads").resolve()):
        raise SystemExit("gcheal: OUT_DIR is a source reads directory; write the healed copy elsewhere")
    hs, tr = haplotypes(sweep, locus)
    if need_gc_run and not any(gc_run(hs[h][max(0, a - RUN_BP + 1):b + RUN_BP - 1]) for h, (a, b) in tr.items()):
        for mate in ("R1", "R2"):  # a stale healed copy must not outlive a skip
            (out / f"L0.reseq2.{mate}.fastq").unlink(missing_ok=True)
        return {"cross": 0, "cross_share": 0.0, "flank": 0, "flank_share": 0.0, "p": 0.0, "healed": 0, "skipped": True}
    for mate in ("R1", "R2"):
        if not (src / f"L0.reseq2.{mate}.fastq").is_file():
            raise SystemExit(f"gcheal: {src / f'L0.reseq2.{mate}.fastq'} is missing (a skipped step writes none)")
    frag = fragments(sweep, hs, tr)
    reads = {mate: list(records(src / f"L0.reseq2.{mate}.fastq")) for mate in ("R1", "R2")}
    if len(reads["R1"]) != len(reads["R2"]) or any(len(x[1]) != len(x[2]) for rs in reads.values() for x in rs):
        raise SystemExit(f"gcheal: R1/R2 FASTQs in {src} differ in record count or a sequence/quality length")
    damaged, cross, flank = {}, [], []
    for mate, rs in reads.items():
        for k, (name, seq, _) in enumerate(rs):
            if name not in frag:
                continue
            h, s, e, strand = frag[name]
            if e - s < len(seq):  # fragment shorter than the read: the tail is adapter, not haplotype
                continue
            start = (mate == "R1") == (strand == "+")  # the read at the fragment start
            a0, a1 = (s, s + len(seq)) if start else (e - len(seq), e)
            win = hs[h][a0:a1]
            if len(win) != len(seq):  # window cut by the haplotype end: its edit distance is not read damage
                continue
            d = lev(seq if start else seq.translate(COMP)[::-1], win)
            ts, te = tr[h]
            if a0 < te and a1 > ts:
                cross.append(d)
                if d >= DAMAGED:
                    damaged[(mate, k)] = (win, start)
            elif a1 < ts - 20 or a0 > te + 20:
                flank.append(d)
    if not cross or not flank:
        raise SystemExit(f"gcheal: {sweep} has {len(cross)} crossing and {len(flank)} flank reads of {locus}; need both")
    share = lambda v: sum(x >= DAMAGED for x in v) / len(v)  # noqa: E731
    p = max(0.0, 1 - share(flank) / share(cross)) if share(cross) else 0.0  # no damaged crossing read: nothing to heal
    out.mkdir(parents=True, exist_ok=True)
    healed = 0
    for mate, rs in reads.items():
        with open(out / f"L0.reseq2.{mate}.fastq", "w") as fh:
            for k, (name, seq, qual) in enumerate(rs):
                if (mate, k) in damaged:
                    rng = random.Random(int(hashlib.sha256(f"{name}/{mate}".encode()).hexdigest()[:16], 16))
                    if rng.random() < p:
                        win, start = damaged[(mate, k)]
                        new = "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < sub else c for c in win)
                        seq = new if start else new.translate(COMP)[::-1]
                        healed += 1
                fh.write(f"@{name}\n{seq}\n+\n{qual}\n")
    return {"cross": len(cross), "cross_share": share(cross), "flank": len(flank), "flank_share": share(flank), "p": p, "healed": healed,
            "skipped": False}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("sweep", "locus", "out"):
        ap.add_argument(name)
    ap.add_argument("--reads", help="FASTQ source directory (default: SWEEP_DIR/reads)")
    ap.add_argument("--sub", type=float, default=0.002, help="substitution rate of a redrawn read")
    ap.add_argument("--gc-run", action="store_true", help="heal only when a GC run overlaps a locus tract; else write nothing")
    a = ap.parse_args(argv)
    r = heal(a.sweep, a.locus, a.out, a.sub, a.gc_run, a.reads)
    if r["skipped"]:
        print("skipped: no GC run overlaps a locus tract")
        return
    print(f"cross {r['cross']} damaged {r['cross_share']:.3f}\tflank {r['flank']} damaged {r['flank_share']:.3f}\tp {r['p']:.3f}\thealed {r['healed']}")


if __name__ == "__main__":
    main()
