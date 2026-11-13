#!/usr/bin/env python3
"""Decode tralala pack repeat arrays from HPRC release 2 haplotype assemblies.

Stdlib only; shells out to curl, samtools and minimap2 (cluster env). Runs on the cluster:
per-haplotype records (which tie a sequence to a sample) stay on scratch, and only the
`aggregate` outputs are committed. See 07-decisions/hprc/README.md.

  hprc_loci.py manifest  ASSEMBLY_INDEX.csv CHAIN_INDEX.csv > M.tsv
  hprc_loci.py selftest  --ref hg38.fa --t2t t2t.fa PACK.json...
  hprc_loci.py extract   --manifest M.tsv --rows A:B --cache DIR --ref hg38.fa --out OUT.jsonl PACK.json...
  hprc_loci.py aggregate --out DIR [--tralala BIN] PACK.json... < all.jsonl

Manifest rows: sample, hap, chain_url, fasta_url (fasta is bgzipped with .fai and .gzi).
Locating a locus: lift hg38 anchor points 1-8 kb either side of the pack's hg38 region
through the HPRC minigraph-cactus chain (assembly -> GRCh38), fetch that assembly window
with remote `samtools faidx`, then place 1.5 kb hg38 flanks on it with minimap2; the
repeat is what lies between the two flanks.
"""
import argparse
import collections
import gzip
import json
import os
import subprocess
import sys

FLANK = 1500
ANCHOR_OFFSETS = range(1000, 8001, 250)
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def faidx(fa, region):
    out = run(["samtools", "faidx", fa, region])
    return "".join(out.splitlines()[1:]).upper()


class Locus:
    """What the decoder needs from one pack: hg38 region, units, orientation, fixed ends."""

    def __init__(self, path):
        d = json.load(open(path))
        self.id = d["id"]
        self.units = d["units"]
        self.revcomp = d["unit_orientation"] == "gene" and d["identity"]["strand"] == "-"
        self.builds = d["builds"]
        b = d["builds"]["hg38"]
        self.chrom, self.start, self.end = b["chrom"], b["start0"], b["end"]
        segs = [s for s in d["segments"] if not (s["kind"] == "fixed" and s["sequence"] == "")]
        self.prefix = segs[0]["sequence"] if segs[0]["kind"] == "fixed" else ""
        self.suffix = segs[-1]["sequence"] if len(segs) > 1 and segs[-1]["kind"] == "fixed" else ""
        self.repeats = [s for s in segs if s["kind"] == "repeat"]
        lens = sorted({len(u) for u in self.units.values()})
        self.vntr = lens[0] >= 10
        # ponytail: unknown VNTR units may differ from known lengths by up to 6 bp; upgrade: wider
        # window if a locus has larger in-unit indels (they are reported as untileable today).
        self.unknown_lens = range(lens[0] - 6, lens[-1] + 7) if self.vntr else lens

    def array(self, region_seq):
        """Region sequence (hg38 + strand) -> (status, chain, unknown units)."""
        s = rc(region_seq) if self.revcomp else region_seq
        if "N" in s:
            return "gap", None, None
        if not (s.startswith(self.prefix) and s.endswith(self.suffix)):
            return "fixed_mismatch", None, None
        s = s[len(self.prefix) : len(s) - len(self.suffix)]
        if not self.vntr:
            # ponytail: a flank SNP/indel next to an STR shifts the minimap2 flank end by a few bp;
            # trim up to 12 bp per side to the first/last whole unit. upgrade: base-level realignment.
            us = self.units.values()
            i = next((k for k in range(13) if any(s.startswith(u, k) for u in us)), 0)
            j = next((k for k in range(13) if any(s[: len(s) - k].endswith(u) for u in us)), 0)
            s = s[i : len(s) - j]
        return decode(s, self.units, self.unknown_lens)


def decode(s, units, unknown_lens):
    """Min-cost tiling: known unit 0, unknown chunk 10 + distance to the nearest unit length."""
    n, inf = len(s), float("inf")
    cost, back = [inf] * (n + 1), [None] * (n + 1)
    cost[0] = 0
    known_lens = {len(u) for u in units.values()}
    for i in range(n):
        if cost[i] == inf:
            continue
        for sym, u in units.items():
            j = i + len(u)
            if s.startswith(u, i) and cost[i] < cost[j]:
                cost[j], back[j] = cost[i], (i, sym)
        for ln in unknown_lens:
            j = i + ln
            c = cost[i] + 10 + min(abs(ln - k) for k in known_lens)
            if j <= n and c < cost[j]:
                cost[j], back[j] = c, (i, None)
    if cost[n] == inf:
        return "untileable", None, None
    chain, unknown, j = [], [], n
    while j:
        i, sym = back[j]
        if sym is None:
            unknown.append(s[i:j])
            sym = "?" + s[i:j]
        chain.append(sym)
        j = i
    return ("ok" if not unknown else "unknown_units"), chain[::-1], unknown


def lev(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def nearest(seq, units):
    return min((lev(seq, u), sym) for sym, u in sorted(units.items()))


# ---------------------------------------------------------------- manifest


def manifest(a):
    """Join the release 2 assembly and GRCh38-chain indexes on (sample, haplotype); s3:// -> HTTPS."""
    import csv
    https = lambda u: "https://s3-us-west-2.amazonaws.com/" + u.removeprefix("s3://")
    fa = {(r["sample_id"], r["haplotype"]): r["assembly"] for r in csv.DictReader(open(a.assemblies))}
    for r in csv.DictReader(open(a.chains)):
        k = (r["sample_id"], r["haplotype"])
        print(*k, https(r["location"]), https(fa[k]), sep="\t")


# ---------------------------------------------------------------- selftest


def selftest(a):
    """Decode the pack's own hg38 and T2T regions; their structure must decode cleanly."""
    assert decode("CGGCGGAGGCGG", {"CGG": "CGG", "AGG": "AGG"}, [3]) == (
        "ok", ["CGG", "CGG", "AGG", "CGG"], [])
    assert decode("CGGCGACGG", {"CGG": "CGG"}, [3])[2] == ["CGA"]
    assert decode("CGGCG", {"CGG": "CGG"}, [3])[0] == "untileable"
    for p in a.packs:
        loc = Locus(p)
        for build, fa in (("hg38", a.ref), ("t2t", a.t2t)):
            b = loc.builds.get(build)
            if not b:
                continue
            seq = faidx(fa, f"{b['chrom']}:{b['start0'] + 1}-{b['end']}")
            status, chain, unk = loc.array(seq)
            n = len(chain) if chain else None
            ref = b.get("reference_allele", {})
            print(loc.id, build, status, n, ref.get("copies"), compress(chain) if chain else "",
                  sep="\t")


# ---------------------------------------------------------------- extract


def chain_hits(chain_gz, loci):
    """Lift anchor points; returns {locus: [(score, tName, tSize, qStrand, [t of left], [t of right])]}."""
    want = collections.defaultdict(list)
    for loc in loci:
        left = [loc.start - o for o in ANCHOR_OFFSETS]
        right = [loc.end - 1 + o for o in ANCHOR_OFFSETS]
        want[loc.chrom].append((loc.id, left, right))
    hits = collections.defaultdict(list)
    with gzip.open(chain_gz, "rt") as f:
        cur = None
        for line in f:
            w = line.split()
            if not w:
                continue
            if w[0] == "chain":
                score, tname, tsize = int(w[1]), w[2], int(w[3])
                qname, qsize, qstrand, qs, qe = w[7], int(w[8]), w[9], int(w[10]), int(w[11])
                assert w[4] == "+", "chain target strand must be +"
                cur = None
                if qname in want:
                    pts = {}
                    for lid, left, right in want[qname]:
                        conv = (lambda p: p) if qstrand == "+" else (lambda p, q=qsize: q - 1 - p)
                        lp = [conv(p) for p in left]
                        rp = [conv(p) for p in right]
                        if any(qs <= p < qe for p in lp + rp):
                            pts[lid] = (lp, rp, [], [])
                    if pts:
                        cur = [pts, int(w[5]), qs]
                        hits_meta = (score, tname, tsize, qstrand)
                continue
            if cur is None:
                continue
            pts, t, q = cur
            size = int(w[0])
            for lp, rp, lt, rt in pts.values():
                lt.extend(t + p - q for p in lp if q <= p < q + size)
                rt.extend(t + p - q for p in rp if q <= p < q + size)
            if len(w) == 3:
                cur[1], cur[2] = t + size + int(w[1]), q + size + int(w[2])
            else:
                for lid, (lp, rp, lt, rt) in pts.items():
                    if lt and rt:
                        hits[lid].append((*hits_meta, lt, rt))
                cur = None
    return hits


def place(win, flank_l, flank_r, tmp):
    """Map both hg38 flanks onto the window; return (start, end) of the repeat in the window."""
    with open(tmp + ".t.fa", "w") as f:
        f.write(f">w\n{win}\n")
    with open(tmp + ".q.fa", "w") as f:
        f.write(f">L\n{flank_l}\n>R\n{flank_r}\n")
    out = run(["minimap2", "-x", "asm20", "--secondary=no", "-t", "1", tmp + ".t.fa", tmp + ".q.fa"])
    best = {}
    for line in out.splitlines():
        w = line.split("\t")
        if w[4] == "+" and (w[0] not in best or int(w[9]) > int(best[w[0]][9])):
            best[w[0]] = w
    if set(best) != {"L", "R"}:
        return None
    l, r = best["L"], best["R"]
    if int(l[3]) + 50 < int(l[1]) or int(r[2]) > 50:  # flank must reach the repeat side
        return None
    s = int(l[8]) + int(l[1]) - int(l[3])
    e = int(r[7]) - int(r[2])
    return (s, e) if s <= e else None


def extract(a):
    loci = [Locus(p) for p in a.packs]
    flanks = {
        l.id: (faidx(a.ref, f"{l.chrom}:{l.start - FLANK + 1}-{l.start}"),
               faidx(a.ref, f"{l.chrom}:{l.end + 1}-{l.end + FLANK}"))
        for l in loci
    }
    lo, hi = (int(x) for x in a.rows.split(":"))
    rows = [r.rstrip("\n").split("\t") for r in open(a.manifest)][lo:hi]
    os.makedirs(a.cache, exist_ok=True)
    with open(a.out, "w") as out:
        for sample, hap, chain_url, fa_url in rows:
            tag = f"{sample}.{hap}"
            cg = os.path.join(a.cache, tag + ".chain.gz")
            if not os.path.exists(cg):
                run(["curl", "-sSfL", "--retry", "3", "--limit-rate", a.rate, "-o", cg + ".part", chain_url])
                os.rename(cg + ".part", cg)
            names = {}
            for line in run(["curl", "-sSfL", "--retry", "3", fa_url + ".fai"]).splitlines():
                n = line.split("\t")[0]
                names[n.split("#")[-1]] = n
            hits = chain_hits(cg, loci)
            for loc in loci:
                rec = {"sample": sample, "hap": hap, "locus": loc.id}
                h = sorted(hits.get(loc.id, []), reverse=True)
                if not h:
                    rec["status"] = "absent"  # no chain spans both sides: unassembled, break or male X/Y
                    out.write(json.dumps(rec) + "\n")
                    continue
                score, tname, tsize, qstrand, lt, rt = h[0]
                a0 = max(0, min(lt + rt) - 1000)
                a1 = min(tsize, max(lt + rt) + 1000)
                if a1 - a0 > 200000:
                    rec["status"] = "window_too_long"
                    out.write(json.dumps(rec) + "\n")
                    continue
                win = faidx(fa_url, f"{names[tname]}:{a0 + 1}-{a1}")
                if qstrand == "-":
                    win = rc(win)
                pos = place(win, *flanks[loc.id], os.path.join(a.cache, tag))
                if pos is None:
                    rec["status"] = "flank_unplaced"
                else:
                    seq = win[pos[0] : pos[1]]
                    rec["bp"], rec["seq"] = len(seq), seq  # seq stays on scratch; aggregate re-decodes it
                    rec["status"], rec["chain"], rec["unknown"] = loc.array(seq)
                out.write(json.dumps(rec) + "\n")
            out.flush()
            print(tag, "done", file=sys.stderr, flush=True)


# ---------------------------------------------------------------- aggregate


def compress(chain):
    """CGG CGG AGG CGG -> 'CGG2 AGG CGG' (run-length, for structure patterns)."""
    out, prev, n = [], None, 0
    for s in chain + [None]:
        if s == prev:
            n += 1
            continue
        if prev is not None:
            out.append(prev + (str(n) if n > 1 else ""))
        prev, n = s, 1
    return " ".join(out)


def transitions(chains):
    t = collections.defaultdict(collections.Counter)
    for c in chains:
        for x, y in zip(c, c[1:]):
            t[x][y] += 1
    return {k: dict(sorted(v.items())) for k, v in sorted(t.items())}


def aggregate(a):
    recs = collections.defaultdict(list)
    loci = {Locus(p).id: Locus(p) for p in a.packs}
    for line in sys.stdin:
        r = json.loads(line)
        if "seq" in r and r["locus"] in loci:
            r["status"], r["chain"], r["unknown"] = loci[r["locus"]].array(r.pop("seq"))
        recs[r["locus"]].append(r)
    os.makedirs(a.out, exist_ok=True)
    for p in a.packs:
        loc = Locus(p)
        rs = recs.get(loc.id, [])
        status = collections.Counter(r["status"] for r in rs)
        exact = [r["chain"] for r in rs if r["status"] == "ok"]
        unk = collections.Counter(u for r in rs if r["status"] == "unknown_units" for u in set(r["unknown"]))
        summary = {
            "locus": loc.id, "haplotypes": len(rs), "samples": len({r["sample"] for r in rs}),
            "status": dict(sorted(status.items())),
            "bp_hist_not_ok": {st: dict(sorted(collections.Counter(r["bp"] for r in rs if r["status"] == st
                                                                   and "bp" in r).items()))
                               for st in sorted(status) if st != "ok"},
            "length_units_hist":dict(sorted(collections.Counter(len(c) for c in exact).items())),
            "unit_counts": dict(sorted(collections.Counter(u for c in exact for u in c).items())),
            "start_counts": dict(sorted(collections.Counter(c[0] for c in exact).items())),
            "end_counts": dict(sorted(collections.Counter(c[-1] for c in exact).items())),
            "transition_counts": transitions(exact),
            # ponytail: sequences of unknown units seen in fewer than 3 haplotypes are counted, not listed
            "unknown_units": [
                {"sequence": u, "haplotypes": n, "nearest": nearest(u, loc.units)[1],
                 "edit_distance": nearest(u, loc.units)[0]}
                for u, n in sorted(unk.items(), key=lambda x: (-x[1], x[0])) if n >= 3],
            "unknown_units_rare": {"distinct": sum(1 for n in unk.values() if n < 3),
                                   "haplotypes": sum(n for n in unk.values() if n < 3)},
        }
        major = max(summary["unit_counts"], key=summary["unit_counts"].get) if exact else None
        summary["interruptions_hist"] = dict(sorted(collections.Counter(
            sum(u != major for u in c) for c in exact).items()))  # units other than the commonest one
        pat = collections.Counter(compress(c) for c in exact)
        summary["structures"] = {k: n for k, n in sorted(pat.items(), key=lambda x: (-x[1], x[0])) if n >= 3}
        summary["structures_rare"] = {"distinct": sum(1 for n in pat.values() if n < 3),
                                      "haplotypes": sum(n for n in pat.values() if n < 3)}
        sets = {"exact": exact}
        if loc.vntr:  # unknown units within edit distance 3 mapped to their nearest known unit
            near = [[nearest(s[1:], loc.units) if s[0] == "?" else (0, s) for s in r["chain"]]
                    for r in rs if r["status"] == "unknown_units"]
            sets["nearest"] = exact + [[sym for _, sym in c] for c in near if max(d for d, _ in c) <= 3]
        summary["fits"] = {}
        for name, chains in sets.items():
            if a.tralala and chains and len(loc.repeats) == 1:
                path = os.path.join(a.work, f"{loc.id}.{name}.chains.txt")
                with open(path, "w") as f:
                    f.write("".join(" ".join(c) + "\n" for c in chains))
                res = subprocess.run([a.tralala, "fit-transitions", p, path, "--segment", loc.repeats[0]["id"]],
                                     capture_output=True, text=True)
                summary["fits"][name] = {"alleles": len(chains), "stderr": res.stderr.strip()}
                if res.returncode == 0:
                    summary["fits"][name]["chain"] = json.loads(res.stdout)
        if len(loc.repeats) == 1:
            summary["pack_chain"] = loc.repeats[0]["chain"]
        with open(os.path.join(a.out, f"{loc.id}.json"), "w") as f:
            json.dump(summary, f, indent=1, sort_keys=False)
            f.write("\n")
        print(loc.id, dict(status), file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("manifest")
    m.add_argument("assemblies")
    m.add_argument("chains")
    s = sub.add_parser("selftest")
    s.add_argument("--ref", required=True)
    s.add_argument("--t2t", required=True)
    e = sub.add_parser("extract")
    for k in ("--manifest", "--rows", "--cache", "--ref", "--out"):
        e.add_argument(k, required=True)
    e.add_argument("--rate", default="2M", help="curl --limit-rate for chain downloads")
    g = sub.add_parser("aggregate")
    g.add_argument("--out", required=True)
    g.add_argument("--work", required=True, help="scratch dir for per-allele chain files")
    g.add_argument("--tralala")
    for x in (s, e, g):
        x.add_argument("packs", nargs="+")
    a = ap.parse_args()
    if a.cmd == "manifest":
        return manifest(a)
    {"selftest": selftest, "extract": extract, "aggregate": aggregate}[a.cmd](a)


if __name__ == "__main__":
    main()
