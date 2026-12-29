"""refscore: catalogue-mode calls on reference-length background (catdense): every allele should equal the reference span.
Per tag: rows, non-ref GT, alleles off by >= 1 motif, off by >= 100 bp, how many of those are FILTER PASS, and the
stray in-repeat evidence (anchored_irr + paired_irr; all false here) with the loci that get any (ws-29 routing gate).
    python3 -I refscore.py CELLDIR TAG..."""
import collections, glob, sys


def score(cell, tag):
    """-> (Counter of row classes, Counter of long+100bp rows by motif length) for one tag."""
    c = collections.Counter(); big_by_motif = collections.Counter()
    for tsv in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*/bench/*.{tag}.tralala_pack/calls.tsv")):
        filt = {}
        with open(tsv[:-3] + "vcf") as fh:
            for ln in fh:
                if ln.startswith("#"): continue
                f = ln.rstrip("\n").split("\t"); info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                filt[(f[0], info.get("TRID", f[2]))] = f[6]
        hdr = None
        with open(tsv) as fh:
            for ln in fh:
                r = ln.rstrip("\n").split("\t")
                if hdr is None: hdr = r; continue
                d = dict(zip(hdr, r))
                if not d["locus"].startswith("RW_"): continue
                ref = int(d["end"]) - int(d["pos"]); m = len(d["motifs"].split(",")[0])
                c["rows"] += 1
                irr = sum(int(d[k]) for k in ("anchored_irr", "paired_irr") if d.get(k, ".") not in (".", ""))
                c["stray IRR"] += irr; c["loci with stray IRR"] += irr > 0
                if d["al_bp"] in (".", ""): c["nocall"] += 1; continue
                al = [int(x) for x in d["al_bp"].split(",") if x != "."]
                off = max(abs(a - ref) for a in al); p = filt.get((d["chrom"], d["locus"]), "?") == "PASS"
                if d["gt"] not in ("0/0", "0|0"): c["nonref_gt"] += 1
                if off >= m: c["off>=1u"] += 1; c["off>=1u PASS"] += p
                if max(al) - ref >= 100: c["long+100bp"] += 1; c["long+100bp PASS"] += p; big_by_motif[len(d["motifs"].split(",")[0])] += 1
    return c, big_by_motif


def main(cell, tags):
    missing = False
    for tag in tags:
        c, big_by_motif = score(cell, tag)
        if c["rows"] == 0:
            print(f"refscore: 0 rows for tag {tag} in {cell}", file=sys.stderr)
            missing = True
            continue
        print(tag, dict(c), "long+100bp by motif len", dict(sorted(big_by_motif.items())))
    if missing:
        sys.exit(2)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    main(sys.argv[1], sys.argv[2:])
