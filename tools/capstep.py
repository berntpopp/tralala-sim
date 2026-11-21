"""capstep (ws-43 gate): on a capedge-style ladder cell, per locus and tag, the long-allele error (call - truth) by truth N:
median and IQR per N, the largest step between adjacent N medians, and whether the medians' trend is monotone
(non-increasing or non-decreasing, reversals within 2 SE of the median difference allowed). Gate: max step <= median within-N IQR, monotone. Aggregate only.
    python3 -I capstep.py CELLDIR TAG..."""
import collections, glob, os, statistics as st, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import somscore


def main(cell, tags):
    """Print one gate line per (locus, tag); returns {(locus, tag): passed}."""
    out = {}
    err = collections.defaultdict(list)
    for sw in sorted(glob.glob(f"{cell}/runs/*/*/sweep-*")):
        tr = somscore.truth(f"{sw}/truth.vcf")
        for tag in tags:
            got = somscore.calls(sw, tag)
            if not got: continue
            for loc, (rc, _) in tr.items():
                t = sorted(int(x) for x in str(rc).replace(",", "/").split("/") if x.isdigit())
                c = got.get(loc, "").split()
                if len(t) != 2 or not c or "." in c[0]: continue
                g = sorted(int(x) for x in c[0].split("/"))
                err[(loc, tag, t[1])].append(g[1] - t[1])
    for loc, tag in sorted({(k[0], k[1]) for k in err}):
        ns = sorted(k[2] for k in err if k[:2] == (loc, tag))
        med = [st.median(err[(loc, tag, n)]) for n in ns]
        iqr = [(lambda q: q[2] - q[0])(st.quantiles(err[(loc, tag, n)], n=4)) if len(err[(loc, tag, n)]) > 1 else 0 for n in ns]
        steps = [abs(b - a) for a, b in zip(med, med[1:])]
        # noise-aware trend: a reversal counts only beyond 2 SE of the difference (SE of a median ~ IQR/1.349/sqrt(n))
        se = [q / 1.349 / len(err[(loc, tag, n)]) ** 0.5 for q, n in zip(iqr, ns)]
        d = [(b - a, 2 * (sa * sa + sb * sb) ** 0.5) for a, b, sa, sb in zip(med, med[1:], se, se[1:])]
        mono = all(x >= -t for x, t in d) or all(x <= t for x, t in d)
        ms, mi = (max(steps) if steps else 0), st.median(iqr)
        out[(loc, tag)] = ms <= mi and mono
        print(f"{loc} {tag}: N {ns} median err {med} | max step {ms} median IQR {mi} monotone {mono} -> {'PASS' if ms <= mi and mono else 'FAIL'}")
    return out


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2:])
