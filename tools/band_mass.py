#!/usr/bin/env python3
"""Write length_model.below_band_mass/above_band_mass/dropped_mass into the gnomAD pack overlays.

    python3 -I band_mass.py [PACK_ID ...]      # default: every merged draft with a gnomAD pmf

For each merged draft (04-loci/merged/<id>.json) whose length_model.weights came from gnomAD, the
weights provenance note gives the repunit filter, the +k unit shift, the normal band and the
K/N kept count. The gnomAD v3.1 STR allele-size distribution is fetched from the public GraphQL
API and pooled exactly as that note says: all ancestries and sexes, all quality bins, matching
repunit only, counts shifted by k, cut to the band, bins < 5 alleles dropped. The rebuilt pmf, K and
N must equal the draft's exactly, or the script stops before writing anything. The three masses
(fractions of all N source alleles, 6 dp) are then spliced into 04-loci/overlays/<id>.overlay.json
as text, so the rest of each overlay stays byte-identical. Re-run pack_merge.py afterwards.
Std-only, network only in fetch().
"""
import json
import re
import sys
import time
import datetime
import urllib.request
from pathlib import Path

LOCI = Path(__file__).resolve().parents[2] / "04-loci"
API = "https://gnomad.broadinstitute.org/api"
RETRIEVED = datetime.date.today().isoformat()  # the run date stamps the provenance
QUERY = ('{ short_tandem_repeat(id: "%s", dataset: gnomad_r3) { allele_size_distribution { ancestry_group sex '
         'repunit quality_description distribution { repunit_count frequency } } } }')
NOTE = re.compile(r"repunit (\S+); counts shifted by ([+-]\d+) to segment '[^']+' units; cut to the pack normal "
                  r"band (\d+)-(\d+); bins with < 5 alleles dropped \((\d+)/(\d+) alleles kept\)")
MASSES = ("below_band_mass", "above_band_mass", "dropped_mass")
KEEP = ("source", "dataset", "id", "url", "api", "licence")


def fetch(gid):
    req = urllib.request.Request(API, json.dumps({"query": QUERY % gid}).encode(),
                                 {"Content-Type": "application/json", "User-Agent": "band_mass.py"})
    with urllib.request.urlopen(req, timeout=120) as r:
        d = json.load(r)
    if d.get("errors") or not (d.get("data") or {}).get("short_tandem_repeat"):
        sys.exit(f"gnomAD {gid}: {d.get('errors') or 'no short_tandem_repeat'}")
    return d["data"]["short_tandem_repeat"]["allele_size_distribution"]


def pool(dist, repunit, shift):
    """All ancestries, sexes and quality bins of one repunit -> {segment units: alleles}."""
    h = {}
    for x in dist:
        if x["repunit"] == repunit:
            for y in x["distribution"]:
                c = y["repunit_count"] + shift
                h[c] = h.get(c, 0) + y["frequency"]
    return h


def cut(h, lo, hi):
    """-> pmf (6 dp over kept bins), N, K and the below/above/dropped allele counts."""
    kept = {c: n for c, n in h.items() if lo <= c <= hi and n >= 5}
    k = sum(kept.values())
    pmf = {str(c): round(kept[c] / k, 6) for c in sorted(kept)} if k else {}
    below = sum(n for c, n in h.items() if c < lo)
    above = sum(n for c, n in h.items() if c > hi)
    return pmf, sum(h.values()), k, below, above, sum(n for c, n in h.items() if lo <= c <= hi and n < 5)


def masses(note, dist):
    """Weights note + gnomAD distribution -> (pmf, N, K, {mass field: (fraction, alleles)}, parsed note)."""
    m = NOTE.search(note)
    if not m:
        raise ValueError(f"weights note does not say how it was pooled: {note!r}")
    rep, shift, lo, hi = m[1], int(m[2]), int(m[3]), int(m[4])
    pmf, n, k, below, above, dropped = cut(pool(dist, rep, shift), lo, hi)
    out = {f: (round(a / n, 6), a) for f, a in zip(MASSES, (below, above, dropped))}
    return pmf, n, k, out, (rep, shift, lo, hi, int(m[5]), int(m[6]))


def note_text(field, n, rep, shift, lo, hi, alleles):
    head = (f"fraction of all {n} source alleles (all ancestries and both sexes pooled, all quality bins, repunit "
            f"{rep}; counts shifted by {shift:+d} to segment units), before cutting, ")
    tail = {"below_band_mass": f"below the pack normal band min {lo} ({alleles} alleles; cut from the pmf, which "
                               "stays the genotyping prior)",
            "above_band_mass": f"above the pack normal band max {hi} ({alleles} alleles; cut from the pmf, which "
                               "stays the genotyping prior)",
            "dropped_mass": f"inside the pack normal band {lo}-{hi} but in bins with < 5 alleles ({alleles} alleles; "
                            "dropped from the pmf)"}[field]
    return head + tail + "; 6 dp"


def splice(text, field, patch, before):
    """Replace the overlay patch for `field`, or insert it before `before`'s, in that patch's own indentation."""
    def find(f):
        return re.compile(r'(?m)^( *)\{\n( *)"path": "length_model\.%s",\n' % f).search(text)
    m = find(field)
    a = m or find(before)
    w = None if a else find("weights")  # a new gnomAD locus: no mass patches yet, so append after the weights patch
    if not (a or w):
        raise ValueError(f"no length_model.{before} or .weights patch to place length_model.{field}")
    pad, step = (a or w)[1], len((a or w)[2]) - len((a or w)[1])
    block = "\n".join(pad + line for line in json.dumps(patch, indent=step, ensure_ascii=False).splitlines())
    if m:
        end = re.compile(r"(?m)^%s\}" % pad).search(text, m.end())
        return text[:m.start()] + block + text[end.end():]
    if w:
        end = re.compile(r"(?m)^%s\}" % pad).search(text, w.end())
        return text[:end.end()] + ",\n" + block + text[end.end():]
    return text[:a.start()] + block + ",\n" + text[a.start():]


def main(ids):
    drafts = sorted(LOCI.glob("merged/*.json")) if not ids else [LOCI / "merged" / f"{i}.json" for i in ids]
    jobs, bad = [], []
    for f in drafts:
        lm = json.loads(f.read_text()).get("length_model", {})
        prov = [p for p in lm.get("weights", {}).get("provenance", []) or [] if isinstance(p, dict)]
        gn = [p for p in prov if p.get("source") == "gnomAD" and "alleles kept" in str(p.get("note"))]
        if lm.get("kind", {}).get("value") != "categorical" or not gn:
            if ids:
                bad.append(f"{f.stem}: no gnomAD categorical weights")
            continue
        gid = gn[0]["id"]
        dist = fetch(gid)
        time.sleep(0.5)
        try:
            pmf, n, k, ms, (rep, shift, lo, hi, nk, nn) = masses(gn[0]["note"], dist)
        except ValueError as e:
            bad.append(f"{f.stem}: {e}")
            continue
        if (pmf, k, n) != (lm["weights"]["value"], nk, nn):
            what = "pmf" if (k, n) == (nk, nn) else f"K/N {k}/{n} vs the draft's {nk}/{nn}"
            bad.append(f"{f.stem} ({gid}): rebuilt {what} does not reproduce the draft")
            continue
        jobs.append((f.stem, gn[0], n, rep, shift, lo, hi, ms))
        print(f"{f.stem}\t{gid}\t" + "\t".join(f"{fd}={v}" for fd, (v, _) in ms.items()))
    if bad:
        sys.exit("not reproduced, nothing written:\n  " + "\n  ".join(bad))
    out = {}
    for pid, gn, n, rep, shift, lo, hi, ms in jobs:
        path = LOCI / "overlays" / f"{pid}.overlay.json"
        text = path.read_text()
        for field in MASSES:
            v, alleles = ms[field]
            prov = {**{key: gn[key] for key in KEEP}, "retrieved": RETRIEVED,
                    "note": note_text(field, n, rep, shift, lo, hi, alleles), "attribution": gn["attribution"]}
            patch = {"path": f"length_model.{field}", "action": "add", "value": v, "provenance": [prov]}
            text = splice(text, field, patch, "above_band_mass")
        json.loads(text)  # still valid JSON
        out[path] = text
    for path, text in out.items():  # all or nothing
        path.write_text(text)
    print(f"{len(jobs)} overlays written; now: cd .planning/research/tools && python3 -I pack_merge.py")


if __name__ == "__main__":
    main(sys.argv[1:])
