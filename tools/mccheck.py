"""mccheck: a caller's MC (per-motif unit counts, in the order of its `motifs` column) against the truth chains, at
compound loci (2-8 motifs). Allele order is ignored. Prints the rows whose MC changes BASE -> NEW with truth, then
alleles exact per tag. Truth units are their haplotype bases (named segment symbols such as RCPS_EIF4A3 A/B are
scored by sequence); units no caller motif covers count nowhere. Sealed sets
(a path part with _ho or heldout) print the per-tag counts only.
    python3 -I tools/mccheck.py BASE NEW SET...   (SET/runs/*/*/sweep-*/bench/*.TAG.tralala_pack/calls.tsv)"""
import collections
import csv
import json
import sys
from pathlib import Path


IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def covers(motif, unit):
    """Does the (IUPAC) caller motif match the truth unit? A plain motif matches only itself."""
    return len(motif) == len(unit) and all(b in IUPAC.get(m, "") for m, b in zip(motif, unit))


def tally(units, motifs):
    """Truth unit counts per caller motif: an exact match wins, else the first IUPAC motif covering the unit, else
    the first motif whose repeats fill it (a CCGCCG unit is two CCG); other units count nowhere."""
    out = [0] * len(motifs)
    for u, v in units.items():
        hit = next(((i, 1) for i, m in enumerate(motifs) if m == u), None) or next(
            ((i, 1) for i, m in enumerate(motifs) if covers(m, u)), None) or next(
            ((i, len(u) // len(m)) for i, m in enumerate(motifs) if len(u) % len(m) == 0 and covers(m * (len(u) // len(m)), u)), None)
        if hit:
            out[hit[0]] += v * hit[1]
    return tuple(out)


def alleles(mc, n, where):
    """MC alleles as count tuples; a whole-allele '.' is a no-call. Junk or a wrong field count is a hard error."""
    out = []
    for a in mc.split(","):
        if a == ".":
            out.append(None)
            continue
        try:
            v = tuple(int(x) for x in a.split("_"))
        except ValueError:
            raise SystemExit(f"mccheck: {where}: bad MC token {a!r}") from None
        if len(v) != n:
            raise SystemExit(f"mccheck: {where}: MC allele {a!r} has {len(v)} fields, motifs has {n}")
        out.append(v)
    return out


def units(t, sw, fa):
    """One truth haplotype's units as bases: each mapped segment unit's slice of haplotypes.fa, so named symbols
    (RCPS_EIF4A3 A/B, CJD_PRNP R2, HTT's fixed interruption) count as their sequence. A truth with no map (only
    synthetic fixtures) counts its chain symbols."""
    if "map" not in t:
        return collections.Counter(u for g in t["segments"] for u in g["chain"])
    if not fa:
        name = None
        for ln in (sw / "haplotypes.fa").read_text().splitlines():  # missing file: hard error
            if ln.startswith(">"):
                name = ln[1:].split()[0]
                fa[name] = []
            else:
                fa[name].append(ln.strip())
        fa.update({k: "".join(v) for k, v in fa.items()})
    s = fa[t["haplotype"]]
    return collections.Counter(s[x["hap"][0]:x["hap"][1]] for x in t["map"] if "segment" in x)


def exact(called, truth):
    """Called alleles matching a truth allele, as a multiset overlap (allele order and hom truth need no pairing)."""
    return sum((collections.Counter(called) & collections.Counter(truth)).values())


def main(base, new, sets):
    score = {t: collections.Counter() for t in (base, new)}
    for s in map(Path, sets):
        sealed = any("_ho" in x or "heldout" in x for x in s.resolve().parts)
        for sw in sorted(s.glob("runs/*/*/sweep-*")):
            truth, fa = collections.defaultdict(list), {}
            for t in json.loads((sw / "truth.json").read_text()):
                if ".stutter_" not in t["haplotype"]:
                    truth[t["locus"]].append(units(t, sw, fa))
            rows = collections.defaultdict(dict)
            calls = {tag: sorted(sw.glob(f"bench/*.{tag}.tralala_pack/calls.tsv")) for tag in (base, new)}
            if not any(calls.values()):  # skipped only when the run's catalogue left out every truth locus
                sk = sw / "catalogs" / "skipped.tsv"
                left_out = {ln.split("\t")[0] for ln in sk.read_text().splitlines()} if sk.is_file() else set()
                if set(truth) <= left_out:
                    continue
                raise SystemExit(f"mccheck: {sw}: no calls.tsv for {base} or {new} and its loci are not catalogue-skipped")
            for tag, found in calls.items():
                if len(found) != 1:
                    raise SystemExit(f"mccheck: {sw}: expected one calls.tsv for {tag}, found {len(found)}")
                for r in csv.DictReader(found[0].read_text().splitlines(), delimiter="\t"):
                    rows[r["locus"]][tag] = r
            for loc, by in rows.items():
                if loc not in truth or all(by[t]["mc"] in (".", "") for t in by):
                    continue
                if not 2 <= len(next(iter(by.values()))["motifs"].split(",")) <= 8:  # compound loci only
                    continue
                if len(by) < 2:  # a compound locus one tag stopped (or started) emitting is a result, not a skip
                    for tag in {base, new} - set(by):
                        score[tag]["missing"] += 1
                    continue
                if by[base]["motifs"] != by[new]["motifs"]:
                    raise SystemExit(f"mccheck: {sw} {loc}: motifs differ between {base} and {new}; compare within one pack")
                motifs = by[new]["motifs"].split(",")
                tv = sorted(tally(c, motifs) for c in truth[loc])
                if not any(map(any, tv)):
                    continue
                got = {}
                for tag in (base, new):
                    ok = exact(alleles(by[tag]["mc"], len(motifs), f"{sw} {loc} {tag}"), tv)
                    score[tag]["rows"] += 1
                    score[tag]["exact"] += ok
                    score[tag]["alleles"] += len(tv)
                    got[tag] = (by[tag]["mc"], ok)
                if got[base][0] != got[new][0] and not sealed:
                    print(f"{s.name}/{sw.parent.name}\t{loc}\ttruth {','.join('_'.join(map(str, v)) for v in tv)}"
                          f"\t{base} {got[base][0]} ({got[base][1]}/{len(tv)})\t{new} {got[new][0]} ({got[new][1]}/{len(tv)})")
    for tag, c in score.items():
        print(f"{tag}: compound rows {c['rows']} alleles exact {c['exact']}/{c['alleles']} missing rows {c['missing']}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
