#!/usr/bin/env python3
"""Diverse long-read benchmark set: write one tralala run config per case from a spec, then summarise calls.

    python3 -I tools/sweep_long.py write tools/sweeps/lr-diverse.toml --fasta hg38.fa --out WORK
    tralala simulate WORK/<case>/run.toml --adapters ADAPTERS          # per line of WORK/cases.tsv
    python3 -I tools/bench.py call WORK/<case>/out --caller C --reference hg38.fa --tsv WORK/<case>/calls.C.tsv
    python3 -I tools/sweep_long.py summary WORK --caller C [--by stratum,kind,reads]

`write` reads the spec (strata rules, class cases, cas9 / amplicon subsets, explicit extras; see the spec file)
and every pack under --packs, and writes WORK/<case>/run.toml plus WORK/cases.tsv (case, kind, packs, stratum,
class, depth, seed). Seeds are sha256(spec seed / case name), so one case never moves another.
[cas9] / [amplicon] may set `scales = { <stratum> = [factors] }` (one case per factor, `.x<f>` names) and
`stutter` (copied into the library; tools/sweeps/lr-native-extra.toml). An optional [flank_deletion] writes WGS cases
whose swept copy carries a `flank_deletion` per (locus, side, length, platform); [cas9] and [amplicon] are then
optional (tools/sweeps/lr-flank-indel.toml).
`summary` joins WORK/*/calls.<caller>.tsv to cases.tsv and scores on al_units (allele bp / primary motif length):
exact, every allele within max(1 unit, 2 %) (`pm1u2pct`), mean signed error (call - al_units, summed over
alleles), no-calls, and for vamos the mean per-unit composition accuracy (`comp_acc` column of its TSV).
"""
import argparse
import hashlib
import json
import sys
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
import bench  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
STRATA = ["normal", "intermediate", "expanded", "very_long"]
PATHOGENIC = "pathogenic"


def unit_len(pack, seg_id):
    """bp of the most likely start unit of a base segment."""
    seg = next(s for s in pack["segments"] if s["id"] == seg_id)
    start = seg["chain"]["start"]
    return len(pack["units"][max(sorted(start), key=start.get)])


def strata(pack, rules):
    """{stratum: units of the swept segment} from the pack's bands (module docstring of the spec)."""
    return {k: v[0] for k, v in strata_bands(pack, rules).items()}


def strata_bands(pack, rules):
    """{stratum: (units, lo, hi)}: strata() plus the band its length came from (hi None = open);
    very_long's band is (expanded + 1, open)."""
    bands = (pack.get("ranges") or {}).get("bands") or []
    seg = bench.swept_segment(pack)
    if not bands or not seg:
        return {}
    mid = lambda b: b["min"] if b["max"] is None else round((b["min"] + b["max"]) / 2)
    normal = [i for i, b in enumerate(bands) if b["label"] == "normal"]
    ni = normal[-1] if normal else 0
    out = {"normal": bands[ni]["max"] if normal and bands[ni]["max"] is not None else bands[ni]["min"]}
    band = {"normal": (bands[ni]["min"], bands[ni]["max"])}
    path = [i for i, b in enumerate(bands) if b["label"] == PATHOGENIC and i > ni]
    pi = path[0] if path else len(bands) - 1
    between = [b for b in bands[ni + 1:pi] if not b["label"].endswith(PATHOGENIC)]
    if between and mid(between[0]) > out["normal"]:
        out["intermediate"] = mid(between[0])
        band["intermediate"] = (between[0]["min"], between[0]["max"])
    b = bands[pi]
    exp = round(1.5 * b["min"]) if b["max"] is None else mid(b)
    if exp > out["normal"]:
        out["expanded"] = exp
        band["expanded"] = (b["min"], b["max"])
    ul = unit_len(pack, seg)
    vl = round(rules["very_long_bp"] / ul)
    if (exp * ul >= rules["very_long_min_bp"] or pack["id"] in rules["very_long_packs"]) and vl > exp:
        out["very_long"] = vl
        band["very_long"] = (exp + 1, None)
    return {k: (v, *band[k]) for k, v in out.items() if v > 0}


def inline(v):
    """A TOML inline value for str / bool / int / float / list / dict (keys are bare words)."""
    if isinstance(v, bool):
        return str(v).lower()
    if isinstance(v, (int, float)):
        return repr(v)
    if isinstance(v, str):
        return json.dumps(v)
    if isinstance(v, list):
        return "[" + ", ".join(inline(x) for x in v) + "]"
    return "{ " + ", ".join(f"{k} = {inline(x)}" for k, x in v.items()) + " }"


def scaled(fs, n, lo, hi):
    """{factor: round(n * f)} (at least 1) for the factors whose length stays in the band [lo, hi] (hi None = open);
    of factors that round onto one length, the one nearest 1.0 is kept. Spec order."""
    best = {}
    for f in sorted(fs, key=lambda f: (abs(f - 1), f)):
        m = max(1, round(n * f))
        if lo <= m and (hi is None or m <= hi) and m not in best.values():
            best[f] = m
    return {f: best[f] for f in fs if f in best}


def scales_of(sec, where, st, nlh):
    """[(name suffix, units)] of a stratum: (\"\", n) without sec.scales[st], else scaled(); drops go to stderr."""
    fs = (sec.get("scales") or {}).get(st)
    if not fs:
        return [("", nlh[0])]
    kept = scaled(fs, *nlh)
    if len(kept) < len(fs):
        print(f"sweep_long: {where} {st}: dropped {len(fs) - len(kept)} of {len(fs)} scales "
              f"(out of band {nlh[1:]} or same length)", file=sys.stderr)
    return [(f".x{f:g}", m) for f, m in kept.items()]


def with_stutter(sec, lib):
    """lib plus the section's optional `stutter` (absent: none, as in tralala)."""
    return {**lib, "stutter": sec["stutter"]} if "stutter" in sec else lib


def case_seed(seed, name):
    return int.from_bytes(hashlib.sha256(f"{seed}/{name}".encode()).digest()[:4], "big") >> 1  # < 2^31


def run_toml(spec, name, out, fasta, sex, loci, library):
    """loci: [(pack path, flank, [haplotype dicts])]; library: dict of [[library]] keys."""
    text = (f"[run]\nseed = {case_seed(spec['seed'], name)}\nout_dir = {inline(str(out / name / 'out'))}\nthreads = 4\n\n"
            f"[reference.{spec['build']}]\nfasta = {inline(fasta)}\nalign = \"genome\"\n\n"
            f"[sample]\nbuild = \"{spec['build']}\"\nsex = \"{sex}\"\nname = \"bench\"\n")
    for pack, flank, haps in loci:
        text += f"\n[[locus]]\npack = {inline(str(pack))}\nflank_bp = {flank}\n"
        for h in haps:
            text += "\n  [[locus.haplotype]]\n" + "".join(f"  {k} = {inline(v)}\n" for k, v in h.items())
    return text + "\n[[library]]\n" + "".join(f"{k} = {inline(v)}\n" for k, v in library.items())


def cases(spec, packs, spec_dir):
    """Yield (name, kind, stratum, class, depth, sex, loci, library) for every case in the spec."""
    build, flank, rules = spec["build"], spec["flank_bp"], spec["strata"]
    wgs = spec["wgs"]
    lib_wgs = lambda d: {"kind": "wgs", "coverage": float(d), "adapters": wgs["adapters"], "align": wgs["align"]}
    sex_of = lambda p: "XY" if p["chrom_class"] == "X" else "XX"

    def copy_of(p, sex):  # the copy a single-allele case varies: 1 in XY X-linked, else 2
        return 1 if sex == "XY" and p["chrom_class"] == "X" else 2

    amp = spec.get("amplicon", {"strata": []})
    for pid, (path, p) in sorted(packs.items()):
        if build not in p["builds"] or pid in rules["skip"]:
            continue
        seg, sx = bench.swept_segment(p), sex_of(p)
        for st, (n, *lh) in strata_bands(p, rules).items():
            hap = lambda m: [{"copy": copy_of(p, sx), "lengths": {seg: m}}]
            for d in wgs["depths"]:
                yield f"{pid}.{st}.d{d}", "wgs", st, "", d, sx, [(path, flank, hap(n))], lib_wgs(d)
            assays = (p.get("assays") or {}).get("amplicon") or []
            if assays and st in amp["strata"]:
                lib = with_stutter(amp, {"kind": "amplicon", "assay": assays[0]["name"], "reads": amp["reads"],
                                         "pcr": amp["pcr"], "adapters": amp["adapters"], "align": amp["align"]})
                for sfx, m in scales_of(amp, pid, st, (n, *lh)):
                    yield f"{pid}.{st}{sfx}.amplicon", "amplicon", st, "", "", sx, [(path, flank, hap(m))], lib
        if spec["classes"]["enabled"]:
            for c in p.get("allele_classes") or []:
                for d in wgs["depths"]:
                    yield (f"{pid}.class-{c['id']}.d{d}", "wgs", "class", c["id"], d, sx,
                           [(path, flank, [{"copy": copy_of(p, sx), "class": c["id"]}])], lib_wgs(d))
    for e in spec.get("extra", []):
        path, p = packs[e["pack"]]
        sx, haps = e.get("sex", sex_of(p)), e.get("haplotype", [])
        cls = ",".join(sorted({h["class"] for h in haps if "class" in h}))
        st = "mosaic" if any("somatic" in h or "fraction" in h for h in haps) else "extra"
        for kind in e.get("kinds", ["wgs"]):
            if kind == "wgs":
                for d in wgs["depths"]:
                    yield f"{e['pack']}.{e['name']}.d{d}", "wgs", st, cls, d, sx, [(path, flank, haps)], lib_wgs(d)
            else:
                lib = with_stutter(amp, {"kind": "amplicon", "assay": p["assays"]["amplicon"][0]["name"],
                                         "reads": amp["reads"], "pcr": amp["pcr"], "adapters": amp["adapters"],
                                         "align": amp["align"]})
                yield f"{e['pack']}.{e['name']}.amplicon", "amplicon", st, cls, "", sx, [(path, flank, haps)], lib
    fd = spec.get("flank_deletion")
    for pid in fd["loci"] if fd else []:
        path, p = packs[pid]
        bands, sx = strata_bands(p, rules), sex_of(p)
        st = next((s for s in fd["strata"] if s in bands), None)
        if st is None:
            sys.exit(f"sweep_long: {pid} has none of the flank_deletion strata {fd['strata']}")
        for side in fd["sides"]:
            for n in fd["lengths"]:
                hap = [{"copy": copy_of(p, sx), "lengths": {bench.swept_segment(p): bands[st][0]},
                        "flank_deletion": {"side": side, "distance": fd["distance"], "length": n}}]
                for pl in fd["platform"]:
                    lib = {**lib_wgs(fd["depth"]), "adapters": pl["adapters"], "align": pl["align"],
                           "stutter": pl["stutter"]}
                    yield (f"{pid}.{st}.fdel-{side}{n}.{pl['name']}", "wgs", st, "", fd["depth"], sx,
                           [(path, flank, hap)], lib)
    c9 = spec.get("cas9")
    if not c9:
        return
    panel = tomllib.loads((spec_dir / c9["loci_from"]).read_text())
    ids = [json.loads(Path(ROOT / loc["pack"]).read_text())["id"] for loc in panel["locus"]]
    for st in c9["strata"]:  # per locus the lengths scales_of keeps; one run per scale over the loci that kept it
        per = {}
        for pid in ids:
            path, p = packs[pid]
            nlh = strata_bands(p, rules).get(st)
            if nlh is not None:  # XY panel: X-linked loci have copy 1 only
                per[pid] = (path, p, dict(scales_of(c9, pid, st, nlh)))
        fs = (c9.get("scales") or {}).get(st)
        for sfx in [f".x{f:g}" for f in fs] if fs else [""]:
            loci = [(path, c9["flank_bp"], [{"copy": copy_of(p, "XY"), "lengths": {bench.swept_segment(p): ms[sfx]}}])
                    for path, p, ms in per.values() if sfx in ms]
            if not loci:
                continue
            lib = with_stutter(c9, {
                "kind": "cas9", "mode": c9["mode"], "cuts": str((spec_dir / c9["cuts"]).resolve()),
                "reads": c9["reads_per_locus"] * len(loci), "off_target_fraction": c9["off_target_fraction"],
                "off_target_length": c9["off_target_length"], "adapters": c9["adapters"], "align": c9["align"]})
            yield f"cas9.{st}{sfx}", "cas9", st, "", "", "XY", loci, lib


def pack_files(packs):
    """Every <id>/pack.json under the dirs of a colon-separated --packs (default packs:packs-region: region packs
    overlap single-tract packs, so they live outside the default packs/ set, tralala #33)."""
    return sorted(f.resolve() for d in str(packs).split(":") for f in Path(d).glob("*/pack.json"))


def write(a):
    spec = tomllib.loads(Path(a.spec).read_text())
    packs = {}
    for f in pack_files(a.packs):
        p = json.loads(f.read_text())
        packs[p["id"]] = (f.resolve(), p)
    out = Path(a.out).resolve()
    rows = ["case\tkind\tpacks\tstratum\tclass\tdepth\tseed"]
    names = set()
    for name, kind, st, cls, depth, sex, loci, lib in cases(spec, packs, ROOT):
        if name in names:
            sys.exit(f"sweep_long: duplicate case {name}")
        names.add(name)
        (out / name).mkdir(parents=True, exist_ok=True)
        (out / name / "run.toml").write_text(run_toml(spec, name, out, str(Path(a.fasta).resolve()), sex, loci, lib))
        ids = ",".join(Path(p).parent.name for p, _, _ in loci)
        rows.append(f"{name}\t{kind}\t{ids}\t{st}\t{cls}\t{depth}\t{case_seed(spec['seed'], name)}")
    (out / "cases.tsv").write_text("\n".join(rows) + "\n")
    print(f"sweep_long: {len(rows) - 1} cases in {out}/cases.tsv")


def near(t, c):
    """Every sorted allele of call c within max(1 unit, 2 %) of truth t (lists of ints)."""
    return int(len(t) == len(c) and all(abs(x - y) <= max(1, 0.02 * y) for x, y in zip(c, t)))


def score(r):
    """(exact, pm1u2pct, signed error or None) of one bench row on al_units."""
    t, c = bench.counts(r["al_units"]), bench.counts(r["eh_repcn"])
    if c is None or len(c) != len(t):
        return 0, 0, None
    return int(c == t), near(t, c), sum(x - y for x, y in zip(c, t))


def summary(a):
    work = Path(a.work)
    lines = (work / "cases.tsv").read_text().splitlines()
    meta = {ln.split("\t")[0]: dict(zip(lines[0].split("\t"), ln.split("\t"))) for ln in lines[1:]}
    keys = a.by.split(",")
    groups = {}
    for name, m in meta.items():
        tsv = work / name / f"calls.{a.caller}.tsv"
        if not tsv.exists():
            continue
        t = tsv.read_text().splitlines()
        for ln in t[1:]:
            r = dict(zip(t[0].split("\t"), ln.split("\t")))
            if r["truth_al_bp"] == ".":  # per-segment ExpansionHunter rows
                continue
            r["reads"] = "hifi" if "hifi" in r["bam"] else "ont"
            r["bp"] = r["stratum"]  # bench's bin of the longer truth allele; `stratum` is the case's
            k = tuple(m[x] if x in m else r.get(x, "") for x in keys)
            groups.setdefault(k, []).append(r)
    print("\t".join(keys + ["n", "exact", "pm1u2pct", "mean_signed_err", "no_call", "comp_acc"]))
    for k in sorted(groups):
        rs = groups[k]
        sc = [score(r) for r in rs]
        errs = [e for _, _, e in sc if e is not None]
        comp = [float(r["comp_acc"]) for r in rs if r.get("comp_acc") not in (None, "", "NA")]
        print("\t".join(list(k) + [str(len(rs)), str(sum(s[0] for s in sc)), str(sum(s[1] for s in sc)),
                                   f"{sum(errs) / len(errs):.2f}" if errs else "NA", str(len(rs) - len(errs)),
                                   f"{sum(comp) / len(comp):.3f}" if comp else "NA"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("write", help="write WORK/<case>/run.toml and WORK/cases.tsv from a spec")
    w.add_argument("spec")
    w.add_argument("--fasta", required=True)
    w.add_argument("--out", required=True)
    w.add_argument("--packs", default=f"{ROOT / 'packs'}:{ROOT / 'packs-region'}")
    s = sub.add_parser("summary", help="aggregate WORK/*/calls.<caller>.tsv by case metadata")
    s.add_argument("work")
    s.add_argument("--caller", required=True)
    s.add_argument("--by", default="stratum,reads",
                   help="comma list of cases.tsv / TSV columns, plus reads (hifi/ont) and bp (bench's bp bin)")
    a = ap.parse_args()
    {"write": write, "summary": summary}[a.cmd](a)


if __name__ == "__main__":
    main()
