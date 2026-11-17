#!/usr/bin/env python3
"""The `diverse` benchmark set: genotype strata per pack, written as tralala sweep configs.

    python3 -I tools/diverse.py WORK --fasta hg38=hg38.fa --fasta hg19=hg19.fa --fasta t2t=t2t.fa \
        --reseq-profile HG002-NovaSeq-PCRfree.reseq [--packs packs]

writes WORK/configs/<arm>/<name>.toml (one sweep per pack, build, sex and coverage; one child per
genotype), WORK/jobs.txt (one config per line, the SLURM array input) and WORK/strata.tsv (per child:
sweep dir, index, stratum, pack, build, arm, sex, coverage, the copy lengths and the pack's normal maximum,
above which a truth allele counts as expanded). Everything is fixed by the packs and SEED, so a
rerun writes the same files. Arms: `reseq2` (HG002 ReSeq2 profile, every set) and `native` (native_basic
control, hg38 main set only). Random flank SNPs default to SNPS_PER_KB per kb (`--snps-per-kb 0` writes
the v3 configs). Units below are of the swept segment (bench.swept_segment); L = its unit bp.

Strata (copy 1 at the normal mid unless said otherwise; a stratum is left out when the pack cannot hold it):
  normal         copy 2 at the normal maximum
  intermediate   copy 2 at the first band above normal, unless that band is pathogenic
  exp_in_read    copy 2 above normal and <= 120 bp (spanning 150 bp reads exist): the pathogenic min if it
                 fits, else the most units that fit (left out when equal to intermediate)
  beyond_2x      copy 2 = ceil(300 / L) units (2 x read length), when above normal
  beyond_5x      copy 2 = ceil(750 / L)
  very_long      copy 2 = ceil(1500 / L), when the top band is open-ended or reaches it
  hom_expanded   both copies at beyond_2x, AR packs only (zygosity_rule biallelic on an autosome)
  class:<id>     copy 2 with allele class <id> set explicitly (every class the pack has)
  somatic        beyond_2x copy 2 as a somatic spread (SOMATIC packs)
Packs without length bands get `normal` from the swept segment's length support plus their classes.
XY samples (X-linked packs, one copy): normal, exp_in_read, beyond_2x. Coverage 15x/60x (COVERAGE_PACKS)
repeats exp_in_read, beyond_2x and beyond_5x; hg19 and T2T (BUILD_PACKS) repeat the hg38 strata.
"""
import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench  # noqa: E402
from sweep_long import pack_files  # noqa: E402

SEED = 20261113
SNPS_PER_KB = 1.5  # flank SNV density vs the reference, ~real genomes (maintainer decision 2026-11-17)
READ = 150
# ponytail: subsets are fixed lists (common expansion loci across motif sizes); upgrade: a --subset flag.
COVERAGE_PACKS = ["SCA7_ATXN7", "SCA1_ATXN1", "FXS_FMR1", "FTDALS1_C9orf72", "HD_HTT", "DM1_DMPK",
                  "SCA27B_FGF14", "FRDA_FXN", "GDPAG_GLS", "SCA36_NOP56"]
BUILD_PACKS = COVERAGE_PACKS
SOMATIC_PACKS = ["HD_HTT", "DM1_DMPK", "FXS_FMR1", "FTDALS1_C9orf72"]

RUN = """[run]
seed    = {seed}
out_dir = "{out}"
threads = 4

[reference.{build}]
fasta = "{fasta}"
align = "genome"

[sample]
build = "{build}"
sex   = "{sex}"
name  = "bench"

[[locus]]
pack     = "{pack}"
flank_bp = 2000

[[library]]
kind     = "wgs"
coverage = {coverage}
{library}
{emit}
[sweep]
"locus.0.haplotype" = [
{points}]
"""


def emit_block(per_kb):
    """The `[emit]` random flank SNP block for RUN; empty at 0 so the config matches the v3 sets."""
    return f'\n[emit]\nsnps = {{ random_per_kb = {per_kb}, region = "flanks" }}\n' if per_kb else ""


def unit_bp(pack, seg):
    """bp of the swept segment's most likely start unit."""
    s = next(s for s in pack["segments"] if s["id"] == seg)
    start = s["chain"]["start"]
    return len(pack["units"][max(sorted(start), key=start.get)])


def support(pack, seg):
    """(min, max) units of the segment's length distribution."""
    ln = next(s for s in pack["segments"] if s["id"] == seg)["length"]
    if ln["kind"] == "empirical":
        ks = sorted(int(k) for k in ln["pmf"])
        return ks[0], ks[-1]
    if ln["kind"] == "fixed":
        return ln["value"], ln["value"]
    return ln["min"], ln["max"]


def is_ar(pack):
    return pack.get("chrom_class") == "autosome" and (pack.get("ranges") or {}).get("zygosity_rule") == "biallelic"


def strata(pack, sex="XX"):
    """[(label, [haplotype specs])] for one pack and sex; see the module doc."""
    seg = bench.swept_segment(pack)
    if seg is None:
        return []
    L = unit_bp(pack, seg)
    bands = (pack.get("ranges") or {}).get("bands") or []
    normal = [b for b in bands if b["label"] == "normal"]
    lo, hi = ((min(b["min"] for b in normal), max(b["max"] for b in normal)) if normal else support(pack, seg))
    mid = max(1, (lo + hi) // 2)
    hap = lambda c, n, **kw: {"copy": c, "lengths": {seg: n}, **kw}
    one = sex.count("X") == 1 and pack.get("chrom_class") == "X"
    pair = (lambda n, **kw: [hap(1, n, **kw)]) if one else (lambda n, **kw: [hap(1, mid), hap(2, n, **kw)])
    out = [("normal", pair(hi))]
    if not normal:  # no bands: only the length support and the classes
        return out + classes(pack, one, hap, mid)
    above = sorted((b for b in bands if b["min"] > hi), key=lambda b: b["min"])
    path = [b["min"] for b in bands if b["label"] == "pathogenic"]
    if above and above[0]["label"] != "pathogenic" and not one:
        out.append(("intermediate", pair(above[0]["min"])))
    # <= 120 bp: 150 bp reads still span the allele with 15 bp of flank on each side
    fit = [n for n in (min(path) if path else None, 120 // L) if n and n > hi and n * L <= 120]
    if fit and (len(out) < 2 or out[-1][1][-1]["lengths"][seg] != fit[0]):
        out.append(("exp_in_read", pair(fit[0])))
    top = max(bands, key=lambda b: b["min"])
    for label, bp in [("beyond_2x", 2 * READ), ("beyond_5x", 5 * READ), ("very_long", 1500)]:
        n = math.ceil(bp / L)
        if n <= hi or (one and label not in ("beyond_2x",)):
            continue
        if label == "very_long" and top["max"] is not None and top["max"] < n:
            continue
        out.append((label, pair(n)))
    if is_ar(pack) and math.ceil(2 * READ / L) > hi:
        n = math.ceil(2 * READ / L)
        out.append(("hom_expanded", [hap(1, n), hap(2, n)]))
    return out + ([] if one else classes(pack, one, hap, mid))


def classes(pack, one, hap, mid):
    """class:<id> strata: copy 2 (the only copy when haploid) carries the class, no lengths (the class's own)."""
    out = []
    for c in pack.get("allele_classes") or []:
        cls = {"copy": 1 if one else 2, "class": c["id"]}
        out.append((f"class:{c['id']}", [cls] if one else [hap(1, mid), cls]))
    return out


def somatic(pack):
    seg = bench.swept_segment(pack)
    n = math.ceil(2 * READ / unit_bp(pack, seg))
    mid = next(s for s in strata(pack) if s[0] == "normal")[1][0]["lengths"][seg]
    spread = {"segment": seg, "sd": round(0.1 * n, 1), "components": 20, "shift": 0.0}
    return [("somatic", [{"copy": 1, "lengths": {seg: mid}}, {"copy": 2, "lengths": {seg: n}, "somatic": spread}])]


def toml_value(v):
    """JSON-ish value -> TOML inline (dicts as inline tables)."""
    if isinstance(v, dict):
        return "{ " + ", ".join(f"{json.dumps(k) if not k.isidentifier() else k} = {toml_value(x)}"
                                for k, x in v.items()) + " }"
    if isinstance(v, list):
        return "[" + ", ".join(toml_value(x) for x in v) + "]"
    return json.dumps(v)


def normal_max(pack):
    """Top of the pack's normal band(s), '' without bands (scoring marks a truth allele above it expanded)."""
    normal = [b["max"] for b in (pack.get("ranges") or {}).get("bands") or [] if b["label"] == "normal"]
    return max(normal) if normal else ""


def plan(packs, builds):
    """[(arm, build, sex, coverage, pack path, pack, [(label, haps)])], deterministic order."""
    out = []
    for path in packs:
        p = json.loads(path.read_text())
        if bench.swept_segment(p) is None:
            continue
        for arm in ("reseq2", "native"):
            for build in builds:
                if build not in p["builds"] or (build != "hg38" and (arm == "native" or p["id"] not in BUILD_PACKS)):
                    continue
                st = strata(p) + (somatic(p) if p["id"] in SOMATIC_PACKS and build == "hg38" else [])
                out.append((arm, build, "XX", 30, path, p, st))
                if p.get("chrom_class") == "X" and build == "hg38":
                    out.append((arm, build, "XY", 30, path, p, strata(p, "XY")))
                if arm == "reseq2" and build == "hg38" and p["id"] in COVERAGE_PACKS:
                    sub = [s for s in strata(p) if s[0] in ("exp_in_read", "beyond_2x", "beyond_5x")]
                    out += [(arm, build, "XX", c, path, p, sub) for c in (15, 60)]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work")
    ap.add_argument("--packs", default=":".join(str(Path(__file__).resolve().parent.parent / d) for d in ("packs", "packs-region")))
    ap.add_argument("--fasta", action="append", required=True, help="BUILD=FASTA (hg38 required)")
    ap.add_argument("--reseq-profile", required=True)
    ap.add_argument("--snps-per-kb", type=float, default=SNPS_PER_KB,
                    help=f"random flank SNPs per kb (default {SNPS_PER_KB}; 0 = none, the v3 sets)")
    a = ap.parse_args()
    if a.snps_per_kb < 0:
        sys.exit("diverse: --snps-per-kb must be >= 0")
    emit = emit_block(a.snps_per_kb)
    fasta = dict(f.split("=", 1) for f in a.fasta)
    if "hg38" not in fasta:
        sys.exit("diverse: --fasta hg38=... is required")
    work = Path(a.work).resolve()
    adapters = work / "adapters-reseq2"
    bench.reseq_adapters(a.reseq_profile, adapters)
    jobs, rows = [], ["sweep_dir\tindex\tstratum\tpack\tbuild\tarm\tsex\tcoverage\tlengths\tnormal_max"]
    for arm, build, sex, cov, path, p, st in plan(pack_files(a.packs), sorted(fasta)):
        if not st:
            continue
        name = f"{build}-{p['id']}-{sex}-{cov}x"
        cfg, out = work / "configs" / arm / f"{name}.toml", work / "runs" / arm / name
        cfg.parent.mkdir(parents=True, exist_ok=True)
        lib = bench.LIBRARY["short-reseq" if arm == "reseq2" else "short"]
        cfg.write_text(RUN.format(seed=SEED, out=out, build=build, fasta=Path(fasta[build]).absolute(), sex=sex,
                                  pack=path.resolve(), coverage=float(cov), library=lib, emit=emit,
                                  points="".join(f"  {toml_value(h)},\n" for _, h in st)))
        jobs.append(f"{cfg}\t{adapters if arm == 'reseq2' else Path(bench.ADAPTERS)}")
        for i, (label, haps) in enumerate(st):
            lens = "/".join(str(next(iter(h.get("lengths", {}).values()), h.get("class", "."))) for h in haps)
            rows.append(f"{out}\t{i}\t{label}\t{p['id']}\t{build}\t{arm}\t{sex}\t{cov}\t{lens}\t{normal_max(p)}")
    (work / "jobs.txt").write_text("\n".join(jobs) + "\n")
    (work / "strata.tsv").write_text("\n".join(rows) + "\n")
    print(f"diverse: {len(jobs)} sweeps, {len(rows) - 1} genotypes in {work}")


if __name__ == "__main__":
    main()
