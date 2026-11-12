#!/usr/bin/env python3
"""Benchmark harness: genotype tralala BAMs with a repeat caller and compare the calls to truth.vcf.

    python3 -I tools/bench.py config packs/SCA7_ATXN7/pack.json --build hg38 --fasta hg38.fa --out d/run.toml
    tralala simulate d/run.toml --adapters adapters
    python3 -I tools/bench.py call d/out --reference hg38.fa --tsv d/calls.tsv
    python3 -I tools/bench.py summary d1/calls.tsv d2/calls.tsv... > summary.tsv

`config` writes a run config for one pack: copy 1 sampled from the pack, copy 2 swept over the pack's
length bands (each band's min and finite max, plus twice the last band's min), XX sample, WGS 30x
native_basic paired 150 bp, reads aligned with bwa_mem (`--align genome` needs <fasta>.bwt etc.).
`call` takes run dirs or sweep dirs (with sweep.tsv), runs ExpansionHunter on every reads/*.bam with
the run's own catalogs/expansionhunter.json and writes one TSV row per locus and BAM. Repeat counts are
compared as unphased multisets: `exact` = sorted truth REPCN == sorted EH REPCN, `abs_err` = sum of
|truth - call| over the sorted alleles. `al_units` is each allele's length in bp / primary motif length:
what a pure `(motif)*` over the whole interval holds (tralala's EH structure when it cannot tile per segment).
Per-segment EH calls (`<locus>_<segment>`, IUPAC motifs for multi-unit chains) are compared to truth.json segment units.
`call --caller longtr|straglr|strkit|trgt` runs a long-read caller instead (`config --reads long`: PBSIM3 HiFi
and ONT reads, minimap2) with the run's catalogs/<caller>.bed. These callers report allele lengths, turned
into units of the catalogue motif (LongTR: interval + GB, straglr: RB, strkit: MC, TRGT: AL) and compared the
same way; `al_units` is the matching truth. TRGT (v0.5.0, the last BSD-style release) runs on HiFi BAMs only.
`summary` aggregates rows per locus: runs, exact-match rate, mean abs_err.
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

COLS = ["run", "bam", "locus", "chrom", "pos", "truth_repcn", "al_units", "truth_al_bp", "eh_repcn", "eh_repci",
        "exact", "exact_al_units", "abs_err"]

RUN = """[run]
seed    = {seed}
out_dir = "{out}"
threads = {threads}

[reference.{build}]
fasta = "{fasta}"
align = "{align}"

[sample]
build = "{build}"
sex   = "XX"
name  = "bench"

[[locus]]
pack     = "{pack}"
flank_bp = {flank}

  [[locus.haplotype]]
  copy = 1

  [[locus.haplotype]]
  copy = 2

[[library]]
kind     = "wgs"
coverage = {coverage}
{library}

[sweep]
"locus.0.haplotype.1.lengths.{seg}" = [{values}]
"""


# `config --reads`: short = native_basic paired 150 bp + bwa_mem; long = PBSIM3 HiFi and ONT + minimap2
# (one BAM each). The PBSIM3 adapters need their model paths set (`--adapters` copy, docs/adapters.md).
LIBRARY = {"short": 'adapters = ["native_basic"]\nalign    = { native_basic = "bwa_mem" }',
           "long": 'adapters = ["pbsim3_hifi", "pbsim3_ont"]\n'
                   'align    = { pbsim3_hifi = "minimap2_hifi", pbsim3_ont = "minimap2_ont" }'}


def sweep_values(pack):
    """Copy-2 lengths: each band's min and finite max, plus 2 x the last band's min (a long expansion)."""
    bands = (pack.get("ranges") or {}).get("bands") or []
    vals = {v for b in bands for v in (b["min"], b["max"]) if v is not None}
    if bands:
        vals.add(2 * max(b["min"] for b in bands))
    return sorted(v for v in vals if v > 0)


def swept_segment(pack):
    """The variable-length repeat segment with the largest max length, counted ones first (e.g. RUNX2 polyA, not
    its fixed polyQ; SCA8 CTG, not CTA)."""
    counted = (pack.get("ranges") or {}).get("counted_segments") or []
    reps = [s for s in pack["segments"] if s["kind"] == "repeat" and s["length"]["kind"] != "fixed"]
    best = sorted(reps, key=lambda s: (s["id"] not in counted, -(s["length"].get("max") or 0)))
    return best[0]["id"] if best else None


def config(a):
    pack = json.loads(Path(a.pack).read_text())
    vals, seg = sweep_values(pack), swept_segment(pack)
    if a.build not in pack["builds"]:
        sys.exit(f"bench: {pack['id']} has no {a.build} build")
    if not vals or not seg:
        sys.exit(f"bench: {pack['id']} has no length bands or repeat segment to sweep")
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(RUN.format(seed=a.seed, out=Path(a.out_dir or out.parent / "out").resolve(), threads=a.threads,
                              build=a.build, fasta=os.path.abspath(a.fasta), align=a.align,
                              pack=Path(a.pack).resolve(), flank=a.flank, coverage=a.coverage,
                              library=LIBRARY[a.reads], seg=seg,
                              values=", ".join(map(str, vals))))
    print(f"{out}: {pack['id']} {seg} = {vals}")


def records(vcf):
    """VCF records with an ID-like key (INFO TRID or REPID) -> {id: (chrom, pos, info dict, format dict)}."""
    out = {}
    for line in Path(vcf).read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        key = info.get("TRID") or info.get("REPID")
        if key:  # flank SNP records have none
            out[key] = (f[0], f[1], info, dict(zip(f[8].split(":"), f[9].split(":"))))
    return out


def lr_records(text, caller, motifs=None):
    """A long-read caller's VCF text -> {locus id: (chrom, pos, {}, {"REPCN": "a/b"})}, units of the catalogue motif
    per GT allele; no genotype -> REPCN ".". `motifs`: id -> catalogue motif (LongTR: the first of its list; LongTR
    writes PERIOD=-1 for a motif list). LongTR: (END - START + 1 + GB) / motif length; straglr: RB (bp, ALT order;
    the ref allele is END - POS) / motif length, id in INFO LOCUS; strkit: MC (copies per GT allele); TRGT: AL (bp per
    GT allele) / length of the first INFO MOTIFS entry, id in INFO TRID, ALLR kept as REPCI."""
    out = {}
    for line in text.splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        gt = [g for g in fmt.get("GT", ".").replace("|", "/").split("/") if g != "."]
        if caller == "longtr":
            key, n = f[2], int(info["END"]) - int(info["START"]) + 1
            m = len(motifs[key].split(",")[0])
            units = [(n + int(b)) / m for b in fmt.get("GB", ".").split("|") if b != "."]
        elif caller == "straglr":
            key, rb = info["LOCUS"], [int(x) for x in info.get("RB", "").split(",") if x]
            sizes = [int(info["END"]) - int(f[1])] + rb
            # straglr writes one GT allele when all reads fall in one cluster (seen: `0` for a 2-copy locus)
            # ponytail: a lone allele is taken as homozygous, right for the XX bench sample only; upgrade: ploidy per chrom.
            units = [sizes[int(g)] / len(motifs[key]) for g in (gt * 2 if len(gt) == 1 else gt)]
        elif caller == "trgt":
            key, m = info["TRID"], len(info["MOTIFS"].split(",")[0])
            units = [int(x) / m for x in fmt.get("AL", ".").split(",") if x != "."]
        else:
            key, units = f[2], [int(x) for x in fmt.get("MC", ".").split(",") if x != "."]
        cn = "/".join(str(round(u)) for u in units) if gt and units else "."
        out[key] = (f[0], f[1], {}, {"REPCN": cn, "REPCI": fmt.get("ALLR", ".")})
    return out


def trgt05_bed(text):
    """tralala's trgt.bed -> TRGT v0.5.0 syntax: STRUC=<TR> (TRGT >= 0.7.0) panics v0.5.0, so spell it (m1)n(m2)n...
    ponytail: motifs in MOTIFS order, not segment order; only labels (MC/MS) depend on it, AL does not; upgrade: emit
    the pack's segment structure."""
    out = []
    for ln in text.splitlines(keepends=True):
        motifs = ln.split("MOTIFS=")[1].split(";")[0].split(",")
        out.append(ln.replace("STRUC=<TR>", "STRUC=" + "".join(f"({m})n" for m in motifs)))
    return "".join(out)


def run_caller(a, bam, d, prefix):
    """Run a.caller on one BAM with the run's catalogue -> parsed calls (records shape)."""
    cat = d / "catalogs"
    bed = cat / f"{a.caller}.bed"
    if a.caller != "expansionhunter" and not bed.read_text().strip():
        return {}  # every locus skipped (patched build): strkit divides by zero on an empty catalogue
    # straglr 1.5.6 splits read names on ":" (rescue_missed_clipped); tralala's have three. TRGT drops every read
    # without an `rq` tag (even with --min-read-quality 0); tralala's HiFi BAMs come from ccs FASTQ and have none.
    # ponytail: rq = 0.99, the pbccs --min-rq every read passed; upgrade: carry ccs rq through the adapter.
    fix = {"straglr": lambda ln: ln.partition("\t")[0].replace(":", "_") + "\t" + ln.partition("\t")[2],
           "trgt": lambda ln: ln.rstrip("\n") + "\trq:f:0.99\n"}.get(a.caller)
    if fix:
        sam = subprocess.run(["samtools", "view", "-h", str(bam)], capture_output=True, text=True, check=True).stdout
        sam = [ln if ln[0] == "@" else fix(ln) for ln in sam.splitlines(keepends=True)]
        bam = f"{prefix}.{a.caller}.bam"
        subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input="".join(sam), text=True, check=True)
        subprocess.run(["samtools", "index", bam], check=True)
    if a.caller == "trgt":
        bed = Path(f"{prefix}.trgt.bed")
        bed.write_text(trgt05_bed((cat / "trgt.bed").read_text()))
    argv, out = {
        "expansionhunter": ([a.expansionhunter, "--reads", bam, "--reference", a.reference,
                             "--variant-catalog", cat / "expansionhunter.json", "--output-prefix", prefix,
                             "--sex", a.sex, "--threads", a.threads], f"{prefix}.vcf"),
        # --min-mean-qual 0: PBSIM3 ONT qualities sit under LongTR's default 30 (half the reads dropped).
        "longtr": ([a.longtr, "--bams", bam, "--fasta", a.reference, "--regions", cat / "longtr.bed",
                    "--tr-vcf", f"{prefix}.longtr.vcf.gz", "--lib-from-samp", "--min-mean-qual", 0],
                   f"{prefix}.longtr.vcf.gz"),
        "straglr": ([a.straglr, bam, a.reference, f"{prefix}.straglr", "--loci", cat / "straglr.bed",
                     "--genotype_in_size", "--sex", a.sex[0], "--nprocs", a.threads], f"{prefix}.straglr.vcf"),
        "strkit": ([a.strkit, "call", bam, "--ref", a.reference, "--loci", cat / "strkit.bed", "--respect-ref",
                    "--sex-chr", "XX" if a.sex == "female" else "XY", "--seed", 1, "--processes", a.threads,
                    "--no-tsv", "--vcf", f"{prefix}.strkit.vcf"], f"{prefix}.strkit.vcf"),
        "trgt": ([a.trgt, "--genome", a.reference, "--reads", bam, "--repeats", bed, "--output-prefix",
                  f"{prefix}.trgt", "--karyotype", "XX" if a.sex == "female" else "XY", "--threads", a.threads],
                 f"{prefix}.trgt.vcf.gz"),
    }[a.caller]
    r = subprocess.run([str(x) for x in argv], capture_output=True, text=True)
    if r.returncode or "panicked" in r.stderr:  # a TRGT worker panic drops the locus but exits 0
        sys.exit(f"bench: {a.caller} failed on {bam}:\n{r.stderr.strip()[-1000:]}")
    if a.caller == "expansionhunter":
        return records(out)
    text = gzip.open(out, "rt").read() if out.endswith(".gz") else Path(out).read_text()
    motifs = ({ln.split("\t")[4]: ln.split("\t")[3] for ln in bed.read_text().splitlines()}
              if a.caller in ("longtr", "straglr") else None)
    return lr_records(text, a.caller, motifs)


def counts(text):
    """'10/38' -> [10, 38]; '.' or missing -> None."""
    return None if text in (None, "", ".") else sorted(int(x) for x in text.split("/"))


def segment_truth(haps):
    """truth.json rows -> {"<locus>_<segment id>": sorted units}, the join for per-segment
    ExpansionHunter VariantIds (docs/outputs.md). Per copy only the largest-fraction component,
    as in truth.vcf."""
    main = {}
    for h in haps:
        k = (h["locus"], h["copy"])
        if k not in main or h["fraction"] > main[k]["fraction"]:
            main[k] = h
    out = {}
    for h in main.values():
        for seg in h["segments"]:
            if seg["repeat"]:
                out.setdefault(f"{h['locus']}_{seg['id']}", []).append(seg["units"])
    return {k: sorted(v) for k, v in out.items()}


def compare(truth, called, segments=None):
    """Rows for each truth locus (called may lack it: no call). A locus called per segment
    (VariantIds `<locus>_<segment>` with truth in `segments`) gets one row per segment instead.
    Pure: no files or tools."""
    rows = []
    for key, (chrom, pos, info, fmt) in sorted(truth.items()):
        per_seg = sorted(k for k in called if k.startswith(key + "_") and k in (segments or {}))
        if key not in called and per_seg:
            for k in per_seg:
                c, t = counts(called[k][3].get("REPCN")), segments[k]
                ok = c is not None and len(c) == len(t)
                rows.append({"locus": k, "chrom": called[k][0], "pos": called[k][1],
                             "truth_repcn": "/".join(map(str, t)), "al_units": "/".join(map(str, t)),
                             "truth_al_bp": ".", "eh_repcn": "/".join(map(str, c)) if c else ".",
                             "eh_repci": called[k][3].get("REPCI", "."),
                             "exact": int(ok and c == t), "exact_al_units": int(ok and c == t),
                             "abs_err": sum(abs(x - y) for x, y in zip(t, c)) if ok else "NA"})
            continue
        motif = info["MOTIFS"].split(",")[0]
        al = [int(x) for x in fmt["AL"].split(",")]
        t = counts(fmt["REPCN"])
        u = sorted(round(x / len(motif)) for x in al)
        c = counts(called[key][3].get("REPCN")) if key in called else None
        ok = c is not None and len(c) == len(t)
        rows.append({"locus": key, "chrom": chrom, "pos": pos, "truth_repcn": fmt["REPCN"],
                     "al_units": "/".join(map(str, u)), "truth_al_bp": fmt["AL"].replace(",", "/"),
                     "eh_repcn": "/".join(map(str, c)) if c else ".",
                     "eh_repci": called[key][3].get("REPCI", ".") if key in called else ".",
                     "exact": int(ok and c == t), "exact_al_units": int(ok and c == u),
                     "abs_err": sum(abs(x - y) for x, y in zip(t, c)) if ok else "NA"})
    return rows


def run_dirs(paths):
    """Run dirs, expanding a sweep dir (sweep.tsv) into its children in index order."""
    for p in map(Path, paths):
        if (p / "sweep.tsv").exists():
            lines = (p / "sweep.tsv").read_text().splitlines()
            col = lines[0].split("\t").index("out_dir")
            yield from (p / ln.split("\t")[col] for ln in lines[1:])
        elif (p / "truth.vcf").exists():
            yield p
        else:
            sys.exit(f"bench: {p} is neither a run dir (truth.vcf) nor a sweep dir (sweep.tsv)")


def call(a):
    rows = []
    for d in run_dirs(a.runs):
        bams = sorted((d / "reads").glob("*.bam"))
        if a.caller == "trgt":  # a HiFi caller; the rq tag it needs is only meaningful for ccs reads
            bams = [b for b in bams if "hifi" in b.name]
        if not bams:
            sys.exit(f"bench: {d}/reads has no BAM; the library needs `align = {{ <adapter> = \"bwa_mem\" }}`")
        truth = records(d / "truth.vcf")
        segments = segment_truth(json.loads((d / "truth.json").read_text()))
        for bam in bams:
            prefix = d / "bench" / bam.stem
            prefix.parent.mkdir(exist_ok=True)
            for row in compare(truth, run_caller(a, bam, d, prefix), segments):
                rows.append({"run": str(d), "bam": bam.name, **row})
    text = "\t".join(COLS) + "\n" + "".join("\t".join(str(r[c]) for c in COLS) + "\n" for r in rows)
    Path(a.tsv).write_text(text) if a.tsv else sys.stdout.write(text)


def summary(a):
    per = {}
    for t in a.tsvs:
        lines = Path(t).read_text().splitlines()
        hdr = lines[0].split("\t")
        for ln in lines[1:]:
            r = dict(zip(hdr, ln.split("\t")))
            per.setdefault(r["locus"], []).append(r)
    print("locus\truns\texact\texact_rate\texact_al_units_rate\tmean_abs_err\tno_call")
    for k, rs in sorted(per.items()):
        errs = [int(r["abs_err"]) for r in rs if r["abs_err"] != "NA"]
        ex, exu = sum(int(r["exact"]) for r in rs), sum(int(r["exact_al_units"]) for r in rs)
        print(f"{k}\t{len(rs)}\t{ex}\t{ex / len(rs):.2f}\t{exu / len(rs):.2f}\t"
              f"{sum(errs) / len(errs) if errs else float('nan'):.1f}\t{len(rs) - len(errs)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("config", help="write a swept run config for one pack")
    c.add_argument("pack")
    c.add_argument("--build", required=True)
    c.add_argument("--fasta", required=True)
    c.add_argument("--out", required=True, help="run.toml to write")
    c.add_argument("--out-dir", help="the run's out_dir (default: out/ next to the config)")
    c.add_argument("--align", choices=["region", "genome"], default="region")
    c.add_argument("--coverage", type=float, default=30.0)
    c.add_argument("--reads", choices=sorted(LIBRARY), default="short")
    c.add_argument("--flank", type=int, default=2000)
    c.add_argument("--seed", type=int, default=1)
    c.add_argument("--threads", type=int, default=4)
    k = sub.add_parser("call", help="run a caller on run/sweep dirs and compare with truth.vcf")
    k.add_argument("runs", nargs="+")
    k.add_argument("--reference", required=True, help="the genome FASTA the BAMs are aligned to")
    k.add_argument("--tsv", help="output TSV (default stdout)")
    k.add_argument("--caller", default="expansionhunter", choices=["expansionhunter", "longtr", "straglr", "strkit", "trgt"])
    k.add_argument("--expansionhunter", default="ExpansionHunter")
    k.add_argument("--longtr", default="LongTR")
    k.add_argument("--straglr", default="straglr.py")
    k.add_argument("--strkit", default="strkit")
    k.add_argument("--trgt", default="trgt")
    k.add_argument("--sex", default="female", choices=["female", "male"])
    k.add_argument("--threads", type=int, default=4)
    s = sub.add_parser("summary", help="per-locus exact-match rate and mean abs error over call TSVs")
    s.add_argument("tsvs", nargs="+")
    a = ap.parse_args()
    {"config": config, "call": call, "summary": summary}[a.cmd](a)


if __name__ == "__main__":
    main()
