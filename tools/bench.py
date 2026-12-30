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
compared as unphased multisets against the truth the caller reports in (#87): truth REPCN for REPCN_CALLERS
(ExpansionHunter, tralala_pack), else `al_units`, each allele's length in bp / primary motif length: what a pure
`(motif)*` over the whole interval holds, the count every other caller reports. `exact` = the sorted truth == the
sorted call, `abs_err` = sum of |truth - call| over the sorted alleles; `exact_al_units` always uses `al_units`.
Per-segment EH calls (`<locus>_<segment>`, IUPAC motifs for multi-unit chains) are compared to truth.json segment units.
`call --caller longtr|straglr|strkit|trgt` runs a long-read caller instead (`config --reads long`: PBSIM3 HiFi
and ONT reads, minimap2) with the run's catalogs/<caller>.bed. These callers report allele lengths, turned
into units of the catalogue motif (LongTR: interval + GB, straglr: RB, strkit: MC, TRGT: AL) and compared the
same way; `al_units` is the matching truth. TRGT (v0.5.0, the last BSD-style release) runs on HiFi BAMs only.
`call --caller vamos|treat|nanorepeat|tandem_genotypes|strdust` (tools/callers_long.py) writes each tool's own
catalogue from the run's catalogs/ and scores the same way; vamos adds `comp_acc` (per-unit composition); expansionhunter adds `filter` (VCF FILTER: PASS or LowDepth).
Tolerant columns (same truth as `exact`): `within1` (every sorted allele within 1 unit of truth), `within5pct`/`within10pct`
(within max(1 unit, 5 %/10 % of truth)), `signed_err` (sum of call - truth), `ci_contains` (ExpansionHunter: every
truth allele inside REPCI; empty for other callers), `stratum` (the locus's longer truth allele in bp, binned).
`call --caller gangstr|hipstr|strling|ehdn|scattr|advntr` runs a short-read caller (tools/callers_short.py has
the catalogue conversions; tools/diverse.py the `diverse` set).
`config --reads short-reseq --reseq-profile P.reseq` simulates with ReSeq2 (P.reseq + P.reseq.ipf) and writes an
adapters copy next to the run config; `--snps-per-kb X` adds random flank SNPs (`[emit] snps`).
`call --background BG.bam` spikes each BAM into a real background first (tools/spike.py: BG reads in the
simulated windows removed by name, simulated reads merged in); simulate at BG's depth (`config --coverage X`).
Every row also carries the call's cost and provenance (PROV_COLS): wall_s, cpu_s (the BAM's caller run) and
max_rss_mb (largest child process so far), caller_sha (sha256 of the caller executable, 12 hex), harness / sim /
packs (env BENCH_HARNESS, BENCH_SIM, BENCH_PACKS: commits), the run seed and the SLURM job. `--assay amplicon`
lifts the tralala caller's long-read cap (--max-long-reads 0).
`summary` aggregates rows per locus (or `--by stratum`): runs, exact-match and tolerant rates, mean abs_err.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
import callers_long  # noqa: E402
import callers_short  # noqa: E402
import spike  # noqa: E402

COLS = ["run", "bam", "locus", "chrom", "pos", "truth_repcn", "al_units", "truth_al_bp", "eh_repcn", "eh_repci",
        "exact", "exact_al_units", "abs_err", "within1", "within5pct", "within10pct", "signed_err", "ci_contains",
        "stratum"]
PROV_COLS = ["wall_s", "cpu_s", "max_rss_mb", "caller_sha", "harness", "sim", "packs", "seed", "job"]
REPCN_CALLERS = {"expansionhunter", "tralala_pack"}  # report the pack's counted units; the rest report al_units
# Longer truth allele (bp): fits a 150 bp read with flank, about one read, about one fragment, longer.
STRATA = [(100, "<=100"), (150, "101-150"), (300, "151-300"), (1000, "301-1000"), (float("inf"), ">1000")]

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


# `config --reads`: short = native_basic paired 150 bp + bwa_mem; short-wide = the same with realistic template
# lengths (native_illumina_pcrfree); long = PBSIM3 HiFi and ONT + minimap2
# (one BAM each). The PBSIM3 adapters need their model paths set (`--adapters` copy, docs/adapters.md).
LIBRARY = {"short": 'adapters = ["native_basic"]\nalign    = { native_basic = "bwa_mem" }',
           "long": 'adapters = ["pbsim3_hifi", "pbsim3_ont"]\n'
                   'align    = { pbsim3_hifi = "minimap2_hifi", pbsim3_ont = "minimap2_ont" }',
           # ReSeq2 2 x 150 bp: `config --reseq-profile` writes the profile paths into an adapters copy.
           # ReSeq2 writes unflagged exact-duplicate families (docs/adapters.md): mark them as a real pipeline does
           "short-reseq": 'adapters = ["reseq2"]\nalign    = { reseq2 = "bwa_mem_markdup" }',
           # native 2 x 151 bp with real-library template lengths (lognormal, HG002 NovaSeq PCR-free: mean 411,
           # sd 177): native_basic's 400 +- 50 hides insert-sizing bias at alleles longer than a read (caller ws-29)
           "short-wide": 'adapters = ["native_illumina_pcrfree"]\nalign    = { native_illumina_pcrfree = "bwa_mem" }'}
ADAPTERS = Path(__file__).resolve().parent.parent / "adapters"


def reseq_adapters(profile, dest):
    """Copy adapters/ to dest with reseq2's params set to profile and profile + '.ipf' (both must exist). read_len
    stays the shipped 151 (NovaSeq); docs/adapters.md says why that is safe for profiles up to 151 bp."""
    prof = Path(profile).resolve()
    for f in (prof, Path(f"{prof}.ipf")):
        if not f.is_file():
            sys.exit(f"bench: ReSeq2 profile file {f} not found (need the .reseq and its .ipf next to it)")
    shutil.copytree(ADAPTERS, dest, dirs_exist_ok=True)
    toml = dest / "reseq2.toml"
    keep = re.search(r'read_len = "\d+"', toml.read_text())  # read_len_param needs it
    if not keep:
        sys.exit(f"bench: {toml} has no read_len param")
    line = f"params = {{ stats = {json.dumps(str(prof))}, ipf = {json.dumps(f'{prof}.ipf')}, {keep[0]} }}"
    text, n = re.subn(r"(?m)^params\s*=.*$", lambda _: line, toml.read_text())  # lambda: no \ escapes
    if n != 1:
        sys.exit(f"bench: {toml} has {n} params lines, expected 1")
    toml.write_text(text)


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
    if (a.reads == "short-reseq") != bool(a.reseq_profile):
        sys.exit("bench: --reseq-profile goes with --reads short-reseq, and short-reseq needs it")
    if a.snps_per_kb < 0:
        sys.exit("bench: --snps-per-kb must be >= 0")
    out.parent.mkdir(parents=True, exist_ok=True)
    if a.reseq_profile:
        reseq_adapters(a.reseq_profile, out.parent / "adapters")
        print(f"bench: ReSeq2 adapters in {out.parent / 'adapters'} (tralala simulate --adapters ...)")
    text = RUN.format(seed=a.seed, out=Path(a.out_dir or out.parent / "out").resolve(), threads=a.threads,
                      build=a.build, fasta=os.path.abspath(a.fasta),
                      align=a.align or ("genome" if a.reads == "long" else "region"),
                      pack=Path(a.pack).resolve(), flank=a.flank or (25000 if a.reads == "long" else 2000), coverage=a.coverage,
                      library=LIBRARY[a.reads], seg=seg, values=", ".join(map(str, vals)))
    if a.snps_per_kb:  # 0 leaves the config byte-identical to before
        text += f'\n[emit]\nsnps = {{ random_per_kb = {a.snps_per_kb}, region = "flanks" }}\n'
    out.write_text(text)
    print(f"{out}: {pack['id']} {seg} = {vals}")


def field(fmt, info, key, default="."):
    """Read a per-sample VCF field from FORMAT first (VCFv4.5), falling back to INFO (VCFv4.2)."""
    val = fmt.get(key)
    if val not in (None, "", "."):
        return val
    val = info.get(key)
    return default if val in (None, "", ".") else val


def records(vcf):
    """VCF records with an ID-like key (INFO TRID or REPID) -> {id: (chrom, pos, info dict, format dict + FILTER)}."""
    out = {}
    for line in Path(vcf).read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        key = info.get("TRID") or info.get("REPID")
        if key:  # flank SNP records have none
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            flt = fmt.get("FT") if fmt.get("FT") not in (None, "", ".") else f[6]
            out[key] = (f[0], f[1], info, {**fmt, "FILTER": flt})
    return out


def lr_records(text, caller, motifs=None, haploid=lambda chrom: False):
    """A long-read caller's VCF text -> {locus id: (chrom, pos, {}, {"REPCN": "a/b"})}, units of the catalogue motif
    per GT allele; no genotype -> REPCN ".". `motifs`: id -> catalogue motif (LongTR: the first of its list; LongTR
    writes PERIOD=-1 for a motif list). LongTR: (END - START + 1 + GB) / motif length; straglr: RB (bp, ALT order;
    the ref allele is END - POS) / motif length, id in INFO LOCUS; strkit: MC (copies per GT allele); TRGT: AL (bp per
    GT allele) / length of the first INFO MOTIFS entry, id in INFO TRID, ALLR kept as REPCI. `haploid(chrom)`: straglr's
    lone GT allele there is the one allele (X in XY), elsewhere a homozygous call."""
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
            units = [(n + int(b)) / m for b in re.split("[|/]", fmt.get("GB", ".")) if b != "."]
        elif caller == "straglr":
            key, rb = info["LOCUS"], [int(x) for x in info.get("RB", "").split(",") if x]
            sizes = [int(info["END"]) - int(f[1])] + rb
            # straglr writes one GT allele when all reads fall in one cluster (seen: `0` for a 2-copy locus)
            units = [sizes[int(g)] / len(motifs[key]) for g in (gt * 2 if len(gt) == 1 and not haploid(f[0]) else gt)]
        elif caller == "trgt":
            key, m = info["TRID"], len(info["MOTIFS"].split(",")[0])
            units = [int(x) / m for x in fmt.get("AL", ".").split(",") if x != "."]
        else:
            key, units = f[2], [int(x) for x in fmt.get("MC", ".").split(",") if x != "."]
        cn = "/".join(str(round(u)) for u in units) if gt and units else "."
        out[key] = (f[0], f[1], {}, {"REPCN": cn, "REPCI": fmt.get("ALLR", ".")})
    return out


def run_caller(a, bam, d, prefix):
    """Run a.caller on one BAM with the run's catalogue -> parsed calls (records shape)."""
    if a.caller in callers_short.EXES:  # short-read callers (GangSTR, HipSTR, STRling, EHdn, ScatTR, adVNTR)
        return callers_short.run(a, bam, d, prefix)
    if a.caller in callers_long.CALLERS:  # vamos, TREAT, NanoRepeat, tandem-genotypes, STRdust
        return callers_long.run(a, bam, d, prefix)
    cat = d / "catalogs"
    bed = cat / f"{a.caller}.bed"
    if a.caller != "expansionhunter" and not bed.read_text().strip():
        return {}  # every locus skipped (patched build): strkit divides by zero on an empty catalogue
    # straglr 1.5.6 splits read names on ":" (rescue_missed_clipped); tralala's have three. TRGT drops every read
    # without an `rq` tag (even with --min-read-quality 0). tralala's HiFi BAMs carry ccs's rq (pbsim3_hifi +
    # minimap2_hifi -y); BAMs from before that get rq = 0.99, the pbccs --min-rq every read passed.
    fix = {"straglr": lambda ln: ln.partition("\t")[0].replace(":", "_") + "\t" + ln.partition("\t")[2],
           "trgt": lambda ln: ln if "\trq:f:" in ln else ln.rstrip("\n") + "\trq:f:0.99\n"}.get(a.caller)
    if fix:
        sam = subprocess.run(["samtools", "view", "-h", str(bam)], capture_output=True, text=True, check=True).stdout
        sam = [ln if ln[0] == "@" else fix(ln) for ln in sam.splitlines(keepends=True)]
        bam = f"{prefix}.{a.caller}.bam"
        subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input="".join(sam), text=True, check=True)
        subprocess.run(["samtools", "index", bam], check=True)
    argv, out = {
        "expansionhunter": ([a.expansionhunter, "--reads", bam, "--reference", a.reference,
                             "--variant-catalog", cat / "expansionhunter.json", "--output-prefix", prefix,
                             "--sex", a.sex, "--threads", a.threads], f"{prefix}.vcf"),
        # --min-mean-qual 0: PBSIM3 ONT qualities sit under LongTR's default 30 (half the reads dropped).
        "longtr": ([a.longtr, "--bams", bam, "--fasta", a.reference, "--regions", cat / "longtr.bed",
                    "--tr-vcf", f"{prefix}.longtr.vcf.gz", "--lib-from-samp", "--min-mean-qual", 0,
                    *(["--haploid-chrs", "chrX,chrY"] if a.sex == "male" else [])],  # else X in XY is diploid
                   f"{prefix}.longtr.vcf.gz"),
        "straglr": ([a.straglr, bam, a.reference, f"{prefix}.straglr", "--loci", straglr_loci(cat, prefix),
                     "--genotype_in_size", "--sex", a.sex[0], "--nprocs", a.threads], f"{prefix}.straglr.vcf"),
        "strkit": ([a.strkit, "call", bam, "--ref", a.reference, "--loci", cat / "strkit.bed", "--respect-ref",
                    "--sex-chr", "XX" if a.sex == "female" else "XY", "--seed", 1, "--processes", a.threads,
                    *callers_long.flank_opt(a, "--flank-size", 70), "--no-tsv", "--vcf", f"{prefix}.strkit.vcf"],
                   f"{prefix}.strkit.vcf"),
        "trgt": ([a.trgt, "--genome", a.reference, "--reads", bam, "--repeats", bed, "--output-prefix",
                  f"{prefix}.trgt", "--karyotype", "XX" if a.sex == "female" else "XY", "--threads", a.threads,
                  *callers_long.flank_opt(a, "--flank-len", 250)],
                 f"{prefix}.trgt.vcf.gz"),
    }[a.caller]
    r = subprocess.run([str(x) for x in argv], capture_output=True, text=True)
    if a.caller == "strkit" and r.returncode and "ZeroDivisionError" in r.stderr:
        return {}  # strkit 0.25.0 divides by the loci with reads: none has any -> every locus a no-call
    if r.returncode or "panicked" in r.stderr:  # a TRGT worker panic drops the locus but exits 0
        sys.exit(f"bench: {a.caller} failed on {bam}:\n{r.stderr.strip()[-1000:]}")
    if a.caller == "expansionhunter":
        return records(out)
    text = gzip.open(out, "rt").read() if out.endswith(".gz") else Path(out).read_text()
    motifs = ({ln.split("\t")[4]: ln.split("\t")[3] for ln in bed.read_text().splitlines()}
              if a.caller in ("longtr", "straglr") else None)
    return lr_records(text, a.caller, motifs, lambda c: callers_long.haploid(a, c))


def straglr_loci(cat, prefix):
    """catalogs/straglr.bed with every motif of the locus (longtr.bed's list, e.g. RFC1 AAGGG,AAAAG,ACAGG,...): straglr
    keeps only reads whose TRF motif matches one listed, and with the primary motif alone it drops GCN polyalanine,
    DM2 and RFC1 class reads. The first motif stays the primary (units)."""
    allm = {f[4]: f[3] for f in (ln.split("\t") for ln in (cat / "longtr.bed").read_text().splitlines())}
    out = Path(f"{prefix}.straglr.loci.bed")
    out.write_text("".join("\t".join([*f[:3], allm.get(f[4], f[3]), *f[4:]]) + "\n"
                           for f in (ln.split("\t") for ln in (cat / "straglr.bed").read_text().splitlines())))
    return out


def counts(text):
    """'10/38' -> [10, 38]; '.', missing or any allele missing ('./.', '12/.') -> None (no call)."""
    parts = [] if text in (None, "", ".") else text.split("/")
    return None if not parts or "." in parts else sorted(int(x) for x in parts)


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


def stratum(bp):
    """Longer truth allele in bp -> its STRATA label."""
    return next(label for top, label in STRATA if bp <= top)


def paired_ci(fmt):
    """REPCI reordered to sorted-REPCN order, so each allele keeps its own interval ('20/15', '10-30/14-16' ->
    '14-16/10-30'); None or '.' when absent or not parseable."""
    ci, cn = fmt.get("REPCI"), fmt.get("REPCN", "")
    try:
        pairs = sorted(zip((int(x) for x in cn.split("/")), ci.split("/"), strict=True))
    except (AttributeError, ValueError):
        return ci
    return "/".join(i for _, i in pairs)


def tolerant(t, c, ci=None):
    """Tolerant metrics for sorted truth t and sorted call c (None: no call). ci: ExpansionHunter REPCI text
    ('10-12/38-45') or None for callers without one -> ci_contains ''."""
    ok = c is not None and len(c) == len(t)
    within = lambda p: int(ok and all(abs(x - y) <= max(1, p * y) for x, y in zip(c, t)))
    out = {"within1": within(0), "within5pct": within(0.05), "within10pct": within(0.10),
           "signed_err": sum(x - y for x, y in zip(c, t)) if ok else "NA", "ci_contains": ""}
    if c is not None and ci is not None and ci not in ("", "."):  # a no-call may carry REPCI './.'
        iv = [tuple(int(x) for x in s.split("-")) for s in ci.split("/")]  # in sorted-call order (paired_ci)
        out["ci_contains"] = int(len(iv) == len(t) and all(lo <= x <= hi for x, (lo, hi) in zip(t, iv)))
    return out


def compare(truth, called, segments=None, ci=True, repcn=True):
    """Rows for each truth locus (called may lack it: no call). A locus called per segment
    (VariantIds `<locus>_<segment>` with truth in `segments`) gets one row per segment instead, with the
    locus's stratum. ci: REPCI holds unit intervals (ExpansionHunter). repcn: score against truth REPCN, else
    al_units (#87). Pure: no files or tools."""
    rows = []
    for key, (chrom, pos, info, fmt) in sorted(truth.items()):
        band = stratum(max(int(x) for x in fmt["AL"].split(",")))
        rci = lambda k: paired_ci(called[k][3]) if ci and k in called else None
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
                             "abs_err": sum(abs(x - y) for x, y in zip(t, c)) if ok else "NA",
                             **tolerant(t, c, rci(k)), "stratum": band})
            continue
        motif = info["MOTIFS"].split(",")[0]
        al = [int(x) for x in fmt["AL"].split(",")]
        t = counts(fmt["REPCN"])
        u = sorted(round(x / len(motif)) for x in al)
        c = counts(called[key][3].get("REPCN")) if key in called else None
        ok = c is not None and len(c) == len(t)
        ref = t if repcn else u
        rows.append({"locus": key, "chrom": chrom, "pos": pos, "truth_repcn": fmt["REPCN"],
                     "al_units": "/".join(map(str, u)), "truth_al_bp": fmt["AL"].replace(",", "/"),
                     "eh_repcn": "/".join(map(str, c)) if c else ".",
                     "eh_repci": called[key][3].get("REPCI", ".") if key in called else ".",
                     "exact": int(ok and c == ref), "exact_al_units": int(ok and c == u),
                     "abs_err": sum(abs(x - y) for x, y in zip(ref, c)) if ok else "NA",
                     **tolerant(ref, c, rci(key)), "stratum": band,
                     "truth_mc": fmt.get("MC", "."), "truth_motifs": info["MOTIFS"],
                     "truth_mosaic": field(fmt, info, "MOSAIC_REPCN", ".")})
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


def caller_sha(a):
    """sha256 (12 hex) of the caller's executable as PATH resolves it; NA when it cannot be found."""
    exe = getattr(a, {"tralala_pack": "tralala_caller"}.get(a.caller, a.caller), None)
    path = exe and shutil.which(str(exe), path=":".join(p for p in (getattr(a, "tool_path", None),
                                                                     os.environ.get("PATH", "")) if p))
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:12] if path else "NA"


def prov(a, d, sha):
    """The provenance columns of one run dir (cost columns are added per BAM)."""
    env = os.environ.get
    job = (f"{env('SLURM_ARRAY_JOB_ID')}_{env('SLURM_ARRAY_TASK_ID')}" if env("SLURM_ARRAY_JOB_ID")
           else env("SLURM_JOB_ID", "NA"))
    seed = json.loads((d / "provenance.json").read_text()).get("seed", "NA") if (d / "provenance.json").exists() else "NA"
    return {"caller_sha": sha, "harness": env("BENCH_HARNESS", "NA"), "sim": env("BENCH_SIM", "NA"),
            "packs": env("BENCH_PACKS", "NA"), "seed": seed, "job": job}


def cost(t0, cpu0):
    """Wall and child CPU seconds since (t0, cpu0), and the largest child's RSS so far (MB).
    ponytail: RUSAGE_CHILDREN maxrss never resets, so a run dir's second BAM reports max(first, second);
    upgrade: one bench call per BAM, or wait4 per tool."""
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {"wall_s": f"{time.monotonic() - t0:.1f}", "cpu_s": f"{r.ru_utime + r.ru_stime - cpu0:.1f}",
            "max_rss_mb": f"{r.ru_maxrss / 1024:.0f}"}


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def call(a):
    if a.background_extra and not a.background:
        sys.exit("bench: --background-extra needs --background")
    rows, sha = [], caller_sha(a)
    for d in run_dirs(a.runs):
        bams = [Path(a.real)] if a.real else sorted((d / "reads").glob("*.bam"))
        if a.caller == "trgt":  # a HiFi caller; the rq tag it needs is only meaningful for ccs reads
            bams = [b for b in bams if "hifi" in b.name]
        if not bams:
            sys.exit(f"bench: {d}/reads has no BAM; the library needs `align = {{ <adapter> = \"<aligner>\" }}` (e.g. bwa_mem_markdup)")
        truth = records(d / "truth.vcf")
        segments = segment_truth(json.loads((d / "truth.json").read_text()))
        for bam in bams:
            prefix = d / "bench" / (("real." if a.real else "") + bam.stem + (".spike" if a.background else "")
                                    + (f".{a.tag}" if a.tag else ""))
            prefix.parent.mkdir(exist_ok=True)
            a.read_flank, a.read_depth = (None, 0) if a.real else callers_long.read_flank(bam, d)
            reads = (spike.spike(d, bam, a.background, a.reference, prefix, a.threads, truth, a.background_extra)
                     if a.background else bam)
            t0, cpu0 = time.monotonic(), child_cpu()
            called = run_caller(a, reads, d, prefix)
            res = {**cost(t0, cpu0), **prov(a, d, sha)}
            for row in compare(truth, called, segments, ci=a.caller in {"expansionhunter", *callers_short.CI},
                               repcn=a.caller in REPCN_CALLERS):
                rows.append({"run": str(d), "bam": bam.name, **row, **callers_long.extra(a.caller, called, row), **res})
    cols = COLS + callers_long.EXTRA_COLS.get(a.caller, []) + PROV_COLS
    text = "\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in rows)
    Path(a.tsv).write_text(text) if a.tsv else sys.stdout.write(text)


def summary(a):
    per = {}
    for t in a.tsvs:
        lines = Path(t).read_text().splitlines()
        hdr = lines[0].split("\t")
        if a.by not in hdr:
            sys.exit(f"bench: {t} has no {a.by} column (written by an older bench.py; rerun `call`)")
        for ln in lines[1:]:
            r = dict(zip(hdr, ln.split("\t")))
            per.setdefault(r[a.by], []).append(r)
    order = [s for _, s in STRATA] if a.by == "stratum" else sorted(per)
    # Tolerant rates are NA for rows from TSVs written before those columns existed.
    rate = lambda rs, c: f"{sum(int(r[c]) for r in rs) / len(rs):.2f}" if all(c in r for r in rs) else "NA"
    print(f"{a.by}\truns\texact\texact_rate\texact_al_units_rate\tmean_abs_err\tno_call\twithin1_rate\twithin10pct_rate")
    for k in (k for k in order if k in per):
        rs = per[k]
        errs = [int(r["abs_err"]) for r in rs if r["abs_err"] != "NA"]
        ex = sum(int(r["exact"]) for r in rs)
        print(f"{k}\t{len(rs)}\t{ex}\t{rate(rs, 'exact')}\t{rate(rs, 'exact_al_units')}\t"
              f"{sum(errs) / len(errs) if errs else float('nan'):.1f}\t{len(rs) - len(errs)}\t"
              f"{rate(rs, 'within1')}\t{rate(rs, 'within10pct')}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("config", help="write a swept run config for one pack")
    c.add_argument("pack")
    c.add_argument("--build", required=True)
    c.add_argument("--fasta", required=True)
    c.add_argument("--out", required=True, help="run.toml to write")
    c.add_argument("--out-dir", help="the run's out_dir (default: out/ next to the config)")
    c.add_argument("--align", choices=["region", "genome"],
                   help="default region; genome for --reads long (long reads span far past a region)")
    c.add_argument("--coverage", type=float, default=30.0)
    c.add_argument("--reads", choices=sorted(LIBRARY), default="short")
    # Long reads must not be clipped at the simulated window: real Revio HiFi has mean 16.7 kb, p90 23 kb
    # (HG002, 2026-11-13), and a 2 kb flank gave 93 % of reads a fixed start/end (real: 2 %).
    c.add_argument("--flank", type=int, help="flank bp each side (default 2000; 25000 for --reads long)")
    c.add_argument("--seed", type=int, default=1)
    c.add_argument("--threads", type=int, default=4)
    c.add_argument("--reseq-profile", help="ReSeq2 .reseq profile for --reads short-reseq (its .ipf next to it)")
    c.add_argument("--snps-per-kb", type=float, default=0.0, help="random flank SNPs per kb ([emit] snps; 0 = off)")
    k = sub.add_parser("call", help="run a caller on run/sweep dirs and compare with truth.vcf")
    k.add_argument("runs", nargs="+")
    k.add_argument("--reference", required=True, help="the genome FASTA the BAMs are aligned to")
    k.add_argument("--tsv", help="output TSV (default stdout)")
    k.add_argument("--caller", default="expansionhunter",
                   choices=["expansionhunter", "longtr", "straglr", "strkit", "trgt",
                            *callers_short.EXES, *callers_long.CALLERS])
    k.add_argument("--expansionhunter", default="ExpansionHunter")
    k.add_argument("--longtr", default="LongTR")
    k.add_argument("--straglr", default="straglr.py")
    k.add_argument("--strkit", default="strkit")
    k.add_argument("--trgt", default="trgt")
    for name, exe in callers_short.EXES.items():
        k.add_argument(f"--{name}", default=exe)
    callers_long.add_args(k)
    k.add_argument("--sex", default="female", choices=["female", "male"])
    k.add_argument("--real", help="genotype this real BAM/CRAM instead of reads/*.bam (twin runs, tools/twin.py)")
    k.add_argument("--background", help="real BAM/CRAM (same reference) to spike the simulated reads into (spike.py)")
    k.add_argument("--background-extra", help="with --background: BED of regions copied whole (sink tracts, chrM, "
                   "pileups) plus the background around every outside mate (spike.py), for mate-rescuing callers")
    k.add_argument("--threads", type=int, default=4)
    k.add_argument("--tag", help="arm tag: keeps this arm's work files apart (bench/<bam>.<tag>.*), so arms of one "
                   "caller may run at the same time on one run dir")
    k.add_argument("--assay", default="wgs", choices=["wgs", "amplicon", "capture", "cas9"],
                   help="the library kind (amplicon: no long-read cap for the tralala caller)")
    s = sub.add_parser("summary", help="per-locus (or per-stratum) match rates and mean abs error over call TSVs")
    s.add_argument("tsvs", nargs="+")
    s.add_argument("--by", choices=["locus", "stratum"], default="locus")
    a = ap.parse_args()
    {"config": config, "call": call, "summary": summary}[a.cmd](a)


if __name__ == "__main__":
    main()
