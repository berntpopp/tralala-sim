"""More long-read callers for tools/bench.py (`call --caller vamos|treat|nanorepeat|tandem_genotypes|strdust`).

Each writes its own catalogue from the run's catalogs/ (pack interval and motifs as tralala emits them, no
truth) into <run>/bench/, runs on one BAM and returns calls in bench.records shape, `REPCN` in units of the
primary motif over the whole interval (compared with truth `al_units` by bench.compare). Conversions:
- vamos 3.1.1: BED `chrom start0 end m1,m2,...` (-Z: 0-based) with every motif of catalogs/longtr.bed plus
  the sequences of the pack's fixed segments inside the interval (constant bases, cut from haplotypes.fa;
  without them vamos must spell e.g. PRNP's R1 out of octarepeat motifs). vamos phases on the HP tag or on
  flank SNVs, and tralala's flanks have none by default, so unphased it reports one allele. The BAM gets an
  oracle HP:i:<copy> from the read name (tll:<fp>:<locus>.c<copy>.<n>:<i>): vamos is scored as on perfectly
  phased reads. Allele = sum of its ALTANNO_H<n> motif lengths (bp) / primary motif length. `comp_acc`:
  per-unit composition accuracy against truth units (comp_acc below).
- TREAT (assembly mode, otter local assembly): BED `chrom start0 end id`; FORMAT GT_LEN is the allele bp + 1
  (TREAT counts the BED start base); units = (GT_LEN - 1) / primary motif length. TREAT runs its steps through
  os.system and exits 0 on failure, so a missing sample.vcf.gz is a hard error.
- NanoRepeat 1.8.3: BED `chrom start0 end primary` (one motif per locus; it sizes the whole interval in that
  motif); output columns 5-7 = allele count and sizes in motif units. -d hifi or ont_q20 by BAM name.
- tandem-genotypes 1.9.2: needs LAST alignments (MAF), not minimap2: per locus, a reference window of the
  interval +- --tg-margin, the BAM's reads in it (samtools fastq), lastdb -uNEAR, last-train, lastal |
  last-split, then tandem-genotypes -o2 on `win start-off end-off primary`. Columns 7-8 are copy-number changes
  against the reference interval: units = (end - start) / motif length + change.
- Amplicon reads end at the primers, often 25-120 bp past the repeat. read_flank() measures the aligned flank the
  reads leave and flank_opt() shrinks a caller's flank requirement to it (TRGT --flank-len 250, STRkit --flank-size
  70, tandem-genotypes --far 100); TREAT's otter skips loci over 200x (-omc), raised above the reads' depth. Not
  tunable: straglr 1.5.6 wants 50 aligned bp each side (tre.py single_neighbour_size); NanoRepeat maps its anchors
  to the reads with minimap2, which finds no anchor in a ~40 bp flank (a shorter --anchor_len lost C9, SCA17, SCA7).
- tralala caller (the Rust genotyper, github berntpopp/tralala; short and long reads): catalogs/trgt.bed with
  --catalog-format trgt, --sex XX|XY, --tech/--assay/--pcr auto, --max-long-reads 0 for `--assay amplicon` (no read
  cap on deep PCR products); TSV column al_bp = allele bp, comma-separated; `gq` kept.
- tralala_pack: the same caller on the packs the run was simulated from (-p, --packs DIR/<id>/pack.json, -b the
  truth build): its REPCN follows each pack's count_convention, so it is scored against truth REPCN (bench
  REPCN_CALLERS).
- Both tralala arms add `mc_exact` (MC per allele as {motif: units > 0} vs truth MC; the two motif orders differ)
  and the call's and truth's MC strings (`mc`, `truth_mc`).
- Both tralala arms add mosaic_repcn (the call's INFO MOSAIC_REPCN), truth_mosaic (truth.vcf INFO MOSAIC_REPCN; the
  caller arm shifted into allele units) and mosaic_hit: hit (within 1 unit), miss, fp (flag, no truth mosaic) or NA.
- STRdust 1.3.1 (the genotyper behind pathSTR): catalogs/trgt.bed as is, --unphased ward (no HP tags),
  --haploid chrX,chrY for --sex male; FORMAT FRB = full repeat length (bp) per allele.
"""
import gzip
import json
import os
import re
import subprocess
import sys
from pathlib import Path

CALLERS = ("vamos", "treat", "nanorepeat", "tandem_genotypes", "strdust", "tralala_caller", "tralala_pack")
MOSAIC_COLS = ["mosaic_repcn", "truth_mosaic", "mosaic_hit"]
MC_COLS = ["mc_exact", "mc_unknown", "mc", "truth_mc"]
EXTRA_COLS = {"vamos": ["comp_acc"], "expansionhunter": ["filter"], "tralala_caller": ["gq", "filter", *MC_COLS, *MOSAIC_COLS],
              "tralala_pack": ["gq", "filter", *MC_COLS, *MOSAIC_COLS]}


def add_args(k):
    k.add_argument("--vamos", default="vamos")
    k.add_argument("--treat", default="TREAT.py", help="TREAT.py; run with python3 from PATH (needs python3.6 there)")
    k.add_argument("--nanorepeat", default="nanoRepeat.py")
    k.add_argument("--tandem-genotypes", default="tandem-genotypes")
    k.add_argument("--strdust", default="STRdust")
    k.add_argument("--keep-read-cap", action="store_true",
                   help="tralala: keep the caller's default --max-long-reads even for --assay amplicon")
    k.add_argument("--tralala-cram", action="store_true",
                   help="tralala: pass a CRAM input as is (a caller built with CRAM support), not cut to a BAM")
    k.add_argument("--packs", help="tralala_pack: the pack dir(s) the runs were simulated from, colon-separated (<id>/pack.json)")
    k.add_argument("--tralala-caller", default="tralala", help="the tralala repeat caller binary")
    k.add_argument("--tool-path", default="", help="dirs prepended to PATH for these callers (LAST, otter, ...)")
    k.add_argument("--tg-margin", type=int, default=26000, help="tandem-genotypes window: interval +- this many bp")


def extra(caller, called, row):
    """Extra TSV columns for one compared row."""
    fmt = called.get(row["locus"], (None, None, {}, {}))[3]
    if caller == "vamos":
        return {"comp_acc": fmt.get("COMP_ACC", "NA")}
    if caller == "expansionhunter":  # PASS / LowDepth: EH PASS comparisons, not tralala-only (#157)
        return {"filter": fmt.get("FILTER", "NA")}
    if caller in ("tralala_caller", "tralala_pack"):
        return {"gq": fmt.get("GQ", "NA"), "filter": fmt.get("FILTER", "NA"), **mc(fmt, row),
                **mosaic(fmt, row, al_units=caller == "tralala_caller")}
    return {}


def mc(fmt, row):
    """Per-motif unit counts (MC) vs truth: mc_exact = 1 when each allele's {motif: units > 0} equals the truth's (both
    arms; the caller arm reads the TRGT catalogue's motifs, the same MOTIFS as truth.vcf), mc_unknown = 1 when the
    call says it cannot split (MC ".", or an allele "."; never counted as exact or as an error), plus both in one form
    ('29CTG/6CAT+52CTG': alleles sorted, motif-named, zero counts dropped) so they compare by eye."""
    called, truth = mc_alleles(fmt.get("MC", "."), fmt.get("MOTIFS", "")), mc_alleles(row["truth_mc"], row["truth_motifs"])
    show = lambda als: "/".join("+".join(f"{n}{m}" for m, n in a) or "0" for a in als) if als else "."  # noqa: E731
    raw = fmt.get("MC", ".") or "."
    called_any = fmt.get("REPCN", ".") not in (".", "")  # a no-call row also carries REPCN/MC, as "."
    unknown = int(called_any and "." in raw.split(","))  # a call whose MC (or an allele's) is ".": "don't know"
    return {"mc_exact": int(called is not None and called == truth), "mc_unknown": unknown,
            "mc": show(called), "truth_mc": show(truth)}


def mosaic(fmt, row, al_units):
    """Mosaic flag columns: the call's INFO MOSAIC_REPCN, the truth's (truth.vcf INFO MOSAIC_REPCN, counted units)
    and mosaic_hit: hit (some call within 1 unit of some truth component), miss (truth mosaic, no such call), fp (a
    flag on a locus without a truth mosaic), NA (neither). al_units: the caller arm is scored in allele units, so the
    truth components shift by either GT allele's al_units - REPCN offset (e.g. HTT's uncounted CAA CAG)."""
    num = lambda s: [int(x) for x in str(s).split(",") if x.lstrip("-").isdigit()]  # noqa: E731
    called, truth = num(fmt.get("MOSAIC_REPCN", ".")), num(row.get("truth_mosaic", "."))
    shifts = [0]
    if al_units and truth:  # the component's parent allele is unknown: accept either allele's offset
        u, t = num(row["al_units"].replace("/", ",")), num(row["truth_repcn"].replace("/", ","))
        shifts = sorted({a - b for a, b in zip(sorted(u), sorted(t))}, reverse=True) if u and len(u) == len(t) else [0]
    hit = ("hit" if any(abs(c - x - o) <= 1 for c in called for x in truth for o in shifts) else "miss") if truth else (
        "fp" if called else "NA")
    truth = [x + shifts[0] for x in truth]  # shown in the long allele's units
    return {"mosaic_repcn": ",".join(map(str, called)) or ".", "truth_mosaic": ",".join(map(str, truth)) or ".",
            "mosaic_hit": hit}


def mc_alleles(mc, motifs):
    """MC ('29_0,52_6', motifs 'CTG,CAT') -> sorted alleles as sorted (motif, units > 0) tuples; None if absent."""
    if mc in ("", ".") or not motifs or "." in mc.split(","):  # "." (or a "." allele): the caller cannot split
        return None
    ms = motifs.split(",")
    return sorted(tuple(sorted((m, int(n)) for m, n in zip(ms, al.split("_"), strict=True) if int(n)))
                  for al in mc.split(","))


def loci(d):
    """[(id, chrom, start0, end, primary motif, [all motifs])] from the run's straglr.bed and longtr.bed."""
    cat = Path(d) / "catalogs"
    allm = {f[4]: f[3].split(",") for f in (ln.split("\t") for ln in (cat / "longtr.bed").read_text().splitlines())}
    return [(f[4], f[0], int(f[1]), int(f[2]), f[3], allm[f[4]])
            for f in (ln.split("\t") for ln in (cat / "straglr.bed").read_text().splitlines())]


def rec(chrom, start0, units, hap=False):
    """One call in bench.records shape. hap (a haploid locus, X in XY): two equal alleles are one; vamos (no ploidy
    option, oracle HP puts every read on copy 1), TREAT (-p 1 does not reach assembly mode) and tandem-genotypes
    always report two."""
    if hap and len(units) == 2 and round(units[0]) == round(units[1]):
        units = units[:1]
    return (chrom, str(start0), {}, {"REPCN": "/".join(str(round(u)) for u in units) if units else ".", "REPCI": "."})


def sh(argv, a, **kw):
    """Run a tool; non-zero exit is a hard error with its stderr tail."""
    env = dict(os.environ, PATH=":".join(p for p in (a.tool_path, os.environ.get("PATH", "")) if p))
    r = subprocess.run([str(x) for x in argv], capture_output=True, text=True, env=env, **kw)
    if r.returncode:
        sys.exit(f"bench: {argv[0]} failed:\n{r.stderr.strip()[-1500:]}")
    return r.stdout


def aligned_flank(start0, end, alns):
    """Median over reads of the smaller aligned flank (bp) around [start0, end); alns = [(pos1, cigar)] of primary
    alignments. Negative when the reads end inside the interval (clipped at an expansion). None without reads."""
    m = sorted(min(start0 - (p - 1), p - 1 + sum(map(int, re.findall(r"(\d+)[MDN=X]", c))) - end)
               for p, c in alns)
    return m[len(m) // 2] if m else None


def read_flank(bam, d):
    """(smallest aligned flank over the run's loci, most reads over one locus) of a BAM; flank None without reads."""
    flank, depth = None, 0
    for ln in (Path(d) / "catalogs" / "longtr.bed").read_text().splitlines():
        c, s, e = ln.split("\t")[:3]
        sam = subprocess.run(["samtools", "view", "-F", "0x904", str(bam), f"{c}:{int(s) + 1}-{e}"],
                             capture_output=True, text=True, check=True).stdout
        alns = [(int(f[3]), f[5]) for f in (x.split("\t") for x in sam.splitlines())]
        f = aligned_flank(int(s), int(e), alns)
        flank = f if flank is None or (f is not None and f < flank) else flank
        depth = max(depth, len(alns))
    return flank, depth


def flank_opt(a, opt, default):
    """[opt, n]: a caller's flank requirement lowered to 10 bp under the reads' aligned flank (a.read_flank, set per
    BAM by bench.call), at least 10; [] when its default already fits (WGS, Cas9)."""
    f = getattr(a, "read_flank", None)
    n = None if f is None else max(10, f - 10)
    return [] if n is None or n >= default else [opt, n]


def haploid(a, chrom):
    return a.sex == "male" and chrom in ("chrX", "chrY", "X", "Y")


def run(a, bam, d, prefix):
    out = Path(f"{prefix}.{a.caller}")
    out.mkdir(parents=True, exist_ok=True)
    ls = loci(d)
    if not ls:
        return {}  # every locus skipped (patched build)
    return {"vamos": vamos, "treat": treat, "nanorepeat": nanorepeat, "tandem_genotypes": tandem_genotypes,
            "strdust": strdust, "tralala_caller": tralala_caller, "tralala_pack": tralala_pack}[a.caller](
        a, bam, Path(d), out, ls)


def vcf_rows(text):
    for line in text.splitlines():
        if not line.startswith("#"):
            f = line.split("\t")
            yield f, dict(kv.partition("=")[::2] for kv in f[7].split(";")), dict(zip(f[8].split(":"), f[9].split(":")))


def hp_tag(line):
    """A SAM line with HP:i:<copy> added from its tralala read name (tll:<fp>:<locus>.c<copy>.<n>:<i>)."""
    m = None if line[0] == "@" else re.search(r":[^:]*\.c(\d+)\.\d+:", line.split("\t", 1)[0] + ":")
    return line + f"\tHP:i:{m.group(1)}" if m else line


def vamos(a, bam, d, out, ls):
    haps = json.loads((d / "truth.json").read_text())
    seqs = fasta(d / "haplotypes.fa")
    fixed, truth = fixed_units(haps, seqs), truth_units(haps, seqs)
    bed = "".join(f"{c}\t{s}\t{e}\t{','.join(dict.fromkeys(m + fixed.get(i, [])))}\n" for i, c, s, e, _, m in ls)
    (out / "vamos.bed").write_text(bed)
    # oracle phase: HP = the copy in the read name
    sam = sh(["samtools", "view", "-h", bam], a)
    sh(["samtools", "view", "-b", "-o", out / "hp.bam", "-"], a, input="\n".join(map(hp_tag, sam.splitlines())) + "\n")
    sh(["samtools", "index", out / "hp.bam"], a)
    sh([a.vamos, "--read", "-b", out / "hp.bam", "-r", out / "vamos.bed", "-Z", "-U", "-L", 100000, "-s", "bench",
        "-o", out / "vamos.vcf", "-t", a.threads], a)
    by_pos = {(c, s + 1, e): (i, p) for i, c, s, e, p, _ in ls}
    calls = {}
    for f, info, fmt in vcf_rows((out / "vamos.vcf").read_text()):
        i, p = by_pos[(f[0], int(f[1]), int(info["END"]))]
        ru = info["RU"].split(",")
        gt = [g for g in re.split("[/|]", fmt.get("GT", ".")) if g != "."]
        alleles = []
        for h in ("H1", "H2")[:len(gt)]:
            ann = info.get(f"ALTANNO_{h}", info.get("ALTANNO_H1"))  # 1/1: H1 only
            alleles.append([ru[int(x)] for x in re.split("[-,]", ann) if x != ""] if ann not in (None, ".") else [])
        calls[i] = rec(f[0], f[1], [sum(map(len, al)) / len(p) for al in alleles], haploid(a, f[0]))
        acc = comp_acc(truth.get(i, []), alleles)
        calls[i][3]["COMP_ACC"] = "NA" if acc is None else f"{acc:.4f}"
    return calls


def treat(a, bam, d, out, ls):
    (out / "treat.bed").write_text("".join(f"{c}\t{s}\t{e}\t{i}\n" for i, c, s, e, _, _ in ls))
    res = out / "asm"
    argv = ["python3", a.treat, "assembly", "-b", out / "treat.bed", "-i", bam, "-o", res, "-r", a.reference,
            "-t", a.threads, "-omc", max(200, 2 * getattr(a, "read_depth", 0))]  # otter skips loci over -omc reads
    if all(haploid(a, c) for _, c, *_ in ls):
        argv += ["-p", 1]
    if res.exists():
        subprocess.run(["rm", "-rf", str(res)], check=True)  # TREAT refuses an existing output dir
    sh(argv, a)
    vcf = res / "sample.vcf.gz"
    if not vcf.exists():
        sys.exit(f"bench: TREAT wrote no {vcf} (see {res}/treat_run.log)")
    by_id = {f"{c}:{s}-{e}": (i, p) for i, c, s, e, p, _ in ls}
    calls = {}
    for f, _, fmt in vcf_rows(gzip.open(vcf, "rt").read()):
        fmt = dict(zip(f[8].split(";"), f[9].split(";")))  # TREAT separates FORMAT fields with ';'
        i, p = by_id[f[2]]
        bp = [int(x) - 1 for x in fmt.get("GT_LEN", ".").split("|") if x not in (".", "")]
        calls[i] = rec(f[0], f[1], [x / len(p) for x in bp], haploid(a, f[0]))
    return calls


def nanorepeat(a, bam, d, out, ls):
    (out / "nr.bed").write_text("".join(f"{c}\t{s}\t{e}\t{p}\n" for _, c, s, e, p, _ in ls))
    kind = "hifi" if "hifi" in Path(bam).name else "ont_q20"
    sh([a.nanorepeat, "-i", bam, "-t", "bam", "-d", kind, "-r", a.reference, "-b", out / "nr.bed", "-c", a.threads,
        "-o", out / "s"], a)
    by_pos = {(c, s, e): (i, p) for i, c, s, e, p, _ in ls}
    calls = {}
    for ln in (out / "s.NanoRepeat_output.tsv").read_text().splitlines():
        f = ln.split("\t")
        i, _ = by_pos[(f[0], int(f[1]), int(f[2]))]
        calls[i] = rec(f[0], f[1], nr_sizes(f), haploid(a, f[0]))
    return calls


def nr_sizes(f):
    """Allele sizes of one NanoRepeat row: column 5 counts the alleles found (3+ on mosaic or
    somatic copies), but at most two sizes follow before the per-allele support column."""
    n = int(f[4]) if f[4].isdigit() else 0
    return [float(x) for x in f[5:5 + min(n, 2)]]


def tandem_genotypes(a, bam, d, out, ls):
    calls = {}
    for i, c, s, e, p, _ in ls:
        w = out / i
        w.mkdir(exist_ok=True)
        off = max(0, s - a.tg_margin)
        region = f"{c}:{off + 1}-{e + a.tg_margin}"
        seq = sh(["samtools", "faidx", a.reference, region], a).split("\n", 1)[1]
        (w / "win.fa").write_text(">win\n" + seq)
        sh(["samtools", "view", "-b", "-F", "0x900", "-o", w / "r.bam", bam, region], a)  # fastq takes no region
        sh(["samtools", "fastq", "-0", w / "r.fq", w / "r.bam"], a)  # -0: single-end reads (-o takes READ1/2 only)
        if not (w / "r.fq").read_text().strip():
            calls[i] = rec(c, s, [])
            continue
        sh(["lastdb", "-P", a.threads, "-uNEAR", w / "win", w / "win.fa"], a)
        (w / "par").write_text(sh(["last-train", "-P", a.threads, "-Q0", w / "win", w / "r.fq"], a))
        aln = sh(["lastal", "-P", a.threads, "-p", w / "par", w / "win", w / "r.fq"], a)
        (w / "aln.maf").write_text(sh(["last-split"], a, input=aln))
        (w / "cat.txt").write_text(f"win\t{s - off}\t{e - off}\t{p}\n")
        tg = sh([a.tandem_genotypes, "-o2", *flank_opt(a, "-f", 100), w / "cat.txt", w / "aln.maf"], a)
        rows = [ln.split("\t") for ln in tg.splitlines() if ln and not ln.startswith("#")]
        ch = [float(x) for x in rows[0][6:8] if x not in (".", "")] if rows else []
        calls[i] = rec(c, s, [(e - s) / len(p) + x for x in ch], haploid(a, c))
    return calls


def strdust(a, bam, d, out, ls):
    argv = [a.strdust, "-R", d / "catalogs" / "trgt.bed", "--unphased", "ward", "-t", a.threads]
    if a.sex == "male":
        argv += ["--haploid", "chrX,chrY"]
    text = sh(argv + [a.reference, bam], a)
    (out / "strdust.vcf").write_text(text)
    prim = {i: (c, s, p) for i, c, s, e, p, _ in ls}
    calls = {}
    for f, _, fmt in vcf_rows(text):
        if f[2] in prim:
            c, s, p = prim[f[2]]
            bp = [int(x) for x in fmt.get("FRB", ".").split(",") if x not in (".", "")]
            calls[f[2]] = rec(c, s, [x / len(p) for x in bp], haploid(a, c))
    return calls


def mate_regions(sam, pad=1000):
    """Windows (+-pad) around every mate (RNEXT/PNEXT) and supplementary (SA:Z) position in SAM text."""
    out = set()
    for ln in sam.splitlines():
        f = ln.split("\t")
        hits = [((f[2] if f[6] == "=" else f[6]), int(f[7]))] if f[6] != "*" and int(f[7]) > 0 else []
        hits += [(x.split(",")[0], int(x.split(",")[1])) for t in f[11:] if t.startswith("SA:Z:")
                 for x in t[5:].split(";") if x]
        out |= {f"{c}:{max(1, q - pad)}-{q + pad}" for c, q in hits}
    return out


def bam_of(a, bam, out, ls):
    """The caller reads BAM only: a CRAM becomes every record of every read with a record in the catalogue loci
    +- 10 kb (mates and supplementaries kept, unaltered, as in the full file the other callers read)."""
    if not str(bam).endswith(".cram") or getattr(a, "tralala_cram", False):
        return bam
    sub, names = out / "reads.bam", out / "reads.qnames"
    regs = {f"{c}:{max(1, s - 10000)}-{e + 10000}" for _, c, s, e, _, _ in ls}
    view = ["samtools", "view", "-T", a.reference, "-M"]
    sam = sh([*view, bam, *sorted(regs)], a)
    names.write_text("".join(sorted({ln.split("\t", 1)[0] + "\n" for ln in sam.splitlines()})))
    for _ in range(3):  # mate of a supplementary, etc.: a few hops, until no new windows
        more = mate_regions(sh([*view, "-N", names, bam, *sorted(regs)], a)) - regs
        if not more:
            break
        regs |= more
    sh([*view, "-b", "-N", names, "-o", out / "reads.unsorted.bam", bam, *sorted(regs)], a)
    sh(["samtools", "sort", "-o", sub, out / "reads.unsorted.bam"], a)
    sh(["samtools", "index", sub], a)
    (out / "reads.unsorted.bam").unlink()
    return sub


def tralala_common(a):
    return ["--sex", "XY" if a.sex == "male" else "XX", "-t", a.threads,
            *(["--max-long-reads", 0] if getattr(a, "assay", "wgs") == "amplicon"
              and not getattr(a, "keep_read_cap", False) else [])]


def tralala_caller(a, bam, d, out, ls):
    tsv = out / "calls.tsv"
    sh([a.tralala_caller, "call", "-r", bam_of(a, bam, out, ls), "-f", a.reference, "-c", d / "catalogs" / "trgt.bed",
        "--catalog-format", "trgt", *tralala_common(a), "-o", out / "calls.vcf", "--tsv", tsv], a)
    return with_filter(tralala_rows(tsv.read_text(), {i: (c, s, p) for i, c, s, e, p, _ in ls},
                                    lambda c: haploid(a, c)), out / "calls.vcf")


def with_filter(calls, vcf):
    """Copy each record's FILTER and INFO MOSAIC_REPCN (by ID, or INFO TRID) from the caller's VCF into its call."""
    for ln in Path(vcf).read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        for key in (f[2], info.get("TRID")):
            if key in calls:
                calls[key][3]["FILTER"] = f[6]
                if "MOSAIC_REPCN" in info:
                    calls[key][3]["MOSAIC_REPCN"] = info["MOSAIC_REPCN"]
    return calls


def tralala_pack(a, bam, d, out, ls):
    if not a.packs:
        sys.exit("bench: --caller tralala_pack needs --packs DIR (the packs the runs were simulated from)")
    build = next((ln.split("=", 1)[1].strip() for ln in (d / "truth.vcf").read_text().splitlines()
                  if ln.startswith("##tralala_build=")), None)
    if build is None:
        sys.exit(f"bench: {d}/truth.vcf has no ##tralala_build header")
    pk = out / "packs"
    for i, *_ in ls:
        src = next((p for p in (Path(d) / i / "pack.json" for d in str(a.packs).split(":")) if p.is_file()),
                   Path(str(a.packs).split(":")[0]) / i / "pack.json").resolve()
        if not src.is_file():
            sys.exit(f"bench: no pack {src} for locus {i}")
        (pk / i).mkdir(parents=True, exist_ok=True)
        (pk / i / "pack.json").unlink(missing_ok=True)
        (pk / i / "pack.json").symlink_to(src)
    tsv = out / "calls.tsv"
    sh([a.tralala_caller, "call", "-r", bam_of(a, bam, out, ls), "-f", a.reference, "-p", pk, "-b", build,
        *tralala_common(a), "-o", out / "calls.vcf", "--tsv", tsv], a)
    return with_filter(tralala_rows(tsv.read_text(), {i: (c, s, p) for i, c, s, e, p, _ in ls},
                                    lambda c: haploid(a, c), repcn=True), out / "calls.vcf")


TRALALA_REQUIRED_COLS = ("locus", "motifs", "repcn", "repci", "al_bp", "mc", "gq")


def tralala_rows(text, prim, hap, repcn=False):
    """tralala caller TSV -> records: al_bp per allele / primary motif length, or with repcn its REPCN (pack
    count_convention); '.' (no call) -> no alleles. GQ, MC and motifs are kept for extra()."""
    lines = text.splitlines()
    if not lines:
        raise ValueError("tralala TSV is empty (missing header)")
    head = lines[0].split("\t")
    missing = [col for col in TRALALA_REQUIRED_COLS if col not in head]
    if missing:
        raise KeyError(f"tralala TSV missing required columns: {', '.join(missing)}")
    calls = {}
    for ln in lines[1:]:
        r = dict(zip(head, ln.split("\t"), strict=True))
        if r["locus"] in prim:
            c, s, p = prim[r["locus"]]
            if repcn:
                units = [int(x) for x in re.split(r"[/,]", r["repcn"]) if x not in (".", "")]
            else:
                units = [int(x) / len(p) for x in r["al_bp"].split(",") if x not in (".", "")]
            calls[r["locus"]] = rec(c, s, units, hap(c))
            calls[r["locus"]][3].update(
                GQ=r["gq"], MC=r["mc"], MOTIFS=r["motifs"], REPCI=r["repci"])
    return calls


def fasta(path):
    """{name: sequence} of a FASTA file."""
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name is not None:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def main_components(haps):
    """truth.json rows -> the largest-fraction component per (locus, copy), as truth.vcf reports."""
    main = {}
    for h in haps:
        k = (h["locus"], h["copy"])
        if k not in main or h["fraction"] > main[k]["fraction"]:
            main[k] = h
    return main


def truth_units(haps, seqs):
    """{locus: [unit sequences per copy]}: every unit of the locus interval (repeat and fixed segments) in
    haplotype order, cut from haplotypes.fa through the truth.json coordinate map."""
    out = {}
    for (locus, _), h in sorted(main_components(haps).items()):
        s = seqs[h["haplotype"]]
        out.setdefault(locus, []).append([s[a:b] for a, b in (m["hap"] for m in h["map"] if "segment" in m)])
    return out


def fixed_units(haps, seqs):
    """{locus: sorted sequences of non-repeat segments inside the interval} (constant across copies)."""
    out = {}
    for h in main_components(haps).values():
        rep = {sg["id"] for sg in h["segments"] if sg["repeat"]}
        s = seqs[h["haplotype"]]
        out.setdefault(h["locus"], set()).update(s[a:b] for a, b in
                                                 (m["hap"] for m in h["map"] if m.get("segment") not in (None, *rep)))
    return {k: sorted(v) for k, v in out.items()}


def edit(a, b):
    """Levenshtein distance between two sequences (lists of unit strings)."""
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i]
        for j, y in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y)))
        prev = cur
    return prev[-1]


def comp_acc(truth, called):
    """Per-unit composition accuracy of called alleles (lists of unit sequences) against truth alleles:
    1 - unit edit distance / truth units, over the better pairing of alleles, floored at 0. None when the
    allele counts differ (no call or a lost allele)."""
    if len(called) != len(truth) or not truth:
        return None
    pairs = [list(zip(truth, called))] + ([list(zip(truth, called[::-1]))] if len(truth) == 2 else [])
    best = min(sum(edit(t, c) for t, c in p) for p in pairs)
    return max(0.0, 1 - best / sum(len(t) for t in truth))
