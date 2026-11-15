#!/usr/bin/env python3
"""Short-read repeat callers for tools/bench.py (`call --caller <name>`) and the diverse-set table.

Callers: GangSTR, HipSTR (genotypers on a catalogue); STRling, ExpansionHunter Denovo (genome-wide discovery,
scored on detection and size); ScatTR (sizes beyond the fragment length); adVNTR (VNTRs, one model per locus).
Every catalogue comes from the run's own catalogs/straglr.bed (`chrom start0 end primary id id`, the pack
interval and primary motif, patched loci already left out) and is rewritten in each caller's conventions:

  caller   catalogue line (start0 = 0-based start of the pack interval)          calls -> units of the primary motif
  gangstr  chrom start0+1 end len(primary) primary (1-based, closed; no id column)  REPCN a,b; joined on chrom + POS
  hipstr   chrom start0+1 end period copies id (period <= 9: HipSTR's limit)        (END - START + 1 + GB) / period
  strling  none: `extract`/`call` find loci themselves                             allele*_est (STRling units)
  ehdn     none: `profile` finds anchored in-repeat reads                          het_str_size, flank depth (parse_ehdn)
  scattr   TSV id contig start0 end primary (0-based, half-open)                    genotype a/b (+ CI)
  advntr   addmodel -c chrom -s start0 -e end -p <first reference unit>             RU counts a/b
Discovery calls (STRling, EHdn) are joined to a locus when they overlap its interval +- JOIN_BP on the same
chromosome and their motif is a rotation of the primary motif or of its reverse complement; units are then
the caller's estimate times len(caller motif) / len(primary). Library facts the callers cannot learn from a
window-only BAM (coverage, insert size, ScatTR's depth/insert distributions) are measured on the run's own
flanks (`flank_stats`). Discovery tools have no catalogue (`strling extract -g <reference>.str` is the
reference STR index from `strling index`).
"""
import gzip
import json
import math
import re
import subprocess
import sys
from pathlib import Path

EXES = {"gangstr": "GangSTR", "hipstr": "HipSTR", "strling": "strling", "ehdn": "ExpansionHunterDenovo",
        "scattr": "scattr", "advntr": "advntr"}
CI = {"gangstr", "scattr"}  # callers whose REPCI holds unit intervals
DISCOVERY = {"strling", "ehdn"}
LONGER_ONLY = DISCOVERY | {"scattr"}  # sized on the longer allele (ScatTR takes the other to be the reference)
JOIN_BP = 100
VNTR_BP = 10  # adVNTR runs on loci whose primary motif is at least this long
COMP = str.maketrans("ACGTN", "TGCAN")


def loci(cat):
    """catalogs/straglr.bed -> [(chrom, start0, end, primary, id)]."""
    out = []
    for ln in (Path(cat) / "straglr.bed").read_text().splitlines():
        c, s, e, m, i = ln.split("\t")[:5]
        out.append((c, int(s), int(e), m, i))
    return out


def gangstr_bed(ls):
    return "".join(f"{c}\t{s + 1}\t{e}\t{len(m)}\t{m}\n" for c, s, e, m, _ in ls)


def hipstr_bed(ls):
    # ponytail: HipSTR genotypes periods 1-9 only; longer motifs are left out (a no-call row); upgrade: none.
    return "".join(f"{c}\t{s + 1}\t{e}\t{len(m)}\t{(e - s) / len(m):.1f}\t{i}\n" for c, s, e, m, i in ls if len(m) <= 9)


def scattr_tsv(ls):
    return "id\tcontig\tstart\tend\tmotif\n" + "".join(f"{i}\t{c}\t{s}\t{e}\t{m}\n" for c, s, e, m, i in ls)


def canon(m):
    """Smallest rotation of a motif or of its reverse complement (strand- and phase-free)."""
    m = m.upper()
    rc = m.translate(COMP)[::-1]
    return min(x[k:] + x[:k] for x in (m, rc) for k in range(len(x)))


def call_row(cn, ci="."):
    """Unit estimates -> the records() shape bench.compare takes; empty -> no call."""
    cn = [round(x) for x in cn if x is not None and not math.isnan(x)]
    return {"REPCN": "/".join(map(str, sorted(cn))) if cn else ".", "REPCI": ci}


def parse_gangstr(text, ls):
    """GangSTR VCF -> {id: (chrom, pos, {}, fmt)}; GangSTR writes no id, so join on chrom and 1-based POS."""
    ids = {(c, str(s + 1)): i for c, s, _, _, i in ls}
    out = {}
    for ln in text.splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        key = ids.get((f[0], f[1]))
        if key is None or fmt.get("REPCN", ".") == ".":
            continue
        cn = [int(x) for x in fmt["REPCN"].split(",")]
        ci = fmt.get("REPCI", ".").split(",")
        pairs = sorted(zip(cn, ci)) if len(ci) == len(cn) else [(x, ".") for x in sorted(cn)]
        out[key] = (f[0], f[1], {}, {"REPCN": "/".join(str(x) for x, _ in pairs),
                                     "REPCI": "/".join(c for _, c in pairs) if "." not in ci else "."})
    return out


def parse_hipstr(text, ls):
    """HipSTR VCF -> units: (END - START + 1 + GB) / period per GT allele (the LongTR fork's convention)."""
    per = {i: len(m) for *_, m, i in ls}
    out = {}
    for ln in text.splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        n = int(info["END"]) - int(info["START"]) + 1
        gb = [b for b in re.split("[|/]", fmt.get("GB", ".")) if b != "."]
        out[f[2]] = (f[0], f[1], {}, call_row([(n + int(b)) / per[f[2]] for b in gb]))
    return out


def same_motif(x, y):
    """Same repeat up to phase, strand and multiples (CCG ~ GCC ~ CGGCGG)."""
    n = math.lcm(len(x), len(y))
    return canon(x * (n // len(x))) == canon(y * (n // len(y)))


def join_discovery(hits, ls):
    """[(chrom, left, right, motif, [unit estimates])] -> {id: row} for hits on a catalogue locus (module doc).
    Several hits on one locus: the one with the largest estimate."""
    out = {}
    for c, s, e, m, i in ls:
        best = None
        for hc, hl, hr, hm, est in hits:
            if hc != c or hr < s - JOIN_BP or hl > e + JOIN_BP or not same_motif(hm, m):
                continue
            units = [x * len(hm) / len(m) for x in est if x is not None and not math.isnan(x)]
            if units and (best is None or max(units) > max(best[2])):
                best = (hc, hl, units)
        if best:
            out[i] = (best[0], str(best[1]), {}, call_row(best[2]))
    return out


def parse_strling(text):
    """STRling -genotype.txt -> hits (allele1_est, allele2_est in STRling repeat units)."""
    lines = text.splitlines()
    hdr = lines[0].lstrip("#").split("\t")
    hits = []
    for ln in lines[1:]:
        r = dict(zip(hdr, ln.split("\t")))
        est = [float(r[k]) for k in ("allele1_est", "allele2_est") if r.get(k) not in (None, "", "nan", "NA")]
        hits.append((r["chrom"], int(r["left"]), int(r["right"]), r["repeatunit"], est))
    return hits


def parse_ehdn(text, depth, read_length):
    """EHdn .locus.tsv -> hits. Its het_str_size is (RL + n * RL / (D / 2)) / unit (n anchored IRRs, D its depth
    = reads x RL / genome length, ProfileWorkflow.cpp getNumUnitsSpanned); a window-only BAM makes D ~1e-6x and
    the size absurd, so the same formula is applied with the flank depth instead."""
    lines = text.splitlines()
    hdr = lines[0].split("\t")
    hits = []
    for ln in lines[1:]:
        r = dict(zip(hdr, ln.split("\t")))
        bp = read_length + int(r["num_anc_irrs"]) * read_length / (depth / 2)
        hits.append((r["contig"], int(r["start"]), int(r["end"]), r["motif"], [bp / len(r["motif"])]))
    return hits


def parse_scattr(text):
    out = {}
    for i, g in json.loads(text).items():
        cn = [int(x) for x in g["genotype"].split("/")]
        ci = g.get("genotype_conf_int") or "."
        chrom, _, span = g["reference_region"].rpartition(":")
        out[i] = (chrom, span.split("-")[0], {}, {"REPCN": "/".join(map(str, cn)), "REPCI": ci})
    return out


def parse_advntr(text, vid_to_locus):
    """adVNTR text output: blocks of `<vntr id>` then `a/b` (or None) -> {locus: row}."""
    out, lines = {}, [x.strip() for x in text.splitlines() if x.strip()]
    for vid, gt in zip(lines[::2], lines[1::2]):
        if vid in vid_to_locus:
            cn = [float(x) for x in gt.split("/")] if re.fullmatch(r"\d+(/\d+)*", gt) else []
            out[vid_to_locus[vid]] = (".", ".", {}, call_row(cn))
    return out


def smooth(hist, sigma, truncate=3):
    """Gaussian filter (border 'nearest'), as ScatTR's stats does on the insert-size histogram."""
    r = int(truncate * sigma + 0.5)
    w = [math.exp(-0.5 * (k / sigma) ** 2) for k in range(-r, r + 1)]
    t = sum(w)
    n = len(hist)
    return [sum(w[k + r] * hist[min(max(j + k, 0), n - 1)] for k in range(-r, r + 1)) / t for j in range(n)]


def distr(values, cutoff, sigma=0.0, floor=0.0):
    """Normalised histogram over 0..max (`floor` counts added to every bin), smoothed, then cut after `cutoff` of
    the mass (ScatTR's trim_distr)."""
    hist = [floor] * (max(values) + 1)
    for v in values:
        hist[v] += 1
    if sigma:
        hist = smooth(hist, sigma)
    total, acc = sum(hist), 0.0
    for k, x in enumerate(hist):
        acc += x
        if acc / total >= cutoff:
            hist = hist[:k + 1]
            break
    total = sum(hist)
    return [x / total for x in hist]


def moments(p):
    mean = sum(k * x for k, x in enumerate(p))
    return mean, math.sqrt(sum((k - mean) ** 2 * x for k, x in enumerate(p)))


def scattr_stats(depths, inserts, read_length):
    """ScatTR's stats.json from flank depths and proper-pair insert sizes (its defaults: depth cut 0.99,
    insert sigma 6 and cut 0.998). Depth gets one pseudocount per bin: ScatTR scores every decoy base's depth,
    a zero bin makes the cost infinite (and genotype panic), and 4 kb of flank, unlike its 10 Mb of sampled
    genome, leaves the low-depth bins empty (its own 30x example has ~1e-4 there)."""
    dd, ii = distr(depths, 0.99, floor=1.0), distr(inserts, 0.998, 6.0)
    (dm, ds), (im, isd) = moments(dd), moments(ii)
    return {"read_length": read_length, "depth_mean": dm, "depth_sd": ds, "insert_size_mean": im,
            "insert_size_sd": isd, "depth_distr": dd, "insert_distr": ii}


def flank_stats(bam, ls):
    """Depth per flank base, insert sizes of local pairs (primary, unclipped, mate on
    the same contig within 2 kb; any MAPQ or proper flag) and read length from the
    run's flanks: 500-1500 bp either side of each locus (inside tralala's 2000 bp window, off its edges)."""
    # no MAPQ filter (ScatTR uses 60): flanks in segmental duplications (NOTCH2NLC, NUTM2B-AS1) are mostly MAPQ 0.
    # ponytail: assumes flank_bp >= 1500 (the bench default 2000); upgrade: read flank_bp from truth.json.
    regs = [f"{c}:{a + 1}-{b}" for c, s, e, *_ in ls for a, b in ((s - 1500, s - 500), (e + 500, e + 1500))]
    run = lambda *x: subprocess.run(["samtools", *x], capture_output=True, text=True, check=True).stdout
    depths = [int(ln.split("\t")[2]) for r in regs for ln in run("depth", "-a", "-r", r, str(bam)).splitlines()]
    inserts, rl = [], 0
    for r in regs:
        for ln in run("view", "-f", "1", "-F", "0xD0C", str(bam), r).splitlines():
            f = ln.split("\t")
            rl = max(rl, len(f[9]))
            if re.fullmatch(r"\d+M", f[5]) and f[6] == "=" and 0 < abs(int(f[8])) <= 2000:
                inserts.append(abs(int(f[8])))
    if not depths or not inserts:
        sys.exit(f"callers_short: no flank reads in {bam} to measure coverage and insert size")
    return depths, inserts, rl


def run(a, bam, d, prefix):
    """Run a.caller (one of EXES) on one BAM -> records-shape calls for bench.compare."""
    ls = loci(d / "catalogs")
    if not ls:
        return {}
    out = Path(f"{prefix}.{a.caller}")
    exe = getattr(a, a.caller)
    male = a.sex == "male"

    def sh(*argv, **kw):
        r = subprocess.run([str(x) for x in argv], capture_output=True, text=True, **kw)
        if r.returncode:
            sys.exit(f"bench: {a.caller} failed on {bam}:\n{(r.stderr or r.stdout).strip()[-1500:]}")
        return r.stdout

    if a.caller == "gangstr":
        depths, inserts, rl = flank_stats(bam, ls)
        mean = sum(inserts) / len(inserts)
        sd = math.sqrt(sum((x - mean) ** 2 for x in inserts) / len(inserts))
        bed = Path(f"{out}.bed")
        bed.write_text(gangstr_bed(ls))
        sh(exe, "--bam", bam, "--ref", a.reference, "--regions", bed, "--out", out, "--bam-samps", "bench",
           "--samp-sex", "M" if male else "F", "--readlength", rl, "--coverage", f"{sum(depths) / len(depths):.1f}",
           "--insertmean", f"{mean:.1f}", "--insertsdev", f"{sd:.1f}", "--seed", 1)
        return parse_gangstr(Path(f"{out}.vcf").read_text(), ls)
    if a.caller == "hipstr":
        bed = Path(f"{out}.bed")
        bed.write_text(hipstr_bed(ls))
        if not bed.read_text():
            return {}
        sh(exe, "--bams", bam, "--fasta", a.reference, "--regions", bed, "--str-vcf", f"{out}.vcf.gz",
           "--bam-samps", "bench", "--bam-libs", "bench", "--min-reads", 5, "--def-stutter-model",
           "--max-str-len", 2000, *(["--haploid-chrs", "chrX,X"] if male else []))
        return parse_hipstr(gzip.open(f"{out}.vcf.gz", "rt").read(), ls)
    if a.caller == "strling":
        sh(exe, "extract", "-f", a.reference, "-g", f"{a.reference}.str", bam, f"{out}.bin")
        sh(exe, "call", "-f", a.reference, "-o", out, bam, f"{out}.bin")
        return join_discovery(parse_strling(Path(f"{out}-genotype.txt").read_text()), ls)
    if a.caller == "ehdn":
        depths, _, rl = flank_stats(bam, ls)
        sh(exe, "profile", "--reads", bam, "--reference", a.reference, "--output-prefix", out)
        return join_discovery(parse_ehdn(Path(f"{out}.locus.tsv").read_text(), sum(depths) / len(depths), rl), ls)
    if a.caller == "scattr":
        # ScatTR names outputs with Path.with_extension, so the prefix must hold no dot: a directory per BAM.
        out.mkdir(exist_ok=True)
        p = out / "s"
        (out / "catalog.tsv").write_text(scattr_tsv(ls))
        (out / "s.stats.json").write_text(json.dumps(scattr_stats(*flank_stats(bam, ls))))
        sh(exe, p, "extract", bam, out / "catalog.tsv")
        sh(exe, "-t", a.threads, p, "define", out / "catalog.tsv", a.reference)
        r = subprocess.run([str(x) for x in (exe, "-t", a.threads, p, "genotype")], capture_output=True, text=True)
        # ScatTR 0.2.2 panics (weighted_percentile -> None, genotype.rs:246) when a locus has no informative
        # read pairs, i.e. no allele beyond the fragment length: scored as a no-call, every other failure stops.
        if r.returncode and "genotype.rs:246" in r.stderr:
            print(f"bench: scattr found no informative pairs in {bam} (no-call)", file=sys.stderr)
            return {}
        if r.returncode:
            sys.exit(f"bench: scattr failed on {bam}:\n{r.stderr.strip()[-1500:]}")
        return parse_scattr((out / "s.genotypes.json").read_text())
    if a.caller == "advntr":
        res = {}
        for c, s, e, m, i in ls:
            db = Path(f"{a.reference}.advntr") / f"{i}.db"
            if len(m) < VNTR_BP:
                continue
            if not db.is_file():
                sys.exit(f"bench: no adVNTR model {db} (build it with `advntr addmodel`, docs/benchmark.md)")
            wd = Path(f"{out}.{i}")
            wd.mkdir(exist_ok=True)
            # every model DB holds one VNTR; addmodel gives the first one id 1
            txt = sh(exe, "genotype", "-a", bam, "-m", db, "--working_directory", wd, "-vid", 1,
                     *(["--haploid"] if male and c in ("chrX", "X") else []))
            res.update(parse_advntr(txt, {"1": i}))
        return res
    sys.exit(f"callers_short: unknown caller {a.caller}")


def table(work, callers):
    """Per caller x (arm, build, sex, coverage, stratum, longer-allele bp bin): metrics against `al_units` (the
    interval count every caller here reports), against truth REPCN for ExpansionHunter (its per-segment rows carry
    their segment truth), plus detection for discovery callers (truth expanded = a truth REPCN above the pack's normal maximum; detected = any call;
    sized on the longer allele only)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import bench
    strata = {}
    for ln in (Path(work) / "strata.tsv").read_text().splitlines()[1:]:
        f = ln.split("\t")
        strata[(f[0], int(f[1]))] = f
    groups = {}
    for (sweep, idx), f in strata.items():
        label = "class" if f[2].startswith("class:") else f[2]
        for c in callers:
            tsv = Path(sweep) / f"calls.{c}.tsv"
            if not tsv.is_file():  # a failed caller (bench-diverse logs it and goes on) must not leave the denominator
                sys.exit(f"callers_short: {tsv} missing; rerun {c} on {sweep} or drop it from the table")
            lines = tsv.read_text().splitlines()
            hdr = lines[0].split("\t")
            for ln in lines[1:]:
                r = dict(zip(hdr, ln.split("\t")))
                if Path(r["run"]).name != f"sweep-{idx:04d}":
                    continue
                key = (c, f[5], f[4], f[6], f[7], label, r.get("stratum", ""))  # + the longer allele's bp bin
                groups.setdefault(key, []).append((r, f[9]))
    cols = ["caller", "arm", "build", "sex", "coverage", "stratum", "allele_bp", "n", "no_call", "exact", "within1",
            "within10pct", "mean_signed_err", "n_sized", "ci_contains", "expanded", "detected_expanded", "detected_normal"]
    out = ["\t".join(cols)]
    for key in sorted(groups):
        rs = groups[key]
        exact = w1 = w10 = ci_n = ci_ok = called = 0
        errs, exp_n, det_exp, norm_n, det_norm = [], 0, 0, 0, 0
        for r, nmax in rs:
            # ExpansionHunter counts per segment like truth REPCN; the others count the interval in primary units
            t = bench.counts(r["truth_repcn" if key[0] in bench.REPCN_CALLERS else "al_units"])
            c = bench.counts(r["eh_repcn"])
            ci = bench.paired_ci({"REPCN": r["eh_repcn"], "REPCI": r["eh_repci"]}) if key[0] in CI | {"expansionhunter"} else None
            if key[0] in LONGER_ONLY and c:  # one size per locus: the expanded (longer) allele
                t, c, ci = t[-1:], c[-1:], ci.split("/")[-1] if ci not in (None, ".") else ci
            m = bench.tolerant(t, c, ci)
            called += c is not None
            exact += int(c is not None and c == t)
            w1, w10 = w1 + m["within1"], w10 + m["within10pct"]
            if m["signed_err"] != "NA":
                errs.append(m["signed_err"])
            if m["ci_contains"] != "":
                ci_n, ci_ok = ci_n + 1, ci_ok + m["ci_contains"]
            if nmax != "":
                ex = max(bench.counts(r["truth_repcn"]) or [0]) > int(nmax)
                exp_n, norm_n = exp_n + ex, norm_n + (not ex)
                det_exp, det_norm = det_exp + (ex and c is not None), det_norm + (not ex and c is not None)
        n = len(rs)
        frac = lambda x, d: f"{x}/{d}" if d else "-"
        out.append("\t".join(map(str, [*key, n, n - called, frac(exact, n), frac(w1, n), frac(w10, n),
                                        f"{sum(errs) / len(errs):.1f}" if errs else "NA", len(errs), frac(ci_ok, ci_n),
                                        exp_n, frac(det_exp, exp_n), frac(det_norm, norm_n)])))
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] != "table":
        sys.exit("usage: callers_short.py table WORK [CALLER...]   (default: expansionhunter and every caller here)")
    sys.stdout.write(table(sys.argv[2], sys.argv[3:] or ["expansionhunter", *EXES]))
