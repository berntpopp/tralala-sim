#!/usr/bin/env python3
"""Benchmark scoreboard: per caller x tech x assay x stratum metrics with bootstrap CIs, GQ calibration, cost, gates.

    python3 -I tools/score.py short WORK --callers C1,C2 [--set NAME] > short.tsv    # a tools/diverse.py WORK
    python3 -I tools/score.py long  WORK --callers C1,C2 [--set NAME] > long.tsv     # a tools/sweep_long.py WORK
    python3 -I tools/score.py gq    short.tsv.rows ...                                 # GQ calibration (from --rows)
    python3 -I tools/score.py diff  OLD.rows NEW.rows                                  # changed calls, arm vs arm
    python3 -I tools/score.py hist|filters ROWS ...                                    # signed errors; FILTER values
    python3 -I tools/score.py gates --short short.tsv --long long.tsv [--baseline OLD ...] [--stress S.tsv] [--sealed]

A caller spec is NAME or NAME:TAG; TAG reads calls.NAME.TAG.tsv (one arm of a caller, e.g. a build) and labels the
rows NAME:TAG, scored by NAME's rules. Every metric is recomputed from the call TSVs' raw columns (bench.py call), so TSVs written by older harness
versions score the same way: truth = truth REPCN for bench.REPCN_CALLERS, else al_units (#87). A genotype whose
call file is missing (a timeout or a failed caller) is a no-call, never dropped. Per cell: n genotypes, exact,
within1 (every allele within 1 unit), within10pct (within max(1, 10 %)), each with a 95 % percentile bootstrap CI
over genotypes (1,000 resamples, fixed seed); no-call rate; mean signed error per called allele (bias); the shares
of alleles off by exactly +1 and -1 unit; median wall_s / cpu_s / max_rss_mb where recorded. `--rows FILE` also
writes the per-genotype rows (cell keys, genotype id, truth, call, exact, gq) for `gq` and `diff` (the genotypes
whose call changed between two arms, e.g. a caller build and the one below it).
Gates: 1 per stratum (short reseq2 normal_cmp, intermediate_cmp: the genotypes whose truth REPCN equals their whole-
interval allele units, so EH's catalogue region and the tralala caller's interval agree; user decision 2026-11-16 after
the v3_ehonly pack; the other genotypes form non-gating normal_seg / intermediate_seg cells, and an "info gate 1" line
judges all genotypes for one cycle) exact >= EH exact - 0.02 OR
>= 0.80, EH = the
--eh caller's row of the same set and stratum in --short (user decision 2026-11-16, benchmark v3; a stratum with no EH
row is judged on >= 0.80 alone and says so); a line "legacy gate 1 (v0.2.0)" prints the >= 0.80 rule after the gates for one cycle; 2 no cell drops more
than 0.02 exact or within1 against --baseline, counting only cells with n >= 20 whose baseline value lies outside the
new 95 % CI (baseline rows match by caller NAME, any TAG); gating long rows come only from --long (native sets lr2n,
lr2o), and --stress FILE (repeatable, e.g. PBSIM3 lr2) is reported, never gates; 3 long +1-unit share < 2 x -1-unit share, for --tralala AND --pack
(al-space and REPCN; PASS only if both pass); 4 tralala_pack exact
== 1 on every clean genotype (--clean: a stratum list; default normal). --sealed prints one line per gate only
(held-out sets: no per-stratum detail).
"""
import argparse
import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from bench import REPCN_CALLERS  # noqa: E402
from callers_short import LONGER_ONLY  # noqa: E402

B, SEED = 1000, 20261115
METRICS = ("exact", "within1", "within10pct")
TECHS_LONG = {"wgs": ("hifi", "ont"), "amplicon": ("hifi",), "cas9": ("hifi",)}
# Loci whose repeat these builds lack (the pack patches it in): no caller can align to it, so their genotypes go to
# stratum "na", which no gate reads. ponytail: a fixed list; upgrade: a truth.vcf flag for patched loci, per run.
NA_LOCI = {"DBQD2_XYLT1": ("hg19", "hg38")}


def na(locus, build, stratum):
    return "na" if build in NA_LOCI.get(locus, ()) else stratum


def units(text):
    if text in ("", ".", "NA", None):
        return None
    return sorted(int(round(float(x))) for x in text.replace(",", "/").split("/"))


def genotype(truth, call):
    """Metrics of one sorted truth/call pair (call None: no call)."""
    ok = call is not None and len(call) == len(truth)
    d = [c - t for c, t in zip(call, truth)] if ok else []
    return {"exact": int(ok and not any(d)), "within1": int(ok and all(abs(x) <= 1 for x in d)),
            "within10pct": int(ok and all(abs(x) <= max(1, 0.1 * t) for x, t in zip(d, truth))),
            "no_call": int(call is None), "diffs": d}


def read_tsv(path):
    lines = Path(path).read_text().splitlines()
    head = lines[0].split("\t") if lines else []
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


def base(caller):
    return caller.split(":")[0]


def calls_file(d, caller):
    name, _, tag = caller.partition(":")
    return Path(d) / f"calls.{name}{'.' + tag if tag else ''}.tsv"


def scored(caller, r):
    t, c = units(r["truth_repcn"] if base(caller) in REPCN_CALLERS else r["al_units"]), units(r["eh_repcn"])
    if base(caller) in LONGER_ONLY and t and c:  # one size per locus (EHdn, STRling, ScatTR): the longer allele
        t, c = t[-1:], c[-1:]
    return {**genotype(t, c), "gq": r.get("gq", "NA"), "id": f"{r['run']}|{r['bam']}|{r['locus']}",
            "truth": "/".join(map(str, t)), "call": r["eh_repcn"], "filter": r.get("filter", "NA"),
            **{k: r.get(k, "NA") for k in ("wall_s", "cpu_s", "max_rss_mb")}}


def plain_rows(work, caller):
    """A WORK without strata.tsv (twin.py): every sweep of jobs.txt, stratum = the row's bp bin; tech sr-<arm>."""
    for line in (work / "jobs.txt").read_text().splitlines():
        cfg = Path(line.split("\t")[0])
        tsv = calls_file(work / "runs" / cfg.parent.name / cfg.stem, caller)
        if not tsv.exists():
            sys.exit(f"score: {tsv} missing (a WORK without strata.tsv cannot count its genotypes)")
        for r in read_tsv(tsv):
            yield (caller, f"sr-{cfg.parent.name}", "wgs", na(r["locus"], "hg38", r["stratum"])), scored(caller, r)


def short_rows(work, caller):
    """(cell key, scored row) per genotype of a diverse WORK; key = (caller, tech, assay, stratum)."""
    if not (work / "strata.tsv").exists():
        yield from plain_rows(work, caller)
        return
    meta = {}
    for r in read_tsv(work / "strata.tsv"):
        stratum = "class" if r["stratum"].startswith("class:") else r["stratum"]
        meta[f"{r['sweep_dir']}/sweep-{int(r['index']):04d}"] = (r["sweep_dir"], f"sr-{r['arm']}",
                                                               na(r["pack"], r["build"], stratum))
    calls, have = {}, set()
    for sweep in sorted({m[0] for m in meta.values()}):
        tsv = calls_file(sweep, caller)
        if tsv.exists():
            have.add(sweep)
            for r in read_tsv(tsv):  # a single-run sweep dir (gate4.py) names itself, not <dir>/sweep-0000
                run = r["run"] if r["run"] in meta else f"{r['run']}/sweep-0000"
                calls.setdefault(run, []).append(r)
    if stray := sorted(set(calls) - set(meta)):  # e.g. strata.tsv on a symlinked path, calls on the realpath
        sys.exit(f"score: {len(stray)} call row run(s) match no strata.tsv sweep, e.g. {stray[0]}")
    for run, (sweep, tech, stratum) in sorted(meta.items()):
        # gate 1 compares callers on the genotypes where EH's counted region is the whole interval (_cmp cells)
        cmp = stratum in CMP_STRATA and comparable(Path(run) if (Path(run) / "truth.vcf").exists() else Path(sweep))
        rs = calls.get(run) or [None]  # a per-segment caller has several rows per genotype; all must be right
        if rs == [None] or sweep not in have:
            row = {**genotype([0], None), "gq": "NA", "id": run, "truth": "?", "call": "missing"}
        else:
            g = [scored(caller, r) for r in rs]
            row = {**g[0], **{m: min(x[m] for x in g) for m in METRICS}, "no_call": max(x["no_call"] for x in g),
                   "diffs": [d for x in g for d in x["diffs"]]}
        yield (caller, tech, "wgs", stratum), row
        if stratum in CMP_STRATA:  # _cmp gates; _seg (EH scores one segment of the interval) is reported, never gates
            yield (caller, tech, "wgs", f"{stratum}_{'cmp' if cmp else 'seg'}"), row


CMP_STRATA = ("normal", "intermediate")
G1_STRATA = tuple(f"{x}_cmp" for x in CMP_STRATA)


def comparable(sweep):
    """True when every repeat record of the sweep's truth.vcf has REPCN == round(AL / motif length) per allele: EH (scored
    on REPCN over its catalogue region) and the tralala caller (allele units over the whole interval) then judge the
    same thing. Multi-segment loci (SCA17, RUNX2, DM2, HTT, ...) are not; they stay in the plain strata only."""
    if not (sweep / "truth.vcf").exists():  # never a silent _seg: gate 1 would lose the genotype unnoticed
        sys.exit(f"score: {sweep}/truth.vcf missing; gate 1's comparable cells need each sweep's truth")
    recs = [ln.split("\t") for ln in (sweep / "truth.vcf").read_text().splitlines()
            if not ln.startswith("#") and "TRID=" in ln]
    for f in recs:
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        L = len(info["MOTIFS"].split(",")[0])
        units_al = sorted(round(int(x) / L) for x in fmt["AL"].split(","))
        if sorted(int(x) for x in fmt["REPCN"].split("/")) != units_al:
            return False
    ids = {dict(kv.partition("=")[::2] for kv in f[7].split(";"))["TRID"] for f in recs}
    return bool(recs) and same_interval(sweep, ids)


def same_interval(sweep, ids):
    """True when every EH catalogue entry is one region equal (contig, start, end; tolerance 0) to the TRGT catalogue
    interval of the same locus: REPCN == allele units can hold by coincidence over different stretches (CJD_PRNP: EH
    chr20:4699397-4699469, tralala 4699370-4699493)."""
    cat = sweep / "catalogs"
    if not (cat / "trgt.bed").exists() or not (cat / "expansionhunter.json").exists():
        sys.exit(f"score: {cat} lacks trgt.bed or expansionhunter.json; gate 1 needs both to compare intervals")
    trgt = {}
    for ln in (cat / "trgt.bed").read_text().splitlines():
        f = ln.split("\t")
        trgt[dict(kv.split("=", 1) for kv in f[3].split(";") if "=" in kv)["ID"]] = f"{f[0]}:{f[1]}-{f[2]}"
    eh = {}
    for e in json.loads((cat / "expansionhunter.json").read_text()):
        rr = e["ReferenceRegion"]
        eh[e["LocusId"]] = rr[0] if isinstance(rr, list) and len(rr) == 1 else rr
    # every truth locus needs both entries (a skipped/patched locus has none: never comparable by default)
    return all(i in trgt and isinstance(eh.get(i), str) and eh[i] == trgt[i] for i in ids)


def long_rows(work, caller, kinds=None):
    for case in read_tsv(work / "cases.tsv"):
        kind, stratum = case["kind"], na(case["packs"], "hg38", case["stratum"])  # long sets are hg38
        if kinds and kind not in kinds:
            continue
        tsv = calls_file(work / case["case"], caller)
        rows = read_tsv(tsv) if tsv.exists() else []
        techs = ("hifi",) if base(caller) == "trgt" else TECHS_LONG[kind]
        bams = [b.name for b in (work / case["case"]).glob("**/reads/*.bam")]
        if bams:  # a single-tech case (native sets: lr2n HiFi, lr2o ONT, lrfd per tech) scores only what was simulated
            techs = tuple(t for t in techs if any(t in b for b in bams))
        for tech in techs:
            mine = [r for r in rows if tech in r["bam"]]
            key = (caller, tech, kind, stratum)
            if not mine:  # a failed panel (cas9) case misses every locus it holds
                for locus in case["packs"].split(","):
                    yield key, {**genotype([0], None), "gq": "NA", "id": f"{case['case']}|{tech}|{locus}",
                                "truth": "?", "call": "missing"}
            for r in mine:
                yield key, scored(caller, r)


def boot(xs, rng):
    """95 % percentile bootstrap CI of the mean of 0/1 values xs."""
    n = len(xs)
    means = sorted(sum(xs[rng.randrange(n)] for _ in range(n)) / n for _ in range(B))
    return means[int(0.025 * B)], means[int(0.975 * B) - 1]


def cell(rows, rng):
    n = len(rows)
    out = {"n": n}
    for m in METRICS:
        xs = [r[m] for r in rows]
        lo, hi = boot(xs, rng)
        out[m], out[f"{m}_ci"] = f"{sum(xs) / n:.3f}", f"{lo:.3f}-{hi:.3f}"
    d = [x for r in rows for x in r["diffs"]]
    out["no_call"] = f"{sum(r['no_call'] for r in rows) / n:.3f}"
    out["signed_err"] = f"{sum(d) / len(d):+.2f}" if d else "NA"
    out["plus1"] = f"{sum(x == 1 for x in d) / len(d):.3f}" if d else "NA"
    out["minus1"] = f"{sum(x == -1 for x in d) / len(d):.3f}" if d else "NA"
    for k in ("wall_s", "cpu_s", "max_rss_mb"):
        v = [float(r[k]) for r in rows if r.get(k, "NA") not in ("NA", "")]
        out[k] = f"{statistics.median(v):.1f}" if v else "NA"
    return out


COLS = ["set", "caller", "tech", "assay", "stratum", "n", "exact", "exact_ci", "within1", "within1_ci",
        "within10pct", "within10pct_ci", "no_call", "signed_err", "plus1", "minus1", "wall_s", "cpu_s", "max_rss_mb"]


def table(a):
    work = a.work.resolve()
    gen = short_rows if a.kind == "short" else long_rows
    cells, flat = {}, []
    for caller in a.callers.split(","):
        for key, r in (gen(work, caller, a.kinds.split(",")) if a.kind == "long" and a.kinds else gen(work, caller)):
            cells.setdefault(key, []).append(r)
            if not key[3].endswith(("_cmp", "_seg")):  # --rows/hist/gq/diff: each genotype once (its plain stratum)
                flat.append((key, r))
    rng = random.Random(SEED)
    print("\t".join(COLS))
    for key in sorted(cells):
        c = cell(cells[key], rng)
        print("\t".join([a.set, *key, *(str(c[k]) for k in COLS[5:])]))
    if a.rows:
        Path(a.rows).write_text("set\tcaller\ttech\tassay\tstratum\tid\ttruth\tcall\texact\tno_call\tgq\tdiffs\tfilter\n" + "".join(
            f"{a.set}\t" + "\t".join(k) + f"\t{r['id']}\t{r['truth']}\t{r['call']}\t{r['exact']}\t{r['no_call']}\t"
            f"{r['gq']}\t" + ",".join(map(str, r["diffs"])) + f"\t{r.get('filter', 'NA')}\n" for k, r in flat))


def diff(a):
    """Genotypes whose call differs between two rows files (one arm each), joined on (tech, assay, stratum, id)."""
    key = lambda r: (r["tech"], r["assay"], r["stratum"], r["id"])
    old = {key(r): r for r in read_tsv(a.old)}
    new = {key(r): r for r in read_tsv(a.new)}
    if set(old) != set(new):
        sys.exit(f"score diff: the two arms cover different genotypes ({len(set(old) ^ set(new))} differ)")
    changed = [(k, old[k], new[k]) for k in sorted(old) if old[k]["call"] != new[k]["call"]]
    fixed = sum(o["exact"] == "0" and n["exact"] == "1" for _, o, n in changed)
    broke = sum(o["exact"] == "1" and n["exact"] == "0" for _, o, n in changed)
    print(f"# {len(changed)} of {len(old)} genotypes changed: {fixed} now exact, {broke} no longer exact")
    print("tech\tassay\tstratum\tid\ttruth\told\tnew\told_exact\tnew_exact\told_gq\tnew_gq")
    for (tech, assay, stratum, gid), o, n in changed:
        print("\t".join([tech, assay, stratum, gid, o["truth"], o["call"], n["call"], o["exact"], n["exact"],
                         o["gq"], n["gq"]]))


HIST = ("<=-3", "-2", "-1", "0", "+1", "+2", ">=+3")


def hist(a):
    """Signed allele errors per (set, caller, tech, assay) from rows files: a histogram over HIST, and the +1 and -1
    shares with 95 % bootstrap CIs over genotypes (a genotype's alleles are resampled together)."""
    per = {}
    for f in a.rows:
        for r in read_tsv(f):
            if r["no_call"] != "1" and r["diffs"]:
                per.setdefault((r["set"], r["caller"], r["tech"], r["assay"]), []).append(
                    [int(x) for x in r["diffs"].split(",")])
    rng = random.Random(SEED)
    share = lambda gs, v: sum(x == v for g in gs for x in g) / max(1, sum(len(g) for g in gs))
    print("set\tcaller\ttech\tassay\tgenotypes\talleles\t" + "\t".join(HIST) + "\tplus1\tplus1_ci\tminus1\tminus1_ci")
    for k, gs in sorted(per.items()):
        xs = [max(-3, min(3, x)) for g in gs for x in g]
        res = [[gs[rng.randrange(len(gs))] for _ in gs] for _ in range(B)]
        ci = {v: sorted(share(s, v) for s in res) for v in (1, -1)}
        print("\t".join([*k, str(len(gs)), str(len(xs)), *(str(xs.count(v)) for v in range(-3, 4)),
                         *(f"{share(gs, v):.3f}\t{ci[v][int(0.025 * B)]:.3f}-{ci[v][int(0.975 * B) - 1]:.3f}"
                           for v in (1, -1))]))


def filters(a):
    """Called genotypes per FILTER value and the share of them that are wrong, per (set, caller, tech, assay)."""
    per = {}
    for f in a.rows:
        for r in read_tsv(f):
            if r["no_call"] != "1":
                per.setdefault((r["set"], r["caller"], r["tech"], r["assay"], r.get("filter", "NA")), []).append(
                    r["exact"] == "0")
    print("set\tcaller\ttech\tassay\tfilter\tn\twrong\twrong_share")
    for k, w in sorted(per.items()):
        print("\t".join([*k, str(len(w)), str(sum(w)), f"{sum(w) / len(w):.3f}"]))


GQ_BINS = [(0, 10), (10, 20), (20, 30), (30, 50), (50, 99), (99, 10**9)]


def gq(a):
    """Error rate (1 - exact) per GQ bin over called genotypes, beside the rate the GQ claims (10^(-GQ/10))."""
    per = {}
    for f in a.rows:
        for r in read_tsv(f):
            if r["no_call"] == "1" or r["gq"] in ("NA", ".", ""):
                continue
            g = float(r["gq"])
            b = next(b for b in GQ_BINS if b[0] <= g < b[1])
            per.setdefault((r["set"], r["caller"], r["tech"], b), []).append((int(r["exact"]), g))
    print("set\tcaller\ttech\tgq_bin\tn\terror_rate\tclaimed_error")
    for (s, c, t, b), xs in sorted(per.items()):
        err = 1 - sum(e for e, _ in xs) / len(xs)
        claimed = statistics.mean(10 ** (-g / 10) for _, g in xs)
        print(f"{s}\t{c}\t{t}\t{b[0]}-{b[1] if b[1] < 10**9 else 'max'}\t{len(xs)}\t{err:.3f}\t{claimed:.4f}")


N_MIN = 20
GATE2 = "2 no cell (n >= 20, baseline outside new 95 % CI) drops > 0.02 vs baseline"


def drops(rows, bl, tr):
    """(counted, excused) exact/within1 drops > 0.02 of rows vs baseline bl; counted needs n >= N_MIN and the baseline
    value outside the row's CI. Each item: (drop, metric, tech, assay, stratum)."""
    counted, excused, compared = [], [], 0
    for r in rows:
        b = bl.get((r["set"], base(r["caller"]), r["tech"], r["assay"], r["stratum"]))
        if not (b and tr(r)):
            continue
        compared += 1
        for m in ("exact", "within1"):
            d = float(b[m]) - float(r[m])
            if d <= 0.02:
                continue
            lo, hi = (float(x) for x in r[f"{m}_ci"].split("-"))
            item = (d, m, r["tech"], r["assay"], r["stratum"])
            (counted if int(r["n"]) >= N_MIN and not lo <= float(b[m]) <= hi else excused).append(item)
    return counted, excused, compared


def gates(a):
    short = read_tsv(a.short) if a.short else []
    long = read_tsv(a.long) if a.long else []
    rows = short + long
    tr = lambda r, c=None: r["caller"] == (c or a.tralala)
    out = []
    ehs = getattr(a, "eh", "expansionhunter")  # a TAG in --eh must match exactly; a bare name matches any TAG
    na1 = f"N/A (no short rows for {a.tralala})"

    def gate1(strata, rule_eh):
        """(verdict, detail) over the reseq2 cells of `strata`; rule_eh: >= EH - 0.02 or >= 0.80, else >= 0.80."""
        v1 = {(r["set"], r["stratum"]): (float(r["exact"]), f"{r['exact_ci']}] n={r['n']}") for r in short
              if tr(r) and r["tech"] == "sr-reseq2" and r["stratum"] in strata}
        eh, dead = {}, []
        for r in short:
            if r["tech"] == "sr-reseq2" and r["stratum"] in strata and (
                    r["caller"] == ehs if ":" in ehs else base(r["caller"]) == ehs):
                k = (r["set"], r["stratum"])
                if k in eh:
                    sys.exit(f"gates: two {ehs} rows for {'/'.join(k)}; pass one EH TAG with --eh")
                eh[k] = float(r["exact"])
                if float(r["no_call"]) >= 1.0:
                    dead.append(f"{ehs} {k[1]}")
        dead += [f"{r['caller']} {r['stratum']}" for r in short if tr(r) and r["tech"] == "sr-reseq2"
                 and r["stratum"] in strata and float(r["no_call"]) >= 1.0]
        if dead and rule_eh:  # an empty call set scores 0 == 0 against an empty EH: never a pass
            return False, "no calls (no_call 1.000) in " + ", ".join(sorted(dead))
        if not rule_eh:
            return (all(v >= 0.80 for v, _ in v1.values()) if v1 else None,
                    "; ".join(f"{k[1]} {v:.3f} [{ci}" for k, (v, ci) in sorted(v1.items())) or na1)
        missing = sorted(set(eh) - set(v1))  # EH judged a stratum the caller has no row for: never a silent pass
        ok1 = lambda k, v: v >= 0.80 or (k in eh and v >= eh[k] - 0.02)  # noqa: E731
        d1 = "; ".join(f"{k[1]} {v:.3f} [{ci} EH " + (f"{eh[k]:.3f}" if k in eh else "none (>= 0.80 only)")
                       for k, (v, ci) in sorted(v1.items()))
        if missing:
            d1 += "; no caller row for " + ", ".join("/".join(k) for k in missing)
        return (all(ok1(k, v) for k, (v, _) in v1.items()) and not missing) if v1 else None, d1 or na1

    g1 = gate1(G1_STRATA, True)
    if g1[0] is None and any(tr(r) and r["tech"] == "sr-reseq2" and r["stratum"] in CMP_STRATA for r in short):
        g1 = (False, "no normal_cmp/intermediate_cmp cells for the caller: --short was scored before 0ce223b; rescore it")
    out = [("1 short reseq2 normal/intermediate (comparable genotypes) exact >= EH - 0.02 or >= 0.80", *g1)]
    info = ("info gate 1 on all genotypes (incl. multi-segment loci where EH scores one segment)", *gate1(CMP_STRATA, True))
    legacy = ("legacy gate 1 (v0.2.0) short reseq2 normal/intermediate exact >= 0.80", *gate1(CMP_STRATA, False))
    if a.baseline:
        # keyed by caller NAME (TAG dropped): baseline rows carry e.g. tralala_caller:it0, the rung's rows another TAG
        bl, tags = {}, {}
        for r in (r for f in a.baseline for r in read_tsv(f)):
            tags.setdefault(base(r["caller"]), set()).add(r["caller"])
            if len(tags[base(r["caller"])]) > 1:
                sys.exit(f"gates: baseline has {sorted(tags[base(r['caller'])])}; pass one arm (TAG) per caller")
            k = (r["set"], base(r["caller"]), r["tech"], r["assay"], r["stratum"])
            if k in bl:
                sys.exit(f"gates: two baseline rows for {'/'.join(k)}; pass one arm per caller")
            bl[k] = r
        counted, excused, compared = drops(rows, bl, tr)
        worst = max(counted, default=None)
        detail = (f"worst drop {worst[0]:+.3f} ({worst[1]} {'/'.join(worst[2:])})" if worst else "no counted drop")
        detail += f"; {len(excused)} drop(s) > 0.02 excused (n < {N_MIN} or baseline inside the new CI)"
        if excused:
            ex = max(excused)
            detail += f", worst {ex[0]:+.3f} ({ex[1]} {'/'.join(ex[2:])})"
        if a.stress:
            stress, _, _ = drops([r for f in a.stress for r in read_tsv(f)], bl, tr)
            detail += f"; stress: {len(stress)} cells would fail (report only)"
        if not compared:  # caller/tag or set label matches no baseline cell: nothing was checked
            detail = f"no cell of {a.tralala} matches the baseline (check --tralala and --set labels)" + (
                detail[detail.index("; stress:"):] if "; stress:" in detail else "")
        out.append((GATE2, bool(compared) and not counted, detail))
    else:
        out.append((GATE2, None, "N/A (no --baseline: this run is the baseline)"))
    arms = []
    for arm in (a.tralala, a.pack):
        lr = [r for r in long if tr(r, arm) and r["plus1"] != "NA" and r["stratum"] != "na"]
        n = sum(int(r["n"]) for r in lr) or 1
        p1 = sum(float(r["plus1"]) * int(r["n"]) for r in lr) / n
        m1 = sum(float(r["minus1"]) * int(r["n"]) for r in lr) / n
        arms.append((arm, bool(lr) and p1 < 2 * m1, f"{arm} +1 {p1:.3f} vs -1 {m1:.3f}" if lr else f"{arm} no rows"))
    out.append(("3 long +1 share < 2 x -1 share (both arms)", all(ok for _, ok, _ in arms) if long else None,
                "; ".join(d for *_, d in arms) + " (genotype-weighted)"))
    pk = [r for r in rows if tr(r, a.pack) and r["stratum"] in a.clean.split(",")]
    if pk:
        worst = min(pk, key=lambda r: float(r["exact"]))
        out.append(("4 tralala_pack REPCN == truth on clean genotypes", all(float(r["exact"]) == 1 for r in pk),
                    f"min exact {worst['exact']} ({worst['tech']}/{worst['assay']}/{worst['stratum']}), "
                    f"{sum(int(r['n']) for r in pk)} genotypes"))
    else:
        out.append(("4 tralala_pack REPCN == truth on clean genotypes", None, "N/A (no tralala_pack rows)"))
    for name, ok, detail in out:
        verdict = "N/A" if ok is None else ("PASS" if ok else "FAIL")
        print(f"gate {name}: {verdict}" + ("" if a.sealed and ok is not None else f" | {detail}"))
    for name, ok, detail in (info, legacy):  # not "gate ...": scripts grepping ^gate see only the live rule
        print(f"{name}: {'N/A' if ok is None else ('PASS' if ok else 'FAIL')}" + ("" if a.sealed and ok is not None else f" | {detail}"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for kind in ("short", "long"):
        p = sub.add_parser(kind)
        p.add_argument("work", type=Path)
        p.add_argument("--callers", required=True)
        p.add_argument("--set", default="tuning")
        p.add_argument("--rows", help="also write per-genotype rows here")
        p.add_argument("--kinds", help="long: only cases of these kinds (comma list, e.g. wgs,cas9)")
        p.set_defaults(kind=kind, fn=table)
    d = sub.add_parser("diff")
    d.add_argument("old")
    d.add_argument("new")
    d.set_defaults(fn=diff)
    for name, fn in (("hist", hist), ("filters", filters)):
        h = sub.add_parser(name)
        h.add_argument("rows", nargs="+")
        h.set_defaults(fn=fn)
    g = sub.add_parser("gq")
    g.add_argument("rows", nargs="+")
    g.set_defaults(fn=gq)
    t = sub.add_parser("gates")
    t.add_argument("--short")
    t.add_argument("--long")
    t.add_argument("--baseline", nargs="*")
    t.add_argument("--stress", action="append", help="long TSV of a stress set: gate 2 reports its drops, never gates")
    t.add_argument("--clean", default="normal", help="comma list of strata whose genotypes count as clean (gate 4)")
    t.add_argument("--sealed", action="store_true", help="verdict lines only (held-out)")
    t.add_argument("--tralala", default="tralala_caller", help="the caller spec gates 1-3 judge")
    t.add_argument("--pack", default="tralala_pack", help="the caller spec gate 4 judges")
    t.add_argument("--eh", default="expansionhunter", help="the caller whose --short rows set gate 1's EH - 0.02 bar")
    t.set_defaults(fn=gates)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
