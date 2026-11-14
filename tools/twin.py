#!/usr/bin/env python3
"""Twin configs (#59): simulate a real sample's own repeat genotypes, from a Weisburd 2023-style STR truth set.

    python3 -I tools/twin.py WORK --variants STR_truth_set.v1.variants.tsv.gz --negative negative_loci.bed.gz \
        --fasta hg38.fa --reseq-profile HG002-NovaSeq-PCRfree-4c.reseq [--coverage 40] [--reps 3] [--packs packs]

For every hg38 pack whose only segment is its repeat, the truth row on the same chromosome that overlaps the
pack interval with the same motif size and canonical motif gives the two haplotypes: a variant row its short and
long allele (NumRepeatsShortAllele/LongAllele, the reference allele included for HET), a negative (hom-ref) locus
the reference twice. Pack units = the pack's hg38 reference copies + (truth repeats - truth reference repeats),
so interval boundaries need not agree. A row whose NumRepeatsInT2T (the CHM13 haplotype) is neither allele
is skipped: one of its haplotypes is wrong. Writes WORK/configs/twin/hg38-<pack>.toml (a sweep of --reps identical points, each
child its own seed, XX, ReSeq2 WGS), WORK/jobs.txt (config<TAB>adapters, the diverse.py job format) and
WORK/twin.tsv (per pack: the matched truth row and the simulated lengths, or why the pack was skipped).
Simulate and call with scripts/bench-diverse-slurm.sh (REAL=REAL.cram genotypes the real reads against each
run's own catalogue and truth: calls.<caller>.real.tsv).
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench  # noqa: E402
import diverse  # noqa: E402
from pack_seq import revcomp, rotations  # noqa: E402

SEED = 20261114


def canonical(m):
    return min(rotations(m.upper()) + rotations(revcomp(m.upper())))


def truth_rows(variants, negative):
    """{chrom: [(start0, end, motif, ref_repeats, short, long, source, t2t_repeats or None)]} from both truth files."""
    out = {}
    with gzip.open(variants, "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            r = dict(zip(head, ln.rstrip("\n").split("\t")))
            ref = round(float(r["NumRepeatsInReference"]))
            t2t = r.get("NumRepeatsInT2T", "")
            out.setdefault(r["Chrom"], []).append((int(r["Start1Based"]) - 1, int(r["End1Based"]), r["Motif"], ref,
                                                   int(r["NumRepeatsShortAllele"]), int(r["NumRepeatsLongAllele"]),
                                                   r["HET_or_HOM_or_MULTI"], round(float(t2t)) if t2t else None))
    with gzip.open(negative, "rt") as f:
        for ln in f:
            c, s, e, motif = ln.split("\t")[:4]
            n = (int(e) - int(s)) // len(motif)
            out.setdefault(c, []).append((int(s), int(e), motif, n, n, n, "HOMREF", None))
    return out


def match(pack, rows):
    """((pack lengths [a, b], segment id), truth row) or (None, reason)."""
    if len(pack["segments"]) != 1 or pack["segments"][0]["kind"] != "repeat":
        # ponytail: multi-segment packs (HTT, FMR1, RFC1 ...) need per-segment truth; upgrade: map by segment bp.
        return None, "multi-segment pack"
    b = pack["builds"]["hg38"]
    seg = pack["segments"][0]["id"]
    L = diverse.unit_bp(pack, seg)
    unit = pack["units"][max(pack["segments"][0]["chain"]["start"], key=pack["segments"][0]["chain"]["start"].get)]
    hits = [r for r in rows.get(b["chrom"], []) if r[0] < b["end"] and r[1] > b["start0"]
            and len(r[2]) == L and canonical(r[2]) == canonical(unit)]
    if len(hits) != 1:
        return None, f"{len(hits)} truth rows overlap with motif {unit}"
    r = hits[0]
    if r[7] is not None and r[7] not in (r[4], r[5]):
        # CHM13 is one haplotype, so its T2T count must be one allele (spanning real reads agree with T2T, #59).
        # ponytail: rows without a T2T count (MULTI, SkippedValidation) go unchecked; upgrade: read-level recount.
        return None, f"truth {r[4]}/{r[5]} excludes the T2T (CHM13) count {r[7]}"
    ref = b["reference_allele"]["copies"]
    lens = [ref + r[4] - r[3], ref + r[5] - r[3]]
    if min(lens) < 1:
        return None, f"truth row {r} gives {lens} units"
    return (lens, seg), r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work")
    ap.add_argument("--variants", required=True)
    ap.add_argument("--negative", required=True)
    ap.add_argument("--fasta", required=True, help="hg38 FASTA")
    ap.add_argument("--reseq-profile", required=True)
    ap.add_argument("--coverage", type=float, default=40.0)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--packs", default=str(Path(__file__).resolve().parent.parent / "packs"))
    a = ap.parse_args()
    work = Path(a.work).resolve()
    adapters = work / "adapters-reseq2"
    bench.reseq_adapters(a.reseq_profile, adapters)
    rows = truth_rows(a.variants, a.negative)
    jobs, out = [], ["pack\tchrom\tstart0\tend\tstatus\ttruth\tlengths"]
    for path in sorted(Path(a.packs).glob("*/pack.json")):
        p = json.loads(path.read_text())
        if "hg38" not in p["builds"]:
            continue
        b = p["builds"]["hg38"]
        m, r = match(p, rows)
        if m is None:
            out.append(f"{p['id']}\t{b['chrom']}\t{b['start0']}\t{b['end']}\tskip\t{r}\t.")
            continue
        lens, seg = m
        haps = [{"copy": 1, "lengths": {seg: lens[0]}}, {"copy": 2, "lengths": {seg: lens[1]}}]
        cfg = work / "configs" / "twin" / f"hg38-{p['id']}.toml"  # scripts/bench-diverse-slurm.sh layout
        cfg.parent.mkdir(parents=True, exist_ok=True)
        cfg.write_text(diverse.RUN.format(seed=SEED, out=work / "runs" / "twin" / f"hg38-{p['id']}", build="hg38",
                                          fasta=Path(a.fasta).absolute(), sex="XX", pack=path.resolve(),
                                          coverage=a.coverage, library=bench.LIBRARY["short-reseq"],
                                          points=f"  {diverse.toml_value(haps)},\n" * a.reps))
        jobs.append(f"{cfg}\t{adapters}")
        out.append(f"{p['id']}\t{b['chrom']}\t{b['start0']}\t{b['end']}\tok\t{'|'.join(map(str, r))}\t"
                   f"{lens[0]}/{lens[1]}")
    (work / "jobs.txt").write_text("\n".join(jobs) + "\n")
    (work / "twin.tsv").write_text("\n".join(out) + "\n")
    print(f"twin: {len(jobs)} packs with a truth genotype, {len(out) - 1 - len(jobs)} skipped; {work}/twin.tsv")


if __name__ == "__main__":
    main()
