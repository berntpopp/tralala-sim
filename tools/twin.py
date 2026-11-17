#!/usr/bin/env python3
"""Twin configs (#59): simulate a real sample's own repeat genotypes, from a Weisburd 2023-style STR truth set.

    python3 -I tools/twin.py WORK --variants STR_truth_set.v1.variants.tsv.gz --negative negative_loci.bed.gz \
        --fasta hg38.fa --reseq-profile HG002-NovaSeq-PCRfree-4c.reseq [--coverage 40] [--reps 3] [--packs packs]

For every hg38 pack whose only segment is its repeat (empty class placeholders aside), the truth row on the same chromosome that overlaps the
pack interval with the same motif size and canonical motif gives the two haplotypes: a variant row its short and
long allele (NumRepeatsShortAllele/LongAllele, the reference allele included for HET), a negative (hom-ref) locus
the reference twice. Pack units = the pack's hg38 reference copies + (truth repeats - truth reference repeats),
so interval boundaries need not agree; a one-repeat pack's haplotype is its hg38 reference structure with the
longest pure run resized to that length (ref_chain), so interruptions stay in place. A pack with several segments (fixed sequence, reference gap or more than
one repeat) parses its hg38 interval into segments as tools/smoke_packs.py does; each truth row goes to the
repeat segment whose bp span it overlaps with the same motif (match_segments), the others keep their reference
units. A row whose NumRepeatsInT2T (the CHM13 haplotype) is neither allele is skipped: one of its
haplotypes is wrong. Writes WORK/configs/twin/hg38-<pack>.toml (a sweep of --reps identical points, each
child its own seed, XX, ReSeq2 WGS), WORK/jobs.txt (config<TAB>adapters, the diverse.py job format) and
WORK/twin.tsv (per pack: the matched truth row and the simulated lengths, or why the pack was skipped).
Simulate and call with scripts/bench-diverse-slurm.sh (REAL=REAL.cram genotypes the real reads against each
run's own catalogue and truth: calls.<caller>.real.tsv).
"""
import argparse
import gzip
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench  # noqa: E402
import diverse  # noqa: E402
import smoke_packs  # noqa: E402
from pack_seq import Fasta, revcomp, rotations  # noqa: E402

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


def single(pack):
    """The repeat segment of a one-repeat pack (other segments only empty class placeholders), else None."""
    reps = [s for s in pack["segments"] if s["kind"] == "repeat"]
    ok = len(reps) == 1 and all(s["kind"] == "repeat" or (s["kind"] == "fixed" and not s["sequence"])
                                for s in pack["segments"])
    return reps[0] if ok else None


def ref_chain(pack, n):
    """The hg38 reference structure as a unit chain of n units: the longest pure run (the last on ties) takes the
    length change, so interruptions stay where the reference has them. Lengths alone let the grammar place them
    anywhere, and a misplaced CAA in a CAG run aligns as a mismatch real reads of the same genotype lack.
    None if the structure cannot absorb the change."""
    units = {v: k for k, v in pack["units"].items()}
    chain = []
    for t in pack["builds"]["hg38"]["reference_allele"].get("structure", "").split():
        m = re.fullmatch(r"\(([ACGTN]+)\)(\d+)|([ACGTN]+)", t)
        if not m or (m[1] or m[3]) not in units:
            return None
        chain.append([units[m[1] or m[3]], int(m[2] or 1)])
    if not chain:
        return None
    run = max(range(len(chain)), key=lambda i: (chain[i][1], i))
    chain[run][1] += n - sum(c for _, c in chain)
    if chain[run][1] < 1:
        return None
    return [u for u, c in chain for _ in range(c)]


def t2t_conflict(r):
    """Why a truth row is wrong, or None: CHM13 is one haplotype, so its T2T count must be one allele (spanning
    real reads agree with T2T, #59).
    ponytail: rows without a T2T count (MULTI, SkippedValidation) go unchecked; upgrade: read-level recount."""
    if r[7] is not None and r[7] not in (r[4], r[5]):
        return f"truth {r[4]}/{r[5]} excludes the T2T (CHM13) count {r[7]}"
    return None


def t2t_length_conflict(pack, used):
    """Why the matched rows misplace CHM13, or None: the CHM13 haplotype the rows give (hg38 interval + each row's
    T2T - reference repeats) must have the pack's T2T interval length, or the truth set's repeat boundaries are not
    the pack's (SCA8: a CTG row overlapping the CTA run counts 16 in hg38 but 9 in T2T, whose pure run is 9).
    Unchecked without a T2T build or a T2T count on every row."""
    t = pack["builds"].get("t2t")
    if t is None or any(r[7] is None for r in used):
        return None
    b = pack["builds"]["hg38"]
    got = b["end"] - b["start0"] + sum((r[7] - r[3]) * len(r[2]) for r in used)
    if got != t["end"] - t["start0"]:
        return f"truth puts CHM13 at {got} bp, the T2T interval is {t['end'] - t['start0']} bp"
    return None


def match(pack, rows, fa=None):
    """({segment id: [copy 1, copy 2] units}, [truth rows]) or (None, reason). fa: hg38 Fasta, read only
    for packs with several segments."""
    b = pack["builds"]["hg38"]
    s = single(pack)
    if s is None:
        spans, err = segment_spans(pack, fa)
        return (None, err) if spans is None else match_segments(b, rows, spans)
    seg = s["id"]
    L = diverse.unit_bp(pack, seg)
    unit = pack["units"][max(s["chain"]["start"], key=s["chain"]["start"].get)]
    hits = [r for r in rows.get(b["chrom"], []) if r[0] < b["end"] and r[1] > b["start0"]
            and len(r[2]) == L and canonical(r[2]) == canonical(unit)]
    if len(hits) != 1:
        return None, f"{len(hits)} truth rows overlap with motif {unit}"
    r = hits[0]
    if t2t_conflict(r):
        return None, t2t_conflict(r)
    ref = b["reference_allele"]["copies"]
    lens = [ref + r[4] - r[3], ref + r[5] - r[3]]
    if min(lens) < 1:
        return None, f"truth row {r} gives {lens} units"
    return {seg: lens}, [r]


def segment_spans(pack, fa):
    """[(repeat segment id, start0, end, reference units, commonest unit)] in hg38 coordinates, from the pack's
    own unique parse of the reference interval (tools/smoke_packs.py), or (None, reason)."""
    b = pack["builds"]["hg38"]
    if b.get("patches"):
        return None, "patched hg38 reference: segment spans are not genome coordinates"
    chains, err = smoke_packs.seg_reference(pack, b, fa)
    if err:
        return None, err
    pos, out = b["start0"], []
    for s in pack["segments"]:
        if s["kind"] == "repeat":
            ch = chains[s["id"]]
            n = sum(len(pack["units"][u]) for u in ch)
            out.append((s["id"], pos, pos + n, len(ch), pack["units"][max(sorted(set(ch)), key=ch.count)]))
        elif s["kind"] == "reference":
            n = s["builds"]["hg38"]["end"] - s["builds"]["hg38"]["start0"]
        else:
            n = len(s.get("sequence", ""))
        pos += n
    if pos != b["end"]:
        return None, f"segments end at {pos}, not the interval end {b['end']}"
    return out, None


def match_segments(b, rows, spans):
    """Each truth row overlapping the pack interval goes to the one repeat segment it overlaps with the same motif
    size and canonical motif: that segment gets its reference units + the truth delta, every other repeat segment
    its reference units. Skips a row on two segments, two rows on one segment, and a row that changes the
    genotype but matches no segment (a hom-ref row there is ignored).
    ponytail: truth rows are unphased, so every segment puts its short allele on copy 1; upgrade: a phased truth
    set (e.g. from the assemblies) if callers ever score segments jointly."""
    lens = {seg: [ref, ref] for seg, _, _, ref, _ in spans}
    used = {}
    for r in sorted(r for r in rows.get(b["chrom"], []) if r[0] < b["end"] and r[1] > b["start0"]):
        hits = [sp for sp in spans if r[0] < sp[2] and r[1] > sp[1] and len(r[2]) == len(sp[4])
                and canonical(r[2]) == canonical(sp[4])]
        if len(hits) > 1:
            return None, f"truth row {r} spans segments {'+'.join(h[0] for h in hits)}"
        if not hits:
            if r[3] == r[4] == r[5]:
                continue
            return None, f"truth row {r} matches no repeat segment by span and motif"
        seg, _, _, ref, _ = hits[0]
        if t2t_conflict(r):
            return None, t2t_conflict(r)
        if seg in used:
            return None, f"truth rows {used[seg]} and {r} both on segment {seg}"
        used[seg] = r
        lens[seg] = [ref + r[4] - r[3], ref + r[5] - r[3]]
        if min(lens[seg]) < 1:
            return None, f"truth row {r} gives {lens[seg]} units of {seg}"
    if not used:
        return None, f"0 truth rows overlap a repeat segment ({', '.join(f'{s[0]}:{s[4]}' for s in spans)})"
    return lens, [used[s] for s in sorted(used)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work")
    ap.add_argument("--variants", required=True)
    ap.add_argument("--negative", required=True)
    ap.add_argument("--fasta", required=True, help="hg38 FASTA")
    ap.add_argument("--reseq-profile", required=True)
    ap.add_argument("--coverage", type=float, default=40.0)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--packs", default=":".join(str(Path(__file__).resolve().parent.parent / d) for d in ("packs", "packs-region")))
    a = ap.parse_args()
    work = Path(a.work).resolve()
    adapters = work / "adapters-reseq2"
    bench.reseq_adapters(a.reseq_profile, adapters)
    rows = truth_rows(a.variants, a.negative)
    fa = Fasta(a.fasta)
    jobs, out = [], ["pack\tchrom\tstart0\tend\tstatus\ttruth\tlengths"]
    paths = diverse.pack_files(a.packs)  # colon-separated dirs, as diverse.py / gate4.py
    if not paths:
        sys.exit(f"twin: no */pack.json under --packs {a.packs}")
    for path in paths:
        p = json.loads(path.read_text())
        if "hg38" not in p["builds"]:
            continue
        b = p["builds"]["hg38"]
        lens, r = match(p, rows, fa)
        if lens is not None and t2t_length_conflict(p, r):
            lens, r = None, t2t_length_conflict(p, r)
        if lens is None:
            out.append(f"{p['id']}\t{b['chrom']}\t{b['start0']}\t{b['end']}\tskip\t{r}\t.")
            continue
        if single(p):
            (seg, v), = lens.items()
            chains = [ref_chain(p, n) for n in v]
            if None in chains:
                out.append(f"{p['id']}\t{b['chrom']}\t{b['start0']}\t{b['end']}\tskip\t"
                           f"{v} units do not fit the reference structure\t.")
                continue
            haps = [{"copy": c + 1, "chain": {seg: ch}} for c, ch in enumerate(chains)]
        else:
            # ponytail: multi-segment packs give lengths only, so the grammar places interruptions; upgrade: resize
            # the longest run of each segment's reference chain (segment_spans already parses it).
            haps = [{"copy": c + 1, "lengths": {s: v[c] for s, v in sorted(lens.items())}} for c in (0, 1)]
        cfg = work / "configs" / "twin" / f"hg38-{p['id']}.toml"  # scripts/bench-diverse-slurm.sh layout
        cfg.parent.mkdir(parents=True, exist_ok=True)
        cfg.write_text(diverse.RUN.format(seed=SEED, out=work / "runs" / "twin" / f"hg38-{p['id']}", build="hg38",
                                          fasta=Path(a.fasta).absolute(), sex="XX", pack=path.resolve(),
                                          coverage=a.coverage, library=bench.LIBRARY["short-reseq"], emit="",
                                          points=f"  {diverse.toml_value(haps)},\n" * a.reps))
        jobs.append(f"{cfg}\t{adapters}")
        out.append(f"{p['id']}\t{b['chrom']}\t{b['start0']}\t{b['end']}\tok\t"
                   f"{';'.join('|'.join(map(str, x)) for x in r)}\t"
                   f"{';'.join(f'{s}={v[0]}/{v[1]}' for s, v in sorted(lens.items()))}")
    (work / "jobs.txt").write_text("\n".join(jobs) + "\n")
    (work / "twin.tsv").write_text("\n".join(out) + "\n")
    print(f"twin: {len(jobs)} packs with a truth genotype, {len(out) - 1 - len(jobs)} skipped; {work}/twin.tsv")


if __name__ == "__main__":
    main()
