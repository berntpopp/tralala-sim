"""leakbase: pool-leak acceptance numbers for one caller tag over the multi-locus cells (tralala_pack calls, pack units).
Per row (sweep from the run column): EXPAND loci (expanded in every config by design, multimake.py): long call / truth and
n no-calls; HTT also caller paired_irr / truth paired fragments of the longest allele (irrtruth.py; calibrated: on one-locus
HTT BAMs the ratio is ~1). Every other locus is a possible leak receiver: an allele (sorted, pairwise against truth) called
> max(30 bp, min(50 % of its truth bp, 150 bp)) longer than truth is INFLATED; an allele called 0 with truth > 0 is ZEROED;
no-calls are counted per locus; VNTRs (period >= 20 bp) are listed apart. A missing raw row or a '.' paired_irr at HTT is a hard error.
    python3 -I tools/leakbase.py TAG CELL..."""
import collections, csv, statistics, subprocess, sys
from pathlib import Path
B = Path(__file__).resolve().parent  # irrtruth.py sits next to this tool
EXPAND = {"TOF_TBX1", "BPES_FOXL2", "FRDA_FXN", "SCA10_ATXN10", "HD_HTT"}
tag, cells = sys.argv[1], [Path(c) for c in sys.argv[2:]]
def units(s):
    try: u = sorted(int(x) for x in s.split("/"))
    except (AttributeError, ValueError): return None
    return u if len(u) == 2 else None
inf, zer, vntr, noc = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list), collections.Counter()
htt_r, htt_p, exp_r, n_cfg, htt_truth = [], [], collections.defaultdict(list), 0, set()
for cell in cells:
    for cf in sorted(cell.glob(f"runs/reseq2/*/calls.tralala_pack.{tag}.tsv")):
        n_cfg += 1
        for r in csv.DictReader(open(cf), delimiter="\t"):
            t, c, bp, loc = units(r["al_units"]), units(r["eh_repcn"]), units(r["truth_al_bp"]), r["locus"]
            if not t:
                continue
            lab = f"{cell.name.replace('tralala-', '')}/{cf.parent.name.split('-')[-1]}"
            if not c:
                noc[loc] += 1
                continue
            if loc in EXPAND:
                exp_r[loc].append(c[1] / t[1])
                if loc == "HD_HTT":
                    sw = Path(r["run"])
                    raw = {x["locus"]: x for x in csv.DictReader(open(sw / "bench" / f"L0.reseq2.{tag}.tralala_pack" / "calls.tsv"), delimiter="\t")}
                    pi = raw["HD_HTT"]["paired_irr"]  # KeyError on a missing row: hard error by design
                    if not pi.isdigit():
                        raise SystemExit(f"leakbase: HD_HTT paired_irr {pi!r} in {sw}")
                    out = subprocess.run([sys.executable, "-I", str(B / "irrtruth.py"), "HD_HTT", str(sw)], capture_output=True, text=True, check=True).stdout
                    tp = int(out.split("paired ")[1].split()[0])
                    htt_r.append(c[1] / t[1]); htt_p.append(int(pi) / max(1, tp)); htt_truth.add(t[1])
                continue
            per = sum(bp) / sum(t) if bp and sum(t) else 3.0
            for tu, cu in zip(t, c):
                if tu > 0 and cu == 0:
                    zer[loc].append(f"{lab}:{t}->{c}")
                elif (cu - tu) * per > max(30, min(0.5 * tu * per, 150)):
                    (vntr if per >= 20 else inf)[loc].append(f"{lab}:{t}->{c}")  # long-unit VNTR sizing error, not a pool leak
                    break
q = lambda v: f"median {statistics.median(v):.2f} [{min(v):.2f}-{max(v):.2f}] n={len(v)}" if v else "n=0"  # noqa: E731
print(f"## {tag}: {n_cfg} configs in {', '.join(c.name for c in cells)}")
print(f"HTT long (truth {sorted(htt_truth)}) call / truth {q(htt_r)}; paired_irr / truth paired {q(htt_p)}; > 1.3: {sum(x > 1.3 for x in htt_p)}/{len(htt_p)}; no-call {noc['HD_HTT']}")
for l in sorted(EXPAND - {"HD_HTT"}):
    print(f"{l} long call / truth {q(exp_r[l])}; no-call {noc[l]}")
for name, d in (("INFLATED", inf), ("ZEROED", zer), ("VNTR (period >= 20 bp) oversized", vntr)):
    print(f"{name} normal-locus rows: {sum(map(len, d.values()))} at {len(d)} loci")
    for l, v in sorted(d.items(), key=lambda kv: -len(kv[1])):
        print(f"  {l} {len(v)}: {' '.join(v[:8])}")
print("no-calls at normal loci: " + ", ".join(f"{l} {n}" for l, n in sorted(noc.items()) if l not in EXPAND))
