"""Locus-vote paired gate for the ld250 cell (caller spec 2026-11-30): python3 -I ldgate.py BASE CAND CELL [CANDCELL] [--flip]
Calls: CELL/runs/<arm>/<config>/bench/L0.cat.<tag>.tralala_pack/calls.vcf (a missing or empty one stops the gate; ldcall.sh, catalogue mode, ID = catalogue
id); CAND's calls come from CANDCELL when given (A/A: BASE on a SEEDSALT copy of the cell, same config names).
Per case, metrics: het2hom (het / hetlong case called one length), falsehet (hom case called two), len (an allele off the
truth by >= one unit: AL in bp vs ref_len + delta x period, sorted pairing). A locus with no record counts as wrong.
Per arm x metric: net = newly wrong - newly right per locus (all its cases and seeds), one-sided sign test over the loci
with net != 0 (k worse of m: P(Bin(m, .5) >= k)), Holm 0.05 over arm x metric; plus a locus-cluster bootstrap of the
error-rate change (cand - base) with its 95 % CI and pooled reg/imp for reference. --flip: also the
sign-flip permutation null of the per-locus nets (1,000 draws), the gate's false-alarm rate by construction (an implementation
check; the A/A run on independent salts is the real one). Prints LDGATE PASS / FAIL."""
import hashlib
import math
import random
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def ident():
    """First output line: the script's sha256 and the repo commit, so every gate verdict names the code that made it."""
    p = Path(__file__).resolve()
    sha = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    try:
        git = subprocess.run(["git", "-C", str(p.parent), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        git = "none"
    return f"# {p.name} sha256:{sha} git:{git}"


def read_calls(vcf):
    """A calls VCF's text; a missing file, a 0-byte file or one without a #CHROM header stops the gate (exit 2)."""
    text = vcf.read_text() if vcf.is_file() else ""
    if "\n#CHROM" not in "\n" + text:
        sys.exit(f"{Path(__file__).name}: missing or empty calls {vcf}")
    return text


args = [a for a in sys.argv[1:] if not a.startswith("--")]
if len(args) < 3:
    sys.exit(__doc__)
FLIP, BOOT = "--flip" in sys.argv, 2000
base, cand, cell = args[0], args[1], Path(args[2])
cell2 = Path(args[3]) if len(args) > 3 else cell
tags = {ln.split("\t")[0]: ln.rstrip("\n").split("\t") for ln in (cell / "tags.tsv").read_text().splitlines()[1:]}
def calls(vcf):
    got = {}
    for ln in read_calls(vcf).splitlines():
        if ln and ln[0] != "#":
            x = ln.split("\t"); fm = dict(zip(x[8].split(":"), x[9].split(":")))
            try: got[x[2]] = sorted(int(v) for v in fm["AL"].split(","))
            except (KeyError, ValueError): pass
    return got
def errs(al, case, locus, d1, d2):
    if al is None:
        return {"het2hom": case != "hom", "falsehet": case == "hom", "len": True}
    al = al * 2 if len(al) == 1 else al
    _, c, s, e, p, *_ = tags[locus]; p, ref = int(p), int(e) - int(s)
    truth = sorted((ref + d1 * p, ref + d2 * p))
    out = {"len": any(abs(a - t) >= p for a, t in zip(al, truth))}
    if case == "hom": out["falsehet"] = al[0] != al[1]
    else: out["het2hom"] = al[0] == al[1]
    return out
rows, missing, cache = [], defaultdict(int), {}
for ln in (cell / "expect.tsv").read_text().splitlines()[1:]:
    cfg, _sw, case, locus, per, d1, d2 = ln.split("\t")
    arm = cfg.split("-o66")[1].split("-oh")[0]
    got = []
    for tag, cl in ((base, cell), (cand, cell2)):
        k = (tag, cl, cfg)
        if k not in cache: cache[k] = calls(cl / "runs" / arm / cfg / "bench" / f"L0.cat.{tag}.tralala_pack" / "calls.vcf")
        a = cache[k].get(locus); missing[f"{cl.name}:{tag}"] += a is None
        got.append(errs(a, case, locus, int(d1), int(d2)))
    for m in got[0]:
        rows.append((arm, m, locus, got[0][m], got[1][m]))
def p_sign(k, m): return 1.0 if m == 0 else sum(math.comb(m, i) for i in range(k, m + 1)) / 2 ** m
def nets(sel):
    per = defaultdict(int)
    for _, _, loc, b, c in sel: per[loc] += int(c) - int(b)
    return per
fam = defaultdict(list)
for r in rows: fam[(r[0], r[1])].append(r)
tests = {}
print(ident())
print(f"#### {cell2.name}:{cand} vs {cell.name}:{base} (missing records: {dict(missing)})")
rng = random.Random(1)
for key, sel in sorted(fam.items()):
    per = nets(sel); ch = [v for v in per.values() if v]; k = sum(v > 0 for v in ch)
    reg = sum(c and not b for *_, b, c in sel); imp = sum(b and not c for *_, b, c in sel)
    locs = sorted({r[2] for r in sel}); by = defaultdict(list)
    for r in sel: by[r[2]].append(int(r[4]) - int(r[3]))
    bs = []
    for _ in range(BOOT):
        pick = [rng.choice(locs) for _ in locs]; n = sum(len(by[l]) for l in pick)
        bs.append(sum(sum(by[l]) for l in pick) / n)
    bs.sort(); d = sum(sum(v) for v in by.values()) / len(sel)
    tests[key] = (p_sign(k, len(ch)), per)
    print(*key, f"cases {len(sel)} loci {len(locs)} changed {len(ch)} worse {k} p_sign {tests[key][0]:.3g} "
          f"reg {reg} imp {imp} d_rate {d:+.4f} CI95 [{bs[int(.025 * BOOT)]:+.4f}, {bs[int(.975 * BOOT)]:+.4f}]")
def holm(ps):
    out, srt = [], sorted(ps.items(), key=lambda x: x[1])
    for j, (k, p) in enumerate(srt):
        if p > 0.05 / (len(srt) - j): break
        out.append(k)
    return out
veto = holm({k: v[0] for k, v in tests.items()})
for k in veto: print("VETO", *k)
if FLIP:  # sign-flip null of the whole gate: share of draws with any Holm rejection
    hits = 0
    for _ in range(1000):
        ps = {}
        for key, (_, per) in tests.items():
            ch = [v * rng.choice((-1, 1)) for v in per.values() if v]
            ps[key] = p_sign(sum(v > 0 for v in ch), len(ch))
        hits += bool(holm(ps))
    print(f"A/A sign-flip false-alarm rate {hits / 1000:.3f} (nominal <= 0.05)")
print("LDGATE", "FAIL" if veto else "PASS")
