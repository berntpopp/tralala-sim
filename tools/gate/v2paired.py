"""Paired gate for the onehet66 v2 cells: python3 -I v2paired.py BASE CAND CELL... (cell dirs with expect.tsv + bench calls).
Per case, an error is het->hom (het case called one length) or false het (hom case called two); base and cand calls of the SAME
reads are paired. Per stratum: n_reg (cand wrong, base right), n_imp (the reverse), exact one-sided McNemar p for regression.
Rule (proposed, Gemini review 2026-11-29): (1) pooled per cell x metric: Holm over all cell x metric tests at 0.05, one-sided
regression; (2) cell x period strata: Holm at 0.05; (3) per row (arm x period x units x class): veto only if n_reg - n_imp >= 4
and p < 0.01. PASS = no veto at any level. A case whose VCF record has no REPCN (no-call) is skipped and counted; a missing
or empty calls.vcf stops the gate (exit 2)."""
import hashlib
import math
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


if len(sys.argv) < 4:
    sys.exit(__doc__)
base, cand, *cells = sys.argv[1:]
def call(vcf):
    for ln in read_calls(vcf).splitlines():
        if ln and ln[0] != "#":
            x = ln.split("\t"); fm = dict(zip(x[8].split(":"), x[9].split(":")))
            try: cn = sorted(int(v) for v in fm["REPCN"].split("/"))
            except (KeyError, ValueError): return None
            return cn * 2 if len(cn) == 1 else cn
    return None
def p_reg(r, i):  # one-sided exact McNemar: P(X >= r | X ~ Bin(r + i, 0.5))
    d = r + i
    return 1.0 if d == 0 else sum(math.comb(d, k) for k in range(r, d + 1)) / 2 ** d
rows, skipped = defaultdict(lambda: [0, 0]), 0
for cell in cells:
    c = Path(cell)
    for ln in (c / "expect.tsv").read_text().splitlines()[1:]:
        cfg, sw, case, _loc, per, *_ = ln.split("\t")
        arm = cfg.split("-o66")[1].split("-oh")[0]; cls, units = case[:3], int(case[3:])
        b = c / "runs" / arm / cfg / f"sweep-{int(sw):04d}" / "bench"
        got = []
        for t in (base, cand):
            fs = list(b.glob(f"*.{t}.tralala_pack/calls.vcf"))
            got.append(call(fs[0] if fs else b / f"<no {t} calls>"))
        if None in got: skipped += 1; continue
        err = [(cls == "het" and g[0] == g[1]) or (cls == "hom" and g[0] != g[1]) for g in got]
        if err[0] == err[1]: continue
        k = (c.name, "het2hom" if cls == "het" else "falsehet", arm, int(per), units, cls)
        rows[k][0 if err[1] else 1] += 1
def agg(keyf):
    a = defaultdict(lambda: [0, 0])
    for k, (r, i) in rows.items(): a[keyf(k)][0] += r; a[keyf(k)][1] += i
    return a
def holm(tests):
    ps = sorted((p_reg(*v), k) for k, v in tests.items()); m = len(ps); bad = []
    for j, (p, k) in enumerate(ps):
        if p > 0.05 / (m - j): break
        bad.append((k, p))
    return bad
pooled, strata = agg(lambda k: (k[0], k[1])), agg(lambda k: (k[0], k[1], k[3]))
print(ident())
print(f"#### {cand} vs {base} (paired; skipped {skipped} cases missing a call)")
for k, (r, i) in sorted(pooled.items()): print("pooled", *k, f"reg {r} imp {i} p_reg {p_reg(r, i):.3g}")
v1, v2 = holm(pooled), holm(strata)
v3 = [(k, r, i) for k, (r, i) in rows.items() if r - i >= 4 and p_reg(r, i) < 0.01]
for k, p in v1: print("VETO pooled", *k, f"p {p:.3g}")
for k, p in v2: print("VETO stratum", *k, f"p {p:.3g}")
for k, r, i in v3: print("VETO row", *k, f"reg {r} imp {i}")
print("PAIRED_GATE", "FAIL" if v1 or v2 or v3 else "PASS")
