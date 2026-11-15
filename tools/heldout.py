#!/usr/bin/env python3
"""Held-out copy of a benchmark set: the same run configs with salted case names and fresh seeds.

    python3 -I tools/heldout.py short SRC DST --seed S --salt X   # a tools/diverse.py WORK (jobs.txt, strata.tsv)
    python3 -I tools/heldout.py long  SRC DST --seed S --salt X   # a tools/sweep_long.py WORK (cases.tsv, <case>/run.toml)

Every byte of each config except the case name, its out_dir and the [run] seed is copied, so the held-out set has
the tuning set's genotypes, packs, libraries and generators; only the random draws differ. The new name is
<name>-<salt> (short; the build prefix and -XY- stay where bench-diverse-slurm.sh reads them) or <case>.<salt>
(long), and its seed is sweep_long.case_seed(S, new name). Configs only: simulate and call as for the tuning set.
"""
import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from sweep_long import case_seed  # noqa: E402


def rewrite(text, seed, old_out, new_out):
    """The config with its one [run] seed and its out_dir replaced; anything else stops."""
    text, n = re.subn(r"(?m)^(seed\s*=\s*)\d+$", lambda m: f"{m.group(1)}{seed}", text)
    if n != 1:
        sys.exit(f"heldout: {n} seed lines, want 1")
    quoted = f'"{old_out}"'
    if text.count(quoted) != 1:
        sys.exit(f"heldout: out_dir {quoted} not found exactly once")
    return text.replace(quoted, f'"{new_out}"')


def short(src, dst, seed, salt):
    jobs, renamed = [], {}
    for line in (src / "jobs.txt").read_text().splitlines():
        cfg, adapters = line.split("\t")
        cfg = Path(cfg)
        arm, name = cfg.parent.name, cfg.stem
        new = f"{name}-{salt}"
        old_run, new_run = src / "runs" / arm / name, dst / "runs" / arm / new
        out = dst / "configs" / arm / f"{new}.toml"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(rewrite(cfg.read_text(), case_seed(seed, new), old_run, new_run))
        jobs.append(f"{out}\t{adapters}")
        renamed[str(old_run)] = str(new_run)
    (dst / "jobs.txt").write_text("\n".join(jobs) + "\n")
    head, *rows = (src / "strata.tsv").read_text().splitlines()
    fixed = []
    for r in rows:
        f = r.split("\t")
        if f[0] not in renamed:
            sys.exit(f"heldout: strata.tsv sweep {f[0]} is not in jobs.txt")
        fixed.append("\t".join([renamed[f[0]], *f[1:]]))
    (dst / "strata.tsv").write_text("\n".join([head, *fixed]) + "\n")
    return len(jobs)


def long(src, dst, seed, salt):
    head, *rows = (src / "cases.tsv").read_text().splitlines()
    cols = head.split("\t")
    if cols[0] != "case" or cols[-1] != "seed":
        sys.exit("heldout: cases.tsv must start with case and end with seed")
    out = [head]
    for r in rows:
        f = r.split("\t")
        new, s = f"{f[0]}.{salt}", case_seed(seed, f"{f[0]}.{salt}")
        cfg = dst / new / "run.toml"
        cfg.parent.mkdir(parents=True, exist_ok=True)
        cfg.write_text(rewrite((src / f[0] / "run.toml").read_text(), s, src / f[0] / "out", dst / new / "out"))
        out.append("\t".join([new, *f[1:-1], str(s)]))
    (dst / "cases.tsv").write_text("\n".join(out) + "\n")
    return len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("kind", choices=["short", "long"])
    ap.add_argument("src", type=Path)
    ap.add_argument("dst", type=Path)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--salt", required=True)
    a = ap.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9]+", a.salt):
        sys.exit("heldout: --salt is letters and digits only")
    src, dst = a.src.resolve(), a.dst.resolve()
    if dst.exists():
        sys.exit(f"heldout: {dst} exists; never overwrite a set")
    n = (short if a.kind == "short" else long)(src, dst, a.seed, a.salt)
    print(f"heldout: {n} {a.kind} configs in {dst} (seed {a.seed}, salt {a.salt})")


if __name__ == "__main__":
    main()
