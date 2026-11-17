#!/usr/bin/env python3
"""prime3: the short-read 3'-degradation regression set (caller design section 4: a standing regression check).

    python3 -I tools/prime3.py WORK --packs packs --fasta hg38.fa --reseq-profile HG002.reseq [--seed S]
    scripts/bench-diverse-slurm.sh sim WORK ; ... call WORK tralala_caller tralala_pack
    python3 -I tools/score.py short WORK --callers ... --set prime3     (tech sr-mild / sr-harsh)

One sweep per pack x arm on hg38, XX, ReSeq2 2 x 150 bp at 30x, genotypes = tools/diverse.py strata `normal`,
`intermediate` and `beyond_2x` (an allele of 2 x read length). Arms `mild` and `harsh` are ReSeq2 plus a post step
(`degrade`, below) that rewrites R1/R2 in place, the model of the caller's crates/tralala-core/tests/
short_3prime_tests.rs: at distance d from the sequenced 3' end (the FASTQ end of every read) a base is substituted
with p = 0.001 + 0.02 exp(-d / 15) and its quality becomes phred(p); a fraction of reads (mild 0.25, harsh 0.70)
also get a 15-50 bp tail with substitution rate 0.15 / 0.30 at Q2-Q11. Names are kept, so origins and truth are
unchanged. Per read the RNG is seeded by sha256(seed / mate / name): the output is independent of read order.
Score exact on normal/intermediate and within10pct on beyond_2x (the read-length-limited stratum).
"""
import argparse
import hashlib
import json
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
import bench  # noqa: E402
import diverse  # noqa: E402

SEED = 20261117
ARMS = {"mild": (0.25, 0.15), "harsh": (0.70, 0.30)}  # (bad-tail read fraction, tail substitution rate)
STRATA = ("normal", "intermediate", "beyond_2x")
LIB = 'adapters = ["reseq2_{arm}"]\nalign    = {{ reseq2_{arm} = "bwa_mem_markdup" }}'  # ReSeq2 dups flagged


def degrade_read(seq, rng, frac, sub):
    """-> (seq, qual) of one read after 3' degradation (index len-1 is the sequenced 3' end)."""
    n = len(seq)
    tail = 15 + rng.randrange(36) if rng.random() < frac else 0
    out, qual = [], []
    for i, b in enumerate(seq):
        d = n - 1 - i
        if d < tail:
            p, q = sub, 2 + rng.randrange(10)
        else:
            p = 0.001 + 0.02 * math.exp(-d / 15)
            q = round(-10 * math.log10(p))
        if rng.random() < p and b in "ACGT":
            b = "ACGT"[("ACGT".index(b) + 1 + rng.randrange(3)) % 4]
        out.append(b)
        qual.append(chr(33 + q))
    return "".join(out), "".join(qual)


def degrade(a):
    for mate, path in enumerate(a.fastq, 1):
        lines = Path(path).read_text().splitlines()
        if len(lines) % 4:
            sys.exit(f"prime3: {path}: not 4-line FASTQ")
        for k in range(0, len(lines), 4):
            name = lines[k][1:].split()[0]
            rng = random.Random(int.from_bytes(hashlib.sha256(f"{a.seed}/{mate}/{name}".encode()).digest()[:8], "big"))
            lines[k + 1], lines[k + 3] = degrade_read(lines[k + 1].upper(), rng, a.frac, a.sub)
        Path(path).write_text("\n".join(lines) + "\n")


def write(a):
    work = Path(a.work).resolve()
    if work.exists():
        sys.exit(f"prime3: {work} exists; never overwrite a set")
    ad = work / "adapters"
    bench.reseq_adapters(a.reseq_profile, ad)
    base = (ad / "reseq2.toml").read_text()
    for arm, (frac, sub) in ARMS.items():
        post = json.dumps([["python3", "-I", str(Path(__file__).resolve()), "degrade", "{out_dir}/R1.fq",
                            "{out_dir}/R2.fq", "--seed", "{seed}", "--frac", str(frac), "--sub", str(sub)]])
        text = base.replace('id          = "reseq2"', f'id          = "reseq2_{arm}"', 1)
        if text == base or "\npost" in base:
            sys.exit("prime3: unexpected reseq2.toml layout (id line, or a post step already there)")
        (ad / f"reseq2_{arm}.toml").write_text(text.replace("\n[seed]", f"\npost = {post}\n\n[seed]", 1))
    jobs, rows = [], ["sweep_dir\tindex\tstratum\tpack\tbuild\tarm\tsex\tcoverage\tlengths\tnormal_max"]
    paths = diverse.pack_files(a.packs)  # colon-separated dirs, as diverse.py / gate4.py
    if not paths:
        sys.exit(f"prime3: no */pack.json under --packs {a.packs}")
    for path in paths:
        p = json.loads(path.read_text())
        st = [s for s in diverse.strata(p) if s[0] in STRATA] if "hg38" in p["builds"] else []
        for arm in ARMS if st else ():
            name = f"hg38-{p['id']}-XX-30x"
            cfg, out = work / "configs" / arm / f"{name}.toml", work / "runs" / arm / name
            cfg.parent.mkdir(parents=True, exist_ok=True)
            cfg.write_text(diverse.RUN.format(seed=a.seed, out=out, build="hg38", fasta=Path(a.fasta).resolve(),
                                              sex="XX", pack=path, coverage=30.0, library=LIB.format(arm=arm), emit="",
                                              points="".join(f"  {diverse.toml_value(h)},\n" for _, h in st)))
            jobs.append(f"{cfg}\t{ad}")
            for i, (label, haps) in enumerate(st):
                lens = "/".join(str(next(iter(h.get("lengths", {}).values()), h.get("class", "."))) for h in haps)
                rows.append(f"{out}\t{i}\t{label}\t{p['id']}\thg38\t{arm}\tXX\t30\t{lens}\t{diverse.normal_max(p)}")
    (work / "jobs.txt").write_text("\n".join(jobs) + "\n")
    (work / "strata.tsv").write_text("\n".join(rows) + "\n")
    print(f"prime3: {len(jobs)} sweeps, {len(rows) - 1} genotypes in {work}")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "degrade":
        ap = argparse.ArgumentParser(description="rewrite FASTQ files in place with 3' degradation")
        ap.add_argument("cmd")
        ap.add_argument("fastq", nargs="+")
        ap.add_argument("--seed", required=True)
        ap.add_argument("--frac", type=float, required=True)
        ap.add_argument("--sub", type=float, required=True)
        return degrade(ap.parse_args())
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work")
    ap.add_argument("--packs", required=True)
    ap.add_argument("--fasta", required=True, help="hg38 FASTA")
    ap.add_argument("--reseq-profile", required=True)
    ap.add_argument("--seed", type=int, default=SEED)
    write(ap.parse_args())


if __name__ == "__main__":
    main()
