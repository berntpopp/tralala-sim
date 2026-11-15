#!/usr/bin/env python3
"""gate4-clean: perfect-read runs of every pack, for the pack-mode REPCN gate (v0.2.0 design 1, gate 4).

    python3 -I tools/gate4.py WORK --packs packs --fasta hg38.fa --adapters adapters [--seed S]
    scripts/bench-diverse-slurm.sh sim WORK ; ... call WORK tralala_pack   (BENCH_ARGS="--packs packs ...")
    python3 -I tools/gate4.py score WORK --caller tralala_pack[:TAG]

One run per pack x tech on hg38, XX: `sr` native paired 2 x 150 bp, 30x, and `hifi` native single-end 20 kb, 20x,
both with error_rate 0 and no stutter (adapters native_perfect_sr / native_perfect_hifi, written into WORK/adapters
next to a copy of --adapters). Both alleles are drawn from the pack's own length and class models (seeded), so
the set tests grammar counting, interruptions and class choice, not sizing. `score` keeps the genotypes whose
alleles are all covered whole by a read (truth AL + 2 x 20 bp anchors <= 150 bp for sr, <= 20 kb for hifi), counts
REPCN == truth REPCN on both alleles, and lists every failure and every excluded genotype.
Layout as tools/diverse.py (jobs.txt, strata.tsv with stratum `clean`, configs/<tech>/hg38-<pack>-XX-<cov>x.toml).
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
import score as sc  # noqa: E402  -- aliased: gate4.score is the subcommand
from sweep_long import case_seed, pack_files  # noqa: E402

SEED, ANCHOR = 20261116, 20
TECH = {  # tech: (adapter id, platform, params, aligner, coverage, longest coverable allele bp)
    "sr": ("native_perfect_sr", "illumina", 'read_len = "150", fragment_mean = "400", fragment_sd = "50"',
           "bwa_mem", 30, 150 - 2 * ANCHOR),
    "hifi": ("native_perfect_hifi", "pacbio", 'read_len = "20000"', "minimap2_hifi", 20, 20000 - 2 * ANCHOR),
}
ADAPTER = """# gate4-clean (tools/gate4.py): native reads without sequencing errors.
id       = "{id}"
platform = "{platform}"
kind     = "native"
params   = {{ {params}, error_rate = "0", qual = "40" }}
"""
RUN = """[run]
seed    = {seed}
out_dir = "{out}"
threads = 4

[reference.hg38]
fasta = "{fasta}"
align = "genome"

[sample]
build = "hg38"
sex   = "XX"
name  = "bench"

[[locus]]
pack     = "{pack}"
flank_bp = {flank}

[[library]]
kind     = "wgs"
coverage = {cov}.0
adapters = ["{adapter}"]
align    = {{ {adapter} = "{aligner}" }}
"""


def write(a):
    work = a.work.resolve()
    if work.exists():
        sys.exit(f"gate4: {work} exists; never overwrite a set")
    shutil.copytree(a.adapters, work / "adapters")
    jobs, strata = [], ["sweep_dir\tindex\tstratum\tpack\tbuild\tarm\tsex\tcoverage\tlengths\tnormal_max"]
    for tech, (aid, platform, params, aligner, cov, _) in TECH.items():
        (work / "adapters" / f"{aid}.toml").write_text(ADAPTER.format(id=aid, platform=platform, params=params))
        for p in pack_files(a.packs):
            pid = json.loads(p.read_text())["id"]
            name = f"hg38-{pid}-XX-{cov}x"
            cfg, out = work / "configs" / tech / f"{name}.toml", work / "runs" / tech / name
            cfg.parent.mkdir(parents=True, exist_ok=True)
            cfg.write_text(RUN.format(seed=case_seed(a.seed, f"{tech}/{name}"), out=out, fasta=a.fasta.resolve(),
                                      pack=p, flank=25000 if tech == "hifi" else 2000, cov=cov, adapter=aid,
                                      aligner=aligner))
            jobs.append(f"{cfg}\t{work / 'adapters'}")
            strata.append(f"{out}\t0\tclean\t{pid}\thg38\t{tech}\tXX\t{cov}\t.\t")
    (work / "jobs.txt").write_text("\n".join(jobs) + "\n")
    (work / "strata.tsv").write_text("\n".join(strata) + "\n")
    print(f"gate4: {len(jobs)} runs in {work}")


def verdicts(work, caller):
    """-> (passed, failed, excluded) genotype lists of (tech, pack, truth, call)."""
    name, _, tag = caller.partition(":")
    passed, failed, excluded = [], [], []
    for tech, (*_, longest) in TECH.items():
        for d in sorted((work / "runs" / tech).iterdir()):
            pack = d.name.split("-", 1)[1].rsplit("-", 2)[0]
            tsv = d / f"calls.{name}{'.' + tag if tag else ''}.tsv"
            rows = [dict(zip(*(ln.split("\t") for ln in (head, r))))
                    for head, *rs in [tsv.read_text().splitlines()] for r in rs] if tsv.exists() else []
            if not rows:
                failed.append((tech, pack, "?", "no calls file"))
                continue
            for r in rows:
                truth, call = r["truth_repcn"], r["eh_repcn"]
                if sc.na(pack, d.name.split("-", 1)[0], "") == "na":
                    excluded.append((tech, pack, truth, "repeat absent from this build's reference (patched pack)"))
                elif max(int(x) for x in r["truth_al_bp"].split("/")) > longest:
                    excluded.append((tech, pack, truth, f"allele {r['truth_al_bp']} bp > {longest}"))
                elif sc.scored(caller, r)["exact"]:  # pack arm: truth REPCN; catalogue arm: al_units (#87)
                    passed.append((tech, pack, truth, call))
                else:
                    failed.append((tech, pack, truth, call))
    return passed, failed, excluded


def score(a):
    passed, failed, excluded = verdicts(a.work.resolve(), a.caller)
    n = len(passed) + len(failed)
    print(f"gate4 {a.caller}: {len(passed)}/{n} clean genotypes REPCN == truth; {len(excluded)} excluded (not coverable)")
    for kind, rows in (("FAIL", failed), ("EXCLUDED", excluded)):
        for tech, pack, truth, call in rows:
            print(f"{kind}\t{tech}\t{pack}\ttruth {truth}\tcall {call}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    if len(sys.argv) > 1 and sys.argv[1] == "score":
        ap.add_argument("cmd")
        ap.add_argument("work", type=Path)
        ap.add_argument("--caller", default="tralala_pack")
        a = ap.parse_args()
        return score(a)
    ap.add_argument("work", type=Path)
    ap.add_argument("--packs", required=True, help="pack dir(s), colon-separated")
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--adapters", type=Path, required=True, help="adapters dir to copy (aligners/ included)")
    ap.add_argument("--seed", type=int, default=SEED)
    write(ap.parse_args())


if __name__ == "__main__":
    main()
