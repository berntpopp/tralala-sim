"""Write MucOneUp parity fixtures for crates/tralala-core/tests/parity.rs.

MucOneUp is used as an oracle only (run, never copied). See README.md for the exact command.
"""

import argparse
import json
import math
import sys
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--muconeup", required=True, help="MucOneUp source tree at commit e85ccdf")
p.add_argument("--pack", required=True, help="tralala packs/ADTKD_MUC1/pack.json")
p.add_argument("--out", required=True)
args = p.parse_args()

root = Path(args.muconeup).resolve()
sys.path.insert(0, str(root))
import muc_one_up  # noqa: E402
from muc_one_up.mutate import apply_changes_to_repeat  # noqa: E402
from muc_one_up.read_simulator.pcr_bias import PCRBiasModel  # noqa: E402
from muc_one_up.simulate import simulate_from_chains  # noqa: E402
from muc_one_up.type_defs import RepeatUnit  # noqa: E402

assert Path(muc_one_up.__file__).resolve().is_relative_to(root), muc_one_up.__file__
cfg = json.loads((root / "config.json").read_text())
pack = json.loads(Path(args.pack).read_text())
out = Path(args.out)
repeats = cfg["repeats"]

# G1: every MucOneUp mutation on every allowed unit -> mutated unit.
rows = ["variant\tunit\texpected"]
for name, m in sorted(cfg["mutations"].items()):
    for u in sorted(m["allowed_repeats"]):
        seq = repeats[u]
        _, _, mutated = apply_changes_to_repeat(
            seq, [RepeatUnit(u)], 0, m["changes"], cfg, name, 0, len(seq)
        )
        rows.append(f"{name}\t{u}\t{mutated}")
(out / "g1_variants.tsv").write_text("\n".join(rows) + "\n")

# G8: fixed chains through simulate_from_chains; keep only the units (strip the flanks).
chains = [
    ["1", "2", "3", "4", "5", "C", "X", "X", "V", "6", "7", "8", "9"],
    ["1", "2", "3", "4p", "5", "C", "F", "X", "A", "B", "X", "V", "6p", "7", "8", "9"],
    ["1", "2", "3", "4", "5", "C", "X", "B", "D", "E", "C", "X", "G", "A", "X", "V", "V", "6p", "8", "9"],
]
trans = pack["segments"][0]["chain"]["transitions"]
for c in chains:  # chains must be legal for the tralala pack too
    assert all(trans.get(a, {}).get(b, 0) > 0 for a, b in zip(c, c[1:])), c
cfg["reference_assembly"] = "hg38"
const = cfg["constants"]["hg38"]
g8 = []
for c, hap in zip(chains, simulate_from_chains([[RepeatUnit(s) for s in c] for c in chains], cfg)):
    seq = hap.sequence
    assert seq.startswith(const["left"]) and seq.endswith(const["right"])
    g8.append({"chain": c, "core": seq[len(const["left"]) : len(seq) - len(const["right"])]})
(out / "g8_chains.json").write_text(json.dumps(g8, indent=1) + "\n")

# G9: deterministic PCR split, and MucOneUp's own slope definition
# (tests/read_simulator/test_pcr_bias.py: ln(n_long/n_short) per 60 bp at total 1e6).
rows = ["preset\te_max\talpha\tcycles\ttotal\tlen1\tlen2\tn1\tn2"]
cases = [(1000, 3000, 3000), (1000, 2000, 5000), (1000, 1500, 6000), (1000, 2000, 4000),
         (1000, 4000, 2000), (101, 2000, 4000), (1_000_000, 2000, 3000),
         (1_000_000, 2700, 4700), (1_000_000, 4000, 6000)]
for preset in ["default", "madritsch2025_r10", "no_bias"]:
    mdl = PCRBiasModel.from_preset(preset)
    for total, l1, l2 in cases:
        n1, n2 = mdl.compute_coverage_split(total, l1, l2)
        rows.append(f"{preset}\t{mdl.e_max!r}\t{mdl.alpha!r}\t{mdl.cycles}\t{total}\t{l1}\t{l2}\t{n1}\t{n2}")
(out / "g9_pcr.tsv").write_text("\n".join(rows) + "\n")

mdl = PCRBiasModel.from_preset("madritsch2025_r10")
for short, long in [(2000, 3000), (2700, 4700), (4000, 6000)]:
    ns, nl = mdl.compute_coverage_split(1_000_000, short, long)
    print(f"madritsch2025_r10 slope {short}-{long}: {math.log(nl / ns) / ((long - short) / 60):.5f}")

# G15/G16: assay modules. Haplotypes in gene orientation = left flank tail + units + right flank
# head (MucOneUp's hg38 constants, public reference), MucOneUp's dupC edit applied by unit index.
import random  # noqa: E402
import tempfile  # noqa: E402

from Bio.Restriction import Restriction  # noqa: E402
from Bio.Seq import Seq  # noqa: E402

from muc_one_up.analysis.snapshot_validator import SnapshotValidator  # noqa: E402
from muc_one_up.cli.analysis import run_orf_analysis_standalone  # noqa: E402
from muc_one_up.toxic_protein_detector import detect_toxic_protein_in_sequence  # noqa: E402
from muc_one_up.translate import find_orfs_in_memory  # noqa: E402

FLANK = 1000
left, right = const["left"][-FLANK:].upper(), const["right"][:FLANK].upper()
dupc = cfg["mutations"]["dupC"]
chain_a = ["1", "2", "3", "4", "5", "C"] + ["X"] * 14 + ["A", "X", "V", "6", "7", "8", "9"]
haps = [("a_normal", chain_a, None), ("a_dupC20", chain_a, 20),
        ("b_normal", chains[2], None), ("b_dupC7", chains[2], 7)]
seqs = {}
for name, c, at in haps:
    assert all(trans.get(a, {}).get(b, 0) > 0 for a, b in zip(c, c[1:])), c
    units = [repeats[u] for u in c]
    if at is not None:
        assert c[at - 1] in dupc["allowed_repeats"]
        u = units[at - 1]
        units[at - 1] = apply_changes_to_repeat(
            u, [RepeatUnit(c[at - 1])], 0, dupc["changes"], cfg, "dupC", 0, len(u))[2]
    seqs[name] = left + "".join(units) + right

toxic = cfg["toxic_protein_detection"]
kw = {"consensus": toxic["consensus_motif"], "identity_threshold": toxic["identity_threshold"],
      "expected_repeat_count": toxic["expected_repeat_count"], "key_residues": toxic["key_residues"],
      "w_repeat": toxic["weights"]["repeat"], "w_composition": toxic["weights"]["composition"],
      "toxic_detection_cutoff": toxic["toxic_cutoff"]}
motif = toxic["consensus_motif"]
# (left, variable region, right) peptides after tests/test_toxic_protein_detector.py, scored with
# the pack params: MucOneUp strips the flanks itself, tralala scores the region.
cases = [("", motif * 12, ""), ("", motif * 3, ""), ("LLLLL", motif * 5, "RRRRR"),
         ("", "XYZXYZXYZXYZ", ""), ("", "R" * 40, ""), ("", "RRRCCCHHHRRRCCCHHH", ""),
         ("MTSSV", motif[:12] + "AA" + motif * 2 + "PDTRPAPGSTAPPAHGVTSA" * 3, ""), ("", "", "")]
scores = [{"region": reg, **detect_toxic_protein_in_sequence(f"{lf}{reg}{rt}*", lf or None, rt or None, **kw)}
          for lf, reg, rt in cases]

with tempfile.TemporaryDirectory() as tmp:
    fa = Path(tmp) / "haps.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    run_orf_analysis_standalone(str(fa), tmp, "g15", 100, None, left, right, toxic)
    stats = json.loads((Path(tmp) / "g15.orf_stats.json").read_text())
orfs = []
for header, m in sorted(stats.items()):
    name, rest = header.split("_ORF.")
    span, strand = rest.split(" ")[1].split("(")
    start, stop = map(int, span.strip("[]").split("-"))
    orfs.append({"haplotype": name, "start": start, "stop": stop, "strand": strand[0], **m})

rng = random.Random(15)
rand = ["".join(rng.choice("ACGT") for _ in range(1200)) for _ in range(6)]
calls = [[[s, e] for s, e, st, _ in find_orfs_in_memory(r, min_len=60) if st == "+"] for r in rand]
(out / "g15_orf.json").write_text(json.dumps({
    "left": left, "right": right, "min_orf_aa": 100,
    "haplotypes": [{"name": n, "chain": c, "dupC": at} for n, c, at in haps],
    "scores": scores, "orfs": orfs,
    "random": [{"seq": r, "min_aa": 20, "orfs": o} for r, o in zip(rand, calls)],
}, indent=1) + "\n")

v = SnapshotValidator(cfg, "dupC")
g16 = []
for name, s in seqs.items():
    res = v.validate_complete_workflow(s)
    key = lambda p: (p["forward_pos"], p["reverse_pos"])  # noqa: E731
    ext = {key(r["amplicon"]): r["extension"] for r in res["snapshot_results"]}
    dig = res["digest_results"]
    sites = {key(p): p["site_count"] for p in dig["survivors"] + dig["digested"]}
    prods = [{"forward_pos": p["forward_pos"], "reverse_pos": p["reverse_pos"],
              "length": p["length"], "mutation_type": p["mutation_type"], "site_count": sites[key(p)],
              "next_base": ext.get(key(p), {}).get("next_base"),
              "fluorophore": ext.get(key(p), {}).get("fluorophore")}
             for p in res["pcr_results"]["products"]]
    g16.append({"haplotype": name, "mutation_detected": res["mutation_detected"],
                "survivors": dig["survivor_count"], "products": sorted(prods, key=key)})
digest = ["".join(rng.choice("GGCCAT") for _ in range(80)) for _ in range(40)]
(out / "g16_snapshot.json").write_text(json.dumps({
    "haplotypes": g16,
    "digest": [{"seq": d, "sites": len(Restriction.MwoI.search(Seq(d)))} for d in digest],
}, indent=1) + "\n")
