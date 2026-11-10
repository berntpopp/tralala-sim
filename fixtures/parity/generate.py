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
