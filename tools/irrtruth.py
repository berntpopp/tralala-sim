"""irrtruth: truth in-repeat fragments of LOCUS's longest allele per sweep, body and PCR stutter molecules (gcheal.fragments).
paired = both mates (gcheal.RL bp) inside the tract; anchored = one inside, the other clear of it. Both haplotypes count
when they tie for the longest tract (a hom expansion), as a caller pools both. Sealed sets are refused (tract_bp is truth).
    python3 -I tools/irrtruth.py LOCUS SWEEP..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I drops the script's own directory
from gcheal import RL, fragments, haplotypes  # noqa: E402

loc = sys.argv[1]
for sw in map(Path, sys.argv[2:]):
    if any("_ho" in x or "heldout" in x for x in sw.resolve().parts):
        raise SystemExit(f"irrtruth: {sw} is a sealed set; truth allele lengths are not printed")
    hs, tr = haplotypes(sw, loc)
    span = {h: e - s for h, (s, e) in tr.items()}
    top = max(span.values())
    longs = {h for h, v in span.items() if v == top}
    p = a = 0
    for h, s, e, _ in fragments(sw, hs, tr).values():
        if not (h in longs or h.split(".stutter_")[0] in longs):
            continue
        ts, te = tr[h]
        ins = [ts <= x and x + RL <= te for x in (s, e - RL)]
        out = [x + RL <= ts or x >= te for x in (s, e - RL)]
        p += all(ins)
        a += (ins[0] and out[1]) or (ins[1] and out[0])
    print(f"{sw}\ttract_bp {top}\thaplotypes {len(longs)}\tpaired {p}\tanchored {a}")
