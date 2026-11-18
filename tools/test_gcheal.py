import json
import random
import tempfile
import unittest
from pathlib import Path

import gcheal


def sweep(d):
    rng = random.Random(1)
    flank = lambda n: "".join(rng.choice("ACGT") for _ in range(n))  # noqa: E731
    hap = flank(400) + "GCG" * 40 + flank(400)  # tract [400, 520)
    (d / "reads").mkdir(parents=True)
    (d / "haplotypes.fa").write_text(f">L.c1.1\n{hap}\n")
    unit = [{"hap": [400 + 3 * i, 403 + 3 * i], "symbol": "GCG"} for i in range(40)]
    (d / "truth.json").write_text(json.dumps([{"locus": "L", "haplotype": "L.c1.1", "map": [{"hap": [0, 400]}] + unit}]))
    man, r1, r2 = ["read_id\thap\thap_start\thap_end\tstrand"], [], []
    damage = lambda s: "".join("A" if i % 7 == 0 else c for i, c in enumerate(s))  # noqa: E731 - about 22 edits
    comp = str.maketrans("ACGTN", "TGCAN")
    for i, (s, bad, strand) in enumerate([(380, True, "+"), (390, True, "-"), (20, False, "+"), (40, False, "-"),
                                          (600, False, "+"), (610, False, "+")]):
        e = s + 300
        start, end = hap[s:s + 151], hap[e - 151:e].translate(comp)[::-1]
        if bad:
            start = damage(start)  # the read at the fragment start crosses the tract
        man.append(f"r{i}\tL.c1.1\t{s}\t{e}\t{strand}")
        a, b = (start, end) if strand == "+" else (end, start)  # R1 is the start read on "+", R2 on "-"
        r1.append((f"r{i}", a))
        r2.append((f"r{i}", b))
    man.append("adapter\t.\t.\t.\t.")  # adapter-only pair: skipped, not a crash
    r1.append(("adapter", "N" * 151))
    r2.append(("adapter", "N" * 151))
    (d / "reads" / "L0.reseq2.manifest.tsv").write_text("\n".join(man) + "\n")
    for mate, rs in (("R1", r1), ("R2", r2)):
        (d / "reads" / f"L0.reseq2.{mate}.fastq").write_text("".join(f"@{n}\n{s}\n+\n{'I' * len(s)}\n" for n, s in rs))
    return hap


class GcHeal(unittest.TestCase):
    def test_heals_damaged_crossing_reads_only_and_is_deterministic(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            hap = sweep(d)
            r = gcheal.heal(d, "L", Path(t) / "o1", sub=0.0)
            self.assertEqual((r["healed"], r["p"]), (2, 1.0))  # 2 damaged crossing reads, clean flanks -> p = 1
            out = (Path(t) / "o1" / "L0.reseq2.R1.fastq").read_text().splitlines()
            self.assertEqual(out[1], hap[380:531])  # "+" start read redrawn as the haplotype window (sub 0)
            out2 = (Path(t) / "o1" / "L0.reseq2.R2.fastq").read_text().splitlines()
            self.assertEqual(out2[5], hap[390:541])  # "-" fragment: its start read is R2, redrawn the same way
            self.assertEqual(out[3], "I" * 151)  # quality kept
            self.assertEqual(out[9], (d / "reads" / "L0.reseq2.R1.fastq").read_text().splitlines()[9])  # flank read untouched
            gcheal.heal(d, "L", Path(t) / "o2", sub=0.01)
            gcheal.heal(d, "L", Path(t) / "o3", sub=0.01)
            for mate in ("R1", "R2"):
                self.assertEqual((Path(t) / "o2" / f"L0.reseq2.{mate}.fastq").read_bytes(),
                                 (Path(t) / "o3" / f"L0.reseq2.{mate}.fastq").read_bytes())

    def test_refuses_own_reads_dir(self):
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "sw")
            with self.assertRaises(SystemExit):
                gcheal.heal(Path(t) / "sw", "L", Path(t) / "sw" / "reads")

    def test_edit_distance_and_unknown_locus(self):
        self.assertEqual([gcheal.lev("ACGT", x) for x in ("ACGT", "AGGT", "ACT", "AACGT")], [0, 1, 1, 1])
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "sw")
            with self.assertRaises(SystemExit):
                gcheal.heal(Path(t) / "sw", "NOPE", Path(t) / "o")


if __name__ == "__main__":
    unittest.main()
