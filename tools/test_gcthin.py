import tempfile
import unittest
from pathlib import Path

import gcthin
from test_gcheal import sweep


def add_tract_fragments(d, n=40):
    """n extra pairs whose start lies inside the tract [400, 520)."""
    hap = (d / "haplotypes.fa").read_text().split("\n")[1]
    comp = str.maketrans("ACGTN", "TGCAN")
    man = (d / "reads" / "L0.reseq2.manifest.tsv").read_text().rstrip("\n").split("\n")
    for i in range(n):
        s, e = 410 + i, 710 + i
        man.append(f"t{i}\tL.c1.1\t{s}\t{e}\t+")
        for mate, seq in (("R1", hap[s:s + 151]), ("R2", hap[e - 151:e].translate(comp)[::-1])):
            with open(d / "reads" / f"L0.reseq2.{mate}.fastq", "a") as fh:
                fh.write(f"@t{i}\n{seq}\n+\n{'I' * 151}\n")
    (d / "reads" / "L0.reseq2.manifest.tsv").write_text("\n".join(man) + "\n")


def names(path):
    return path.read_text().split("\n")[0::4][:-1]


class GcThin(unittest.TestCase):
    def test_drops_only_fragments_with_an_end_in_a_gc_rich_tract(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            sweep(d)
            add_tract_fragments(d)
            r = gcthin.thin(d, "L", Path(t) / "all", p=1.0)
            self.assertEqual((r["in_tract"], r["dropped"], r["skipped"]), (40, 40, False))
            kept = names(Path(t) / "all" / "L0.reseq2.R1.fastq")
            self.assertEqual(kept, ["@r0", "@r1", "@r2", "@r3", "@r4", "@r5", "@adapter"])  # flank and crossing-only pairs kept
            self.assertEqual(names(Path(t) / "all" / "L0.reseq2.R2.fastq"), kept)
            man = (Path(t) / "all" / "L0.reseq2.manifest.tsv").read_text()
            self.assertNotIn("t0\t", man)
            self.assertIn("r0\t", man)
            self.assertEqual(gcthin.thin(d, "L", Path(t) / "none", p=0.0)["dropped"], 0)

    def test_deterministic_partial_drop_and_skip(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            sweep(d)
            add_tract_fragments(d)
            a = gcthin.thin(d, "L", Path(t) / "a", p=0.5)
            b = gcthin.thin(d, "L", Path(t) / "b", p=0.5)
            self.assertEqual(a, b)
            self.assertTrue(0 < a["dropped"] < 40)
            for f in ("L0.reseq2.R1.fastq", "L0.reseq2.R2.fastq", "L0.reseq2.manifest.tsv"):
                self.assertEqual((Path(t) / "a" / f).read_bytes(), (Path(t) / "b" / f).read_bytes())
            at = Path(t) / "at"
            sweep(at, unit_seq="CAA")
            r = gcthin.thin(at, "L", Path(t) / "o")
            self.assertTrue(r["skipped"])
            self.assertFalse((Path(t) / "o").exists())
            with self.assertRaises(SystemExit):
                gcthin.thin(d, "L", d / "reads")


if __name__ == "__main__":
    unittest.main()
