import subprocess
import sys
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

    def test_end_in_tract_and_stutter_fragments(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            hap = sweep(d)
            st = hap[:400] + "GCG" * 41 + hap[520:]  # +1 unit stutter haplotype: tract [400, 523)
            w = d / "work" / "reseq2" / "L.c1.1.stutter_plus"
            w.mkdir(parents=True)
            (w / "L.c1.1.stutter_plus.fa").write_text(f">L.c1.1.stutter_plus\n{st}\n")
            man = (d / "reads" / "L0.reseq2.manifest.tsv").read_text().rstrip("\n").split("\n")
            man = [man[0] + "\torig_name\tmolecule"] + [x + "\t.\t." for x in man[1:]]
            comp = str.maketrans("ACGTN", "TGCAN")
            # e: body fragment whose END alone is in the tract (- strand); s: stutter fragment ending at 522, inside only
            # the shifted stutter tract
            for n, h, seq_of, s0, e0, strand, orig, mol in (
                    ("e", "L.c1.1", hap, 250, 500, "-", ".", "."),
                    ("s", "L.c1.1", st, 270, 522, "+", "tll1_1:271:L.c1.1.stutter_plus:522:0", "stutter:+1:body:1")):
                man.append(f"{n}\t{h}\t{s0}\t{e0}\t{strand}\t{orig}\t{mol}")
                start, end = seq_of[s0:s0 + 151], seq_of[e0 - 151:e0].translate(comp)[::-1]
                r1, r2 = (start, end) if strand == "+" else (end, start)
                for mate, seq in (("R1", r1), ("R2", r2)):
                    with open(d / "reads" / f"L0.reseq2.{mate}.fastq", "a") as fh:
                        fh.write(f"@{n}\n{seq}\n+\n{'I' * 151}\n")
            (d / "reads" / "L0.reseq2.manifest.tsv").write_text("\n".join(man) + "\n")
            r = gcthin.thin(d, "L", Path(t) / "o", p=1.0)
            self.assertEqual((r["in_tract"], r["dropped"]), (2, 2))
            self.assertNotIn("@s", names(Path(t) / "o" / "L0.reseq2.R1.fastq"))
            self.assertNotIn("@e", names(Path(t) / "o" / "L0.reseq2.R1.fastq"))

    def test_reads_that_disagree_with_the_manifest_are_an_error(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            sweep(d)
            add_tract_fragments(d)
            other = Path(t) / "other"
            other.mkdir()
            for mate in ("R1", "R2"):  # another run's reads: none of the names to drop is there
                (other / f"L0.reseq2.{mate}.fastq").write_text("@x\nACGT\n+\nIIII\n")
            with self.assertRaises(SystemExit):
                gcthin.thin(d, "L", Path(t) / "o", reads=other, p=1.0)
            with self.assertRaises(SystemExit):
                gcthin.thin(d, "L", Path(t) / "o2", reads=Path(t) / "missing", p=1.0)

    def test_chains_after_a_thinning_step(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            sweep(d)
            add_tract_fragments(d)
            first = gcthin.thin(d, "L", Path(t) / "a", p=0.5)  # a prior step (gcbias/gcthin) that removed some reads
            assert 0 < first["dropped"] < first["in_tract"]
            second = gcthin.thin(d, "L", Path(t) / "b", reads=Path(t) / "a", p=1.0)  # must not try to drop gone reads
            self.assertEqual(second["dropped"], first["in_tract"] - first["dropped"])
            self.assertFalse(any(n.startswith("t") for n in names(Path(t) / "b" / "L0.reseq2.R1.fastq")))

    def test_cli_runs_isolated(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            sweep(d)
            add_tract_fragments(d)
            tool = Path(gcthin.__file__).resolve()
            r = subprocess.run([sys.executable, "-I", str(tool), str(d), "L", str(Path(t) / "o"), "--p", "1"],
                               capture_output=True, text=True, cwd=t)  # as documented: python3 -I, from another directory
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("dropped 40", r.stdout)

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
            (Path(t) / "o").mkdir()
            (Path(t) / "o" / "L0.reseq2.R1.fastq").write_text("stale")
            r = gcthin.thin(at, "L", Path(t) / "o")
            self.assertTrue(r["skipped"])
            self.assertFalse((Path(t) / "o" / "L0.reseq2.R1.fastq").exists())  # a stale copy does not outlive a skip
            with self.assertRaises(SystemExit):
                gcthin.thin(d, "L", d / "reads")


if __name__ == "__main__":
    unittest.main()
