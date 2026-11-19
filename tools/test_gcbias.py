import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from gcbias import CURVES, reweight, weight

TOOLS = Path(__file__).resolve().parent


def sweep(d, n=400):
    """Two haplotypes, one AT-rich (GC 0.125) and one GC-rich (GC 0.85), n 300 bp fragments on each; n stutter molecules
    of the GC-rich one on an AT-rich stutter haplotype under work/; one chimera and one adapter-only read."""
    (d / "reads").mkdir(parents=True)
    lo, hi = ("AATT" * 3 + "GCAT") * 150, ("GGCC" * 4 + "GCAT" + "GGCCGGCC" * 2 + "ATAT") * 100
    (d / "haplotypes.fa").write_text(f">L.c1.1\n{lo}\n>H.c1.1\n{hi}\n")
    rows = [(f"lo{i}", "L.c1.1", ".", i, i + 300, ".") for i in range(n)] + [(f"hi{i}", "H.c1.1", ".", i, i + 300, ".") for i in range(n)]
    # real manifest shapes: a stutter molecule names its parent in hap and its own haplotype (under work/) in orig_name;
    # its own sequence is AT-rich here, so it must land in a low-GC bin and never be dropped; a chimera and an
    # adapter-only read carry no single sequence and are kept unweighted
    st = "H.c1.1.stutter_minus_1"
    (d / "work" / "reseq2" / st).mkdir(parents=True)
    (d / "work" / "reseq2" / st / f"{st}.fa").write_text(f">{st}\n" + "AATT" * 200 + "\n")
    rows += [(f"st{i}", "H.c1.1", f"x:{11 + i}:{st}:{310 + i}", 10 + i, 310 + i, "stutter:minus") for i in range(n)]
    rows += [("ch0", "H.c1.1", "y", 0, 300, "chimera:L.c1.1"), ("ad0", "H.c1.1", "z", ".", ".", ".")]
    head = "read_id\thap\torig_name\thap_start\thap_end\tstrand\tmolecule"
    man = [head] + [f"{a}\t{h}\t{o}\t{s}\t{e}\t+\t{m}" for a, h, o, s, e, m in rows]
    frags = rows
    (d / "reads" / "L0.reseq2.manifest.tsv").write_text("\n".join(man) + "\n")
    for mate in ("R1", "R2"):
        (d / "reads" / f"L0.reseq2.{mate}.fastq").write_text("".join(f"@{r[0]}\nACGT\n+\nIIII\n" for r in frags))


class GcBias(unittest.TestCase):
    def test_curves_are_non_increasing_and_flat_below_050(self):
        for c in CURVES.values():
            ws = [w for _, w in c]
            self.assertEqual(ws, sorted(ws, reverse=True))
            self.assertTrue(all(0 < w <= 1 for w in ws))
        self.assertEqual(weight(CURVES["hg002"], 0.30), 1.0)
        self.assertEqual(weight(CURVES["hg002"], 0.97), weight(CURVES["hg002"], 0.85))  # GC >= 0.90 holds the last bin

    def test_drops_gc_rich_fragments_only_and_is_deterministic(self):
        with tempfile.TemporaryDirectory() as t:
            sw = Path(t) / "sw"
            sweep(sw)
            r = reweight(sw, Path(t) / "a")
            lo = sum(1 for x in (Path(t) / "a" / "L0.reseq2.manifest.tsv").read_text().splitlines() if x.startswith("lo"))
            hi = sum(1 for x in (Path(t) / "a" / "L0.reseq2.manifest.tsv").read_text().splitlines() if x.startswith("hi"))
            st = sum(1 for x in (Path(t) / "a" / "L0.reseq2.manifest.tsv").read_text().splitlines() if x.startswith("st"))
            self.assertEqual(lo, 400)  # GC 0.125: weight 1
            self.assertEqual(st, 400)  # stutter GC from its own AT-rich haplotype, not the GC-rich parent
            self.assertLess(abs(hi / 400 - weight(CURVES["hg002"], 0.85)), 0.08)
            self.assertEqual((r["fragments"], r["unweighted"]), (1200, 2))
            self.assertIn("ch0", (Path(t) / "a" / "L0.reseq2.manifest.tsv").read_text())
            reweight(sw, Path(t) / "b")
            for f in ("L0.reseq2.R1.fastq", "L0.reseq2.R2.fastq", "L0.reseq2.manifest.tsv"):
                self.assertEqual((Path(t) / "a" / f).read_text(), (Path(t) / "b" / f).read_text())
            chm = reweight(sw, Path(t) / "c", curve="chm")
            self.assertGreater(chm["dropped"], r["dropped"])  # the low-end curve drops more

    def test_chains_after_gcthin(self):
        from gcthin import thin
        with tempfile.TemporaryDirectory() as t:
            sw = Path(t) / "sw"
            sweep(sw)
            (sw / "truth.json").write_text('[{"locus": "H", "haplotype": "H.c1.1", "map": [{"hap": [0, 4000], "symbol": "X"}]}]')
            th = thin(sw, "H", Path(t) / "thin", p=0.5)
            self.assertGreater(th["dropped"], 0)
            r = reweight(sw, Path(t) / "bias", reads=Path(t) / "thin")  # gcthin's manifest, not the sweep's
            kept = (Path(t) / "bias" / "L0.reseq2.manifest.tsv").read_text().splitlines()
            fq = (Path(t) / "bias" / "L0.reseq2.R1.fastq").read_text().count("@")
            self.assertEqual(len(kept) - 1, fq)
            self.assertEqual(r["fragments"] + r["unweighted"], 1202 - th["dropped"])

    def test_errors_are_hard(self):
        with tempfile.TemporaryDirectory() as t:
            sw = Path(t) / "sw"
            sweep(sw)
            with self.assertRaises(SystemExit):
                reweight(sw, sw / "reads")  # never overwrite the source
            with self.assertRaises(SystemExit):
                reweight(sw, Path(t) / "x", curve="nope")
            man = sw / "reads" / "L0.reseq2.manifest.tsv"
            (sw / "work" / "reseq2" / "H.c1.1.stutter_minus_1" / "H.c1.1.stutter_minus_1.fa").unlink()
            with self.assertRaises(SystemExit):
                reweight(sw, Path(t) / "w")  # a stutter molecule whose haplotype file is gone
            man.write_text("\n".join(x for x in man.read_text().splitlines() if not x.startswith("st")) + "\nzz\tQ.c1.1\t.\t0\t10\t+\t.\n")
            with self.assertRaises(SystemExit):
                reweight(sw, Path(t) / "y")  # a haplotype missing from haplotypes.fa
            r = subprocess.run([sys.executable, "-I", str(TOOLS / "gcbias.py"), str(sw), str(Path(t) / "z")], capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("not in haplotypes.fa", r.stderr)

    def test_reference_only_haplotypes_come_from_ref(self):
        import hashlib, json
        with tempfile.TemporaryDirectory() as t:
            sw = Path(t) / "sw"
            sweep(sw, n=50)
            g = "AT" * 300 + "GC" * 300  # chr1; the paralog is its GC-rich half
            (Path(t) / "r.fa").write_text(">chr1\n" + "".join(g[i:i + 60] + "\n" for i in range(0, len(g), 60)))
            (Path(t) / "r.fa.fai").write_text(f"chr1\t{len(g)}\t6\t60\t61\n")
            par = {"chrom": "chr1", "start0": 600, "end": 1200, "sha256": hashlib.sha256(g[600:].encode()).hexdigest()}
            bg = {"chrom": "chr1", "start0": 0, "end": 600, "sha256": hashlib.sha256(g[:600].encode()).hexdigest()}
            # library 1's background1 is another interval: only library 0's (the L0 reads) may be used
            other = dict(bg, start0=100, end=700)
            (sw / "provenance.json").write_text(json.dumps({"inputs": {"paralog/P.paralog1": par, "background/0/background1": bg,
                                                                        "background/1/background1": other}}))
            man = sw / "reads" / "L0.reseq2.manifest.tsv"
            man.write_text(man.read_text() + "".join(f"p{i}\tP.paralog1\t.\t{i}\t{i + 300}\t+\t.\n" for i in range(50))
                           + "".join(f"b{i}\tbackground1\t.\t{i}\t{i + 300}\t+\t.\n" for i in range(10)))
            for mate in ("R1", "R2"):
                f = sw / "reads" / f"L0.reseq2.{mate}.fastq"
                f.write_text(f.read_text() + "".join(f"@{x}\nACGT\n+\nIIII\n" for x in [f"p{i}" for i in range(50)] + [f"b{i}" for i in range(10)]))
            with self.assertRaises(SystemExit):
                reweight(sw, Path(t) / "a")  # reference-only: needs --ref
            r = reweight(sw, Path(t) / "b", ref=Path(t) / "r.fa")
            self.assertEqual(r["bins"][19][1], 50)  # the paralog's 50 pure-GC fragments, weighted from the reference
            self.assertEqual(r["bins"][0][1], 50 + 10)  # 50 AT stutter molecules + background1 (library 0, the AT half)
            par["sha256"] = "0" * 64
            (sw / "provenance.json").write_text(json.dumps({"inputs": {"paralog/P.paralog1": par}}))
            with self.assertRaises(SystemExit):
                reweight(sw, Path(t) / "c", ref=Path(t) / "r.fa")  # the reference does not match the recorded sequence


if __name__ == "__main__":
    unittest.main()
