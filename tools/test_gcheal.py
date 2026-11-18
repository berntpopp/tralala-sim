import contextlib
import io
import json
import random
import tempfile
import unittest
from pathlib import Path

import gcheal


def sweep(d, unit_seq="GCG"):
    rng = random.Random(1)
    flank = lambda n: "".join(rng.choice("ACGT") for _ in range(n))  # noqa: E731
    hap = flank(400) + unit_seq * 40 + flank(400)  # tract [400, 520)
    (d / "reads").mkdir(parents=True)
    (d / "haplotypes.fa").write_text(f">L.c1.1\n{hap}\n")
    unit = [{"hap": [400 + 3 * i, 403 + 3 * i], "symbol": unit_seq} for i in range(40)]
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

    def test_gc_run_gate(self):
        self.assertEqual([gcheal.gc_run(x) for x in ("GC" * 15, "GC" * 14, "GCGCA" * 6, "GCAAA" * 6 + "GC" * 15)],
                         [True, False, True, True])
        self.assertFalse(gcheal.gc_run("GGCAA" * 6))  # G+C 0.6 < 0.8
        self.assertFalse(gcheal.gc_run("GC" * 11 + "GA" + "AAAAAA"))  # 23 of 30: just under 0.8
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "gc")
            self.assertFalse(gcheal.heal(Path(t) / "gc", "L", Path(t) / "o1", need_gc_run=True)["skipped"])
            sweep(Path(t) / "at", unit_seq="CAA")
            r = gcheal.heal(Path(t) / "at", "L", Path(t) / "o2", need_gc_run=True)
            self.assertEqual((r["skipped"], r["healed"]), (True, 0))
            self.assertFalse((Path(t) / "o2").exists())  # nothing written: the sweep's own reads stay the record
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                gcheal.main([str(Path(t) / "at"), "L", str(Path(t) / "o2"), "--gc-run"])
            self.assertTrue(buf.getvalue().startswith("skipped:"))  # the cluster driver keys on this line
            self.assertFalse(gcheal.heal(Path(t) / "at", "L", Path(t) / "o3")["skipped"])  # gate off: heals as before

    def test_stutter_molecule_is_read_on_its_stutter_haplotype(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            hap = sweep(d)
            st = hap[:400] + "GCG" * 41 + hap[520:]  # +1 unit stutter haplotype, as the run writes it under work/
            w = d / "work" / "reseq2" / "L.c1.1.stutter_plus"
            w.mkdir(parents=True)
            (w / "L.c1.1.stutter_plus.fa").write_text(f">L.c1.1.stutter_plus\n{st}\n")
            man = (d / "reads" / "L0.reseq2.manifest.tsv").read_text().splitlines()
            man = [man[0] + "\torig_name\tmolecule"] + [x + "\t.\t." for x in man[1:]]
            damage = lambda x: "".join("A" if i % 7 == 0 else c for i, c in enumerate(x))  # noqa: E731
            comp = str.maketrans("ACGTN", "TGCAN")
            # rs crosses the tract either way; rt starts at 521, inside the stutter tract [400, 523) only
            for n, s0, e0 in (("rs", 385, 700), ("rt", 521, 800)):
                man.append(f"{n}\tL.c1.1\t{s0}\t{e0}\t+\ttll1_1:{s0 + 1}:L.c1.1.stutter_plus:{e0}:0\tstutter:+1:body:1")
                for mate, seq in (("R1", damage(st[s0:s0 + 151])), ("R2", st[e0 - 151:e0].translate(comp)[::-1])):
                    with open(d / "reads" / f"L0.reseq2.{mate}.fastq", "a") as fh:
                        fh.write(f"@{n}\n{seq}\n+\n{'I' * 151}\n")
            (d / "reads" / "L0.reseq2.manifest.tsv").write_text("\n".join(man) + "\n")
            r = gcheal.heal(d, "L", Path(t) / "o", sub=0.0)
            self.assertEqual(r["healed"], 4)  # the two body reads and both stutter reads (rt needs the moved tract end)
            out = (Path(t) / "o" / "L0.reseq2.R1.fastq").read_text().splitlines()
            self.assertEqual(out[-7], st[385:536])  # redrawn from the stutter haplotype, not the base one
            bad_coord = (d / "reads" / "L0.reseq2.manifest.tsv").read_text().replace("tll1_1:386:", "tll1_1:390:")
            (d / "reads" / "L0.reseq2.manifest.tsv").write_text(bad_coord)
            with self.assertRaises(SystemExit):  # orig_name disagreeing with the coordinates is a hard error
                gcheal.heal(d, "L", Path(t) / "o3")
            (d / "reads" / "L0.reseq2.manifest.tsv").write_text(bad_coord.replace("tll1_1:390:", "tll1_1:386:"))
            (w / "L.c1.1.stutter_plus.fa").unlink()
            with self.assertRaises(SystemExit):
                gcheal.heal(d, "L", Path(t) / "o2")

    def test_refuses_own_reads_dir(self):
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "sw")
            with self.assertRaises(SystemExit):
                gcheal.heal(Path(t) / "sw", "L", Path(t) / "sw" / "reads")

    def test_reads_option_chains_a_prior_step(self):
        with tempfile.TemporaryDirectory() as t:
            d, src = Path(t) / "sw", Path(t) / "prior"
            sweep(d)
            src.mkdir()
            for mate in ("R1", "R2"):  # an earlier step dropped the healthy pair r2
                ls = (d / "reads" / f"L0.reseq2.{mate}.fastq").read_text().splitlines()
                keep = [ls[i:i + 4] for i in range(0, len(ls), 4) if ls[i] != "@r2"]
                (src / f"L0.reseq2.{mate}.fastq").write_text("".join("\n".join(r) + "\n" for r in keep))
            r = gcheal.heal(d, "L", Path(t) / "o", sub=0.0, reads=src)
            self.assertEqual(r["healed"], 2)
            out = (Path(t) / "o" / "L0.reseq2.R1.fastq").read_text()
            self.assertNotIn("@r2\n", out)
            self.assertIn("@r3\n", out)
            with self.assertRaises(SystemExit):  # never overwrite the source being read
                gcheal.heal(d, "L", src, reads=src)
            again = gcheal.heal(d, "L", Path(t) / "o2", sub=0.0, reads=Path(t) / "o")  # one step's output feeds the next
            self.assertEqual(again["healed"], 0)  # already healed: nothing damaged is left
            self.assertEqual((Path(t) / "o2" / "L0.reseq2.R1.fastq").read_text(), out)
            with self.assertRaises(SystemExit):  # a skipped step wrote no FASTQs: a clear error, not a traceback
                gcheal.heal(d, "L", Path(t) / "o3", reads=Path(t) / "empty")

    def test_edit_distance_and_unknown_locus(self):
        self.assertEqual([gcheal.lev("ACGT", x) for x in ("ACGT", "AGGT", "ACT", "AACGT")], [0, 1, 1, 1])
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "sw")
            with self.assertRaises(SystemExit):
                gcheal.heal(Path(t) / "sw", "NOPE", Path(t) / "o")


if __name__ == "__main__":
    unittest.main()
