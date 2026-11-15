import tempfile
import unittest
from pathlib import Path

import heldout
from sweep_long import case_seed

CFG = '[run]\nseed    = 20261113\nout_dir = "{out}"\nthreads = 4\n\n[sample]\nsex   = "XY"\n'


class HeldoutTest(unittest.TestCase):
    def test_short_rewrites_only_name_seed_and_out_dir(self):
        with tempfile.TemporaryDirectory() as t:
            src, dst = Path(t) / "src", Path(t) / "dst"
            cfg = src / "configs" / "reseq2" / "hg38-HD_HTT-XY-30x.toml"
            cfg.parent.mkdir(parents=True)
            run = src / "runs" / "reseq2" / "hg38-HD_HTT-XY-30x"
            cfg.write_text(CFG.format(out=run))
            (src / "jobs.txt").write_text(f"{cfg}\t/adapters\n")
            (src / "strata.tsv").write_text(f"sweep_dir\tindex\n{run}\t0\n")
            self.assertEqual(heldout.short(src, dst, 7, "h1"), 1)
            new = dst / "configs" / "reseq2" / "hg38-HD_HTT-XY-30x-h1.toml"
            want = CFG.format(out=dst / "runs" / "reseq2" / "hg38-HD_HTT-XY-30x-h1").replace(
                "20261113", str(case_seed(7, "hg38-HD_HTT-XY-30x-h1")))
            self.assertEqual(new.read_text(), want)
            self.assertEqual((dst / "jobs.txt").read_text(), f"{new}\t/adapters\n")
            self.assertIn(str(dst / "runs" / "reseq2" / "hg38-HD_HTT-XY-30x-h1"), (dst / "strata.tsv").read_text())

    def test_long_reseeds_cases(self):
        with tempfile.TemporaryDirectory() as t:
            src, dst = Path(t) / "src", Path(t) / "dst"
            (src / "A.normal.d15").mkdir(parents=True)
            (src / "A.normal.d15" / "run.toml").write_text(CFG.format(out=src / "A.normal.d15" / "out"))
            (src / "cases.tsv").write_text("case\tkind\tseed\nA.normal.d15\twgs\t1\n")
            heldout.long(src, dst, 7, "h1")
            s = case_seed(7, "A.normal.d15.h1")
            self.assertEqual((dst / "cases.tsv").read_text(), f"case\tkind\tseed\nA.normal.d15.h1\twgs\t{s}\n")
            self.assertIn(f"seed    = {s}\n", (dst / "A.normal.d15.h1" / "run.toml").read_text())

    def test_two_seed_lines_stop(self):
        with self.assertRaises(SystemExit):
            heldout.rewrite("seed = 1\nseed = 2\n", 3, "a", "b")


if __name__ == "__main__":
    unittest.main()
