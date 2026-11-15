import random
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import prime3

ROOT = Path(__file__).resolve().parent.parent


class Prime3Test(unittest.TestCase):
    def test_degrade_read_model(self):
        rng = random.Random(1)
        reads = [prime3.degrade_read("A" * 150, rng, 0.0, 0.0) for _ in range(2000)]
        self.assertTrue(all(q[0] == chr(33 + 30) and q[-1] == chr(33 + 17) for _, q in reads))  # p 0.001 .. 0.021
        err3 = sum(s[-1] != "A" for s, _ in reads) / len(reads)
        err5 = sum(s[0] != "A" for s, _ in reads) / len(reads)
        self.assertLess(err5, 0.01)
        self.assertGreater(err3, 0.01)
        tails = [prime3.degrade_read("A" * 150, random.Random(i), 1.0, 1.0) for i in range(50)]
        for s, q in tails:  # every read has a 15-50 bp tail, all substituted, Q2-Q11
            n = len(s) - len(s.rstrip("CGT"))
            self.assertTrue(15 <= n <= 50 and all(2 <= ord(c) - 33 <= 11 for c in q[-n:]))

    def test_degrade_files_are_order_independent(self):
        with tempfile.TemporaryDirectory() as t:
            recs = [f"@r{i}\n{'ACGT' * 37}AC\n+\n{'I' * 150}\n" for i in range(20)]
            a, b = Path(t) / "a.fq", Path(t) / "b.fq"
            a.write_text("".join(recs))
            b.write_text("".join(reversed(recs)))
            for f in (a, b):
                prime3.degrade(SimpleNamespace(fastq=[str(f)], seed="7", frac=0.7, sub=0.3))
            ra, rb = a.read_text().splitlines(), b.read_text().splitlines()
            ga = {ra[k]: ra[k + 1:k + 4] for k in range(0, len(ra), 4)}
            gb = {rb[k]: rb[k + 1:k + 4] for k in range(0, len(rb), 4)}
            self.assertEqual(ga, gb)
            self.assertGreater(sum(v[0] != "ACGT" * 37 + "AC" for v in ga.values()), 5)  # ~70 % get a tail

    def test_write_set(self):
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            (t / "packs").mkdir()
            (t / "packs" / "HD_HTT").symlink_to(ROOT / "packs" / "HD_HTT")
            prof = t / "p.reseq"
            prof.write_text("x")
            Path(f"{prof}.ipf").write_text("x")
            prime3.write(SimpleNamespace(work=str(t / "w"), packs=str(t / "packs"), fasta=str(t / "hg38.fa"),
                                         reseq_profile=str(prof), seed=1))
            w = t / "w"
            mild = (w / "adapters" / "reseq2_mild.toml").read_text()
            self.assertIn('id          = "reseq2_mild"', mild)
            self.assertIn('"--frac", "0.25", "--sub", "0.15"', mild)
            strata = [ln.split("\t")[2] for ln in (w / "strata.tsv").read_text().splitlines()[1:]]
            self.assertEqual(strata, ["normal", "intermediate", "beyond_2x"] * 2)
            self.assertIn('adapters = ["reseq2_harsh"]', (w / "configs" / "harsh" / "hg38-HD_HTT-XX-30x.toml").read_text())


if __name__ == "__main__":
    unittest.main()
