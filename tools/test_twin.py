import gzip
import tempfile
import unittest
from pathlib import Path

import twin

PACK = {"segments": [{"id": "body", "kind": "repeat", "chain": {"start": {"CAG": 1.0}}}], "units": {"CAG": "CAG"},
        "builds": {"hg38": {"chrom": "chr4", "start0": 1000, "end": 1060, "reference_allele": {"copies": 20}}}}


class TwinTest(unittest.TestCase):
    def test_delta_from_truth_reference(self):
        # truth interval differs from the pack's (19 ref repeats there, 20 in the pack): shift by the delta
        rows = {"chr4": [(1003, 1060, "CTG", 19, 17, 25, "MULTI", None)]}
        (lens, seg), _ = twin.match(PACK, rows)
        self.assertEqual((lens, seg), ([18, 26], "body"))

    def test_motif_and_ambiguity(self):
        self.assertIsNone(twin.match(PACK, {"chr4": [(1000, 1060, "CAGG", 15, 15, 15, "HOM", None)]})[0])
        two = {"chr4": [(1000, 1030, "AGC", 10, 10, 11, "HET", None), (1030, 1060, "GCA", 10, 9, 10, "HET", None)]}
        self.assertIsNone(twin.match(PACK, two)[0])
        multi = dict(PACK, segments=PACK["segments"] * 2)
        self.assertEqual(twin.match(multi, {})[1], "multi-segment pack")

    def test_t2t_conflict(self):
        # SCA10-like: truth HOM 16/16, but CHM13 (T2T) has 15, so one haplotype is wrong; skip, not simulate it
        self.assertIn("T2T", twin.match(PACK, {"chr4": [(1000, 1060, "CAG", 20, 22, 22, "HOM", 21)]})[1])
        self.assertIsNotNone(twin.match(PACK, {"chr4": [(1000, 1060, "CAG", 20, 21, 22, "HET", 21)]})[0])

    def test_truth_rows(self):
        with tempfile.TemporaryDirectory() as t:
            v, n = Path(t, "v.tsv.gz"), Path(t, "n.bed.gz")
            with gzip.open(v, "wt") as f:
                f.write("Chrom\tStart1Based\tEnd1Based\tMotif\tNumRepeatsInReference\tNumRepeatsShortAllele\t"
                        "NumRepeatsLongAllele\tHET_or_HOM_or_MULTI\tNumRepeatsInT2T\n"
                        "chr4\t1001\t1060\tCAG\t20.0\t18\t20\tHET\t20.0\n")
            with gzip.open(n, "wt") as f:
                f.write("chr5\t10\t22\tTTTG\t4\n")
            rows = twin.truth_rows(v, n)
        self.assertEqual(rows["chr4"], [(1000, 1060, "CAG", 20, 18, 20, "HET", 20)])
        self.assertEqual(rows["chr5"], [(10, 22, "TTTG", 3, 3, 3, "HOMREF", None)])


if __name__ == "__main__":
    unittest.main()
