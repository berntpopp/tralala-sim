import unittest

import hg002_truth as h


class Hg002TruthTest(unittest.TestCase):
    def test_alleles_count_an_expansion_anchored_before_the_interval(self):
        # interval [100, 130): a 27 bp insertion on the anchor base 99 (POS 100) on haplotype 2 only
        ins = "chr1\t100\t.\tC\tC" + "CAG" * 9 + "\t.\tPASS\t.\tGT\t0|1"
        self.assertEqual(h.alleles([ins], 100, 130), [30, 57])
        far = "chr1\t90\t.\tC\tCAG\t.\tPASS\t.\tGT\t1|1"  # 10 bp before: outside the padding
        self.assertEqual(h.alleles([far], 100, 130), [30, 30])
        self.assertEqual(h.alleles([far], 100, 130, pad=15), [32, 32])  # a wider window takes it
        self.assertEqual(h.alleles(["chrX\t110\t.\tCAG\tC\t.\tPASS\t.\tGT\t1"], 100, 130), [28])  # haploid
        self.assertEqual(h.alleles([], 100, 130, ploidy=1), [30])  # a male chrX locus with no variant: one allele

    def test_judge(self):
        self.assertEqual(h.judge([30, 30], [30, 31], 3), (1, 1, 0, 0))  # within L/2 is exact
        self.assertEqual(h.judge([30, 30], [30, 36], 3), (0, 0, 1, 0))  # hom truth, het call
        self.assertEqual(h.judge([28], [28, 28], 3), (1, 1, 0, 0))      # haploid truth, equal alleles
        self.assertEqual(h.judge([30, 33], None, 3), (0, 0, 0, 1))


if __name__ == "__main__":
    unittest.main()
