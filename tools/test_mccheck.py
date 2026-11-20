import unittest

import mccheck


class Covers(unittest.TestCase):
    def test_iupac_motif_covers_its_units(self):
        self.assertTrue(mccheck.covers("CCGCYG", "CCGCTG"))
        self.assertTrue(mccheck.covers("CCGCYG", "CCGCCG"))
        self.assertFalse(mccheck.covers("CCGCYG", "CCG"))
        self.assertTrue(mccheck.covers("GCD", "GCA") and not mccheck.covers("GCD", "GCC"))
        self.assertFalse(mccheck.covers("CAG", "R2"))  # named VNTR symbols match nothing


if __name__ == "__main__":
    unittest.main()
