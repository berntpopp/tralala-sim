import unittest

import mccheck


class Covers(unittest.TestCase):
    def test_iupac_motif_covers_its_units(self):
        self.assertTrue(mccheck.covers("CCGCYG", "CCGCTG"))
        self.assertTrue(mccheck.covers("CCGCYG", "CCGCCG"))
        self.assertFalse(mccheck.covers("CCGCYG", "CCG"))
        self.assertTrue(mccheck.covers("GCD", "GCA") and not mccheck.covers("GCD", "GCC"))
        self.assertFalse(mccheck.covers("CAG", "R2"))  # named VNTR symbols match nothing


class Tally(unittest.TestCase):
    def test_exact_wins_then_iupac_then_repeats(self):
        units = {"CCGCTG": 4, "CCGCCG": 1, "CCG": 4}
        self.assertEqual(mccheck.tally(units, ["CCG", "CCGCTG"]), (6, 4))  # the CCG pair is two CCG
        self.assertEqual(mccheck.tally(units, ["CCG", "CCGCYG"]), (4, 5))
        self.assertEqual(mccheck.tally({"CAGG": 3}, ["CAGV", "CAGG"]), (0, 3))  # no double count


if __name__ == "__main__":
    unittest.main()
