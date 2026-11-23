import collections
import random
import unittest

import gcband


class GcbandTest(unittest.TestCase):
    def test_bins(self):
        self.assertEqual(gcband.gbin(0.0), 0)
        self.assertEqual(gcband.gbin(0.45), gcband.BASE)
        self.assertEqual(gcband.gbin(0.85), 7)
        self.assertEqual(gcband.gbin(1.0), len(gcband.NAMES) - 1)

    def test_inside(self):
        v = [(100, 200), (300, 400)]
        self.assertTrue(gcband.inside(v, 100, 100))
        self.assertFalse(gcband.inside(v, 150, 100))   # runs past the interval end
        self.assertFalse(gcband.inside(v, 250, 10))    # in the gap
        self.assertFalse(gcband.inside(v, 50, 10))     # before the first interval

    def test_oe_recovers_a_known_survival(self):
        # expected uniform over bins; observed thinned to 0.5 in the top bin: O/E relative to the base bin = 0.5
        obs, exp = collections.Counter(), collections.Counter()
        for blk in range(10):
            for i in range(len(gcband.NAMES)):
                exp[("c", blk, i)] = 1000
                obs[("c", blk, i)] = 500 if i == len(gcband.NAMES) - 1 else 1000
        point, o, e = gcband.oe(obs, exp, [("c", b) for b in range(10)])
        self.assertAlmostEqual(point[-1], 0.5)
        self.assertAlmostEqual(point[gcband.BASE], 1.0)
        self.assertIn("0.500\t[0.500, 0.500]", gcband.report(obs, exp, random.Random(1), reps=20))


if __name__ == "__main__":
    unittest.main()
