import collections
import random
import unittest

import gcband


class GcbandTest(unittest.TestCase):
    def test_span_counts_reference_ops(self):
        self.assertEqual(gcband.span("5S10M2I3D4N6=1X7H"), 24)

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

    def test_finer_edges_and_ratio(self):
        gcband.set_edges([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.875, 0.9, 0.925, 0.95])
        try:
            self.assertEqual(gcband.NAMES[gcband.BASE], "0.40-0.50")
            self.assertEqual(gcband.NAMES[-1], ">=0.95")
            self.assertIn("0.85-0.875", gcband.NAMES)   # not rounded to 0.88
            obs, exp = collections.Counter(), collections.Counter()
            for blk in range(5):
                for i in range(len(gcband.NAMES)):
                    exp[("c", blk, i)] = 100
                    top = gcband.EDGES[i - 1] >= 0.9 if i else False
                    obs[("c", blk, i)] = 40 if top else 80 if gcband.EDGES[i - 1] >= 0.85 and i < len(gcband.EDGES) else 100
            blocks = [("c", b) for b in range(5)]
            self.assertAlmostEqual(gcband.ratio(obs, exp, blocks, 0.9, 0.85), 0.5)
            self.assertIn("ratio >=0.9 / 0.85-0.9\t0.500", gcband.report(obs, exp, random.Random(1), 20, (0.9, 0.85)))
            obs[("c", 0, len(gcband.NAMES) - 1)] = 5000   # an artefact top bin; the cap at 0.95 leaves it out
            self.assertAlmostEqual(gcband.ratio(obs, exp, blocks, 0.9, 0.85, 0.95), 0.5)
            self.assertIn("ratio 0.9-0.95 / 0.85-0.9\t0.500", gcband.report(obs, exp, random.Random(1), 20, (0.9, 0.85, 0.95)))
        finally:
            gcband.set_edges([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9])


if __name__ == "__main__":
    unittest.main()
