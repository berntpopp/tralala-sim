"""Offline tests of .planning/research/07-decisions/tools/band_mass.py (pooling, shift, cut, splice); no network."""
import importlib.util
import json
import unittest
from pathlib import Path

_SRC = Path(__file__).resolve().parent.parent / ".planning/research/07-decisions/tools/band_mass.py"
_spec = importlib.util.spec_from_file_location("band_mass", _SRC)
bm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bm)


def row(rep, pairs, anc="afr", sex="XX", q="high"):
    return {"ancestry_group": anc, "sex": sex, "repunit": rep, "quality_description": q,
            "distribution": [{"repunit_count": c, "frequency": n} for c, n in pairs]}


# Two ancestries/sexes/quality bins of CAG pool; the CAA row is another repunit and is ignored.
DIST = [row("CAG", [(4, 10), (5, 3), (7, 40), (20, 2)]),
        row("CAG", [(4, 5), (6, 1), (7, 20), (9, 9)], anc="nfe", sex="XY", q="not-reviewed"),
        row("CAA", [(7, 1000)])]
NOTE = ("all ancestries and both sexes pooled, all quality bins, repunit CAG; counts shifted by +1 to segment "
        "'body' units; cut to the pack normal band 6-8; bins with < 5 alleles dropped (60/90 alleles kept); 6 dp")


class BandMass(unittest.TestCase):
    def test_pool_shift_cut(self):
        h = bm.pool(DIST, "CAG", 1)
        self.assertEqual(h, {5: 15, 6: 3, 7: 1, 8: 60, 10: 9, 21: 2})
        # band 6-8: 5 below (15), 10 and 21 above (11), 6 and 7 in band but < 5 alleles (4 dropped)
        self.assertEqual(bm.cut(h, 6, 8), ({"8": 1.0}, 90, 60, 15, 11, 4))

    def test_masses_from_note(self):
        pmf, n, k, ms, parsed = bm.masses(NOTE.replace("6-8", "5-8").replace("60/90", "75/90"), DIST)
        self.assertEqual((pmf, n, k), ({"5": 0.2, "8": 0.8}, 90, 75))
        self.assertEqual(ms, {"below_band_mass": (0.0, 0), "above_band_mass": (0.122222, 11),
                              "dropped_mass": (0.044444, 4)})
        self.assertEqual(parsed, ("CAG", 1, 5, 8, 75, 90))
        with self.assertRaisesRegex(ValueError, "does not say how"):
            bm.masses("pooled somehow", DIST)

    def test_splice_keeps_indent_and_inserts_before(self):
        ov = {"fields": [{"path": "length_model.weights", "value": 1},
                         {"path": "length_model.above_band_mass", "value": 0.5}]}
        text = json.dumps(ov, indent=1) + "\n"
        new = {"path": "length_model.below_band_mass", "action": "add", "value": 0.25, "provenance": [{}]}
        out = bm.splice(text, "below_band_mass", new, "above_band_mass")
        fields = json.loads(out)["fields"]
        self.assertEqual([f["path"] for f in fields], ["length_model.weights", "length_model.below_band_mass",
                                                       "length_model.above_band_mass"])
        self.assertIn('\n  {\n   "path": "length_model.below_band_mass"', out)
        again = bm.splice(out, "below_band_mass", dict(new, value=0.3), "above_band_mass")
        self.assertEqual(json.loads(again)["fields"][1]["value"], 0.3)
        self.assertEqual(len(json.loads(again)["fields"]), 3)

    def test_splice_new_locus_appends_after_weights(self):
        ov = {"fields": [{"path": "length_model.weights", "value": 1}, {"path": "identity.gene", "value": "G"}]}
        new = {"path": "length_model.above_band_mass", "action": "add", "value": 0.1, "provenance": [{}]}
        out = bm.splice(json.dumps(ov, indent=1) + "\n", "above_band_mass", new, "above_band_mass")
        self.assertEqual([f["path"] for f in json.loads(out)["fields"]],
                         ["length_model.weights", "length_model.above_band_mass", "identity.gene"])


if __name__ == "__main__":
    unittest.main()
