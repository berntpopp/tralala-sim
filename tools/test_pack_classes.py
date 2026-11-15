"""Unit tests for tools/pack_classes.py (motif_replacement allele classes), no genomes needed.

    python3 -I -m unittest discover -s tools
"""
import copy
import unittest

import build_pack as bp
import pack_classes as pc
from pack_seq import parse_body
from test_build_pack import DRAFT, Genome, f


def mr_draft(classes, priors=None):
    d = copy.deepcopy(DRAFT)
    d["model"] = {"class": "motif_replacement", "engine_features": ["allele_class_level"]}
    d["motifs"]["interruption_gene_orientation"] = f(["CAA"])
    d["motifs"]["allele_classes"] = f(classes)
    if priors is not None:
        d["length_model"]["class_priors"] = f(priors)
    return d


TWO_BLOCK = {"orientation": "gene", "significance": "pathogenic",
             "segments": [{"unit": "CAG", "length": {"dist": "uniform", "min": 40, "max": 60}},
                          {"unit": "CAA", "length": {"dist": "uniform", "min": 2, "max": 3}}]}


class Lengths(unittest.TestCase):
    def test_kinds(self):
        self.assertEqual(pc.class_length({"dist": "uniform", "min": 3, "max": 9}, "x"),
                         ({"kind": "uniform", "min": 3, "max": 9}, []))
        got, notes = pc.class_length({"dist": "lognormal", "p05": 30, "p95": 900, "max": 4000, "placeholder": True}, "x")
        self.assertEqual(got, {"kind": "uniform", "min": 30, "max": 900})
        self.assertEqual(len(notes), 2)  # placeholder + lognormal shape note
        got, _ = pc.class_length({"dist": "normal", "mean": 100, "sd": 50}, "x")
        self.assertEqual(got, {"kind": "truncated_normal", "mean": 100, "sd": 50, "min": 1, "max": 250})

    def test_errors(self):
        for bad in ({"dist": "gamma", "k": 2}, {"dist": "uniform", "min": 0, "max": 5},
                    {"dist": "uniform", "min": 3, "max": 9, "mean": 4}):
            with self.assertRaises(pc.BuildError):
                pc.class_length(bad, "x")


class Labels(unittest.TestCase):
    def test_by_length(self):
        rules = {"by_length": [{"label": "benign", "max": 500}, {"label": "VUS", "min": 501, "max": 599},
                               {"label": "pathogenic_reduced_penetrance", "min": 600}]}
        seg = [{"length": {"kind": "uniform", "min": 30, "max": 1000}}]
        self.assertEqual(pc.class_label({"significance": rules}, seg, "x")[0], "uncertain")
        seg = [{"length": {"kind": "uniform", "min": 650, "max": 1000}}]
        self.assertEqual(pc.class_label({"significance": rules}, seg, "x")[0], "pathogenic")
        self.assertEqual(pc.label_of("VUS (1 individual)"), "uncertain")
        with self.assertRaises(pc.BuildError):
            pc.label_of("likely fine")


class OneClass(unittest.TestCase):
    doc = {"CTG", "TTG"}

    def test_gene_orientation_minus_strand(self):  # reversed, reverse-complemented
        segs, label, *_ = pc.one_class("c", TWO_BLOCK, "-", 0, 3, self.doc, "x")
        self.assertEqual([(s["id"], list(s["chain"]["start"]), s["length"]["min"]) for s in segs],
                         [("body", ["TTG"], 2), ("body2", ["CTG"], 40)])
        self.assertEqual(label, "pathogenic")
        self.assertEqual(segs[1]["chain"]["transitions"], {"CTG": {"CTG": 1.0}})

    def test_rotation_to_reference_phase(self):
        segs, _, notes, _ = pc.one_class("c", dict(TWO_BLOCK, orientation="reference"), "+", 1, 3, {"CAG", "CAA"}, "x")
        self.assertEqual([list(s["chain"]["start"]) for s in segs], [["AGC"], ["AAC"]])
        self.assertTrue(any("rotated" in n for n in notes))

    def test_stops_and_errors(self):
        for c in ({"significance": "benign", "stop": "no data"}, {"significance": "VUS", "example": "(A)3"},
                  {"significance": "pathogenic", "segments": [{"unit_chain": {"states": ["CAG"], "transitions": "placeholder"},
                                                               "length": {"dist": "uniform", "min": 1, "max": 2}}]}):
            with self.assertRaises(pc.ClassStop):
                pc.one_class("c", c, "-", 0, 3, self.doc, "x")
        with self.assertRaisesRegex(pc.BuildError, "not a rotation of a documented motif"):
            pc.one_class("c", dict(TWO_BLOCK, segments=[{"unit": "GGC", "length": {"dist": "fixed", "value": 3}}]),
                         "-", 0, 3, self.doc, "x")

    def test_placeholder_chain_uses_its_start_unit(self):
        c = {"significance": "pathogenic", "segments": [{"unit_chain": {"placeholder": True, "start": "CTG",
                                                                         "transitions": {"CTG": {"TTG": 0.1}}},
                                                          "length": {"dist": "uniform", "min": 5, "max": 9}}]}
        segs, _, notes, _ = pc.one_class("c", c, "-", 0, 3, self.doc, "x")
        self.assertEqual(segs[0]["chain"]["end_states"], ["CTG"])
        self.assertTrue(any("not used" in n for n in notes))


class NonUnitLengthInterruption(unittest.TestCase):
    def test_documented_short_unit_is_kept_whole(self):  # FAME-style truncated TAA unit
        seq = "TAAAA" * 3 + "TAA" + "TAAAA" * 2
        unit, n, toks, _, _ = parse_body(seq, "GC", "GC", "TAAAA", {"TAA"})
        self.assertEqual((unit, n, toks), ("TAAAA", 5, [3, "TAA", 2]))
        with self.assertRaises(pc.BuildError):
            parse_body(seq, "GC", "GC", "TAAAA", {"TGAAA"})


class MotifReplacementBuilder(Genome):
    def test_pack(self):
        d = mr_draft({"exp": TWO_BLOCK, "ref": {"significance": "benign"},
                      "short": {"significance": "benign", "segments": [{"unit": "CTG", "length": {"dist": "uniform",
                                                                                                    "min": 31, "max": 35}}]},
                      "none": {"significance": "VUS", "stop": "sequence unknown"}},
                     priors={"EUR": {"ref": 0.9, "short": 0.05, "other": 0.05}, "AFR": None})
        d["motifs"]["reference_class"] = f("ref")
        pack, _, info = self.build(d)
        self.assertEqual([s["id"] for s in pack["segments"]], ["body", "body2"])
        self.assertEqual(pack["segments"][1], {"id": "body2", "kind": "fixed", "sequence": ""})
        self.assertEqual([(c["id"], c["weight"], c["label"]) for c in pack["allele_classes"]],
                         [("exp", 0, "pathogenic"), ("short", 0.05, "benign")])
        self.assertEqual(pack["ranges"]["counted_segments"], ["body", "body2"])
        self.assertNotIn("bands", pack["ranges"])
        self.assertEqual(pack["units"], {"CTG": "CTG", "TTG": "TTG"})
        self.assertTrue(any("none not built: sequence unknown" in i for i in info))
        self.assertIn("EUR only", str(pack["provenance"]["/allele_classes/1/weight"]))
        self.assertEqual(bp.dump(pack), bp.dump(self.build(copy.deepcopy(d))[0]))  # deterministic
        d["motifs"]["allele_classes"]["value"]["exp"]["bands"] = [{"label": "uncertain", "min": 1, "max": 49},
                                                                  {"label": "pathogenic", "min": 50, "max": None}]
        pack = self.build(d)[0]  # every non-benign class banded: the default (reference) allele gets a base band
        self.assertEqual(pack["ranges"]["bands"], [{"label": "normal", "min": 5, "max": 30}])
        self.assertEqual(pack["allele_classes"][0]["bands"][1], {"label": "pathogenic", "min": 50, "max": None})

    def test_single_motif_classes_keep_bands(self):
        d = mr_draft({"exp": {"significance": "pathogenic", "segments": [
            {"unit": "CTG", "length": {"dist": "uniform", "min": 40, "max": 99}}]}})
        pack, _, _ = self.build(d)
        self.assertEqual([b["label"] for b in pack["ranges"]["bands"]], ["normal", "uncertain", "pathogenic"])

    def test_no_buildable_class_stops_the_locus(self):
        with self.assertRaisesRegex(bp.BuildError, "no allele class is buildable: x: gap"):
            self.build(mr_draft({"x": {"significance": "pathogenic", "stop": "gap"}}))

    def test_priors_need_one_ancestry_and_buildable_classes(self):
        with self.assertRaisesRegex(bp.BuildError, "choose one ancestry"):
            self.build(mr_draft({"exp": TWO_BLOCK}, priors={"EUR": {"exp": 0.1}, "EAS": {"exp": 0.2}}))
        with self.assertRaisesRegex(bp.BuildError, "not buildable classes"):
            self.build(mr_draft({"exp": TWO_BLOCK, "x": {"significance": "VUS", "stop": "gap"}},
                                priors={"EUR": {"x": 0.1}}))


REST = {"unit": "CTG", "length": {"dist": "from_total_length"}}
ONE = {"unit": "TTG", "length": {"dist": "fixed", "value": 1}}
NINE = {"unit": "CTG", "length": {"dist": "uniform", "min": 9, "max": 10}}


class RemainingLength(unittest.TestCase):
    base = {"kind": "uniform", "min": 5, "max": 30}

    def test_rest_keeps_total_in_base(self):
        segs, label, notes, _ = pc.one_class("c", {"segments": [NINE, ONE, REST]}, "+", 0, 3, {"CTG", "TTG"}, "x",
                                          self.base, banded=True)
        self.assertEqual(segs[2]["length"], {"kind": "uniform", "min": 1, "max": 19})  # 11 + 19 = 30
        self.assertIsNone(label)
        self.assertTrue(any("remaining length" in n for n in notes))

    def test_errors(self):
        doc = {"CTG", "TTG"}
        with self.assertRaisesRegex(pc.BuildError, "one such segment"):
            pc.one_class("c", {"segments": [REST, ONE, REST]}, "+", 0, 3, doc, "x", self.base, True)
        with self.assertRaisesRegex(pc.BuildError, "no room"):
            pc.one_class("c", {"segments": [NINE, ONE, NINE, ONE, NINE, ONE, REST]}, "+", 0, 3, doc, "x",
                         {"kind": "uniform", "min": 5, "max": 30}, True)
        with self.assertRaisesRegex(pc.BuildError, "no length bands"):
            pc.one_class("c", {"segments": [NINE]}, "+", 0, 3, doc, "x", self.base)


class InterruptedClasses(Genome):
    def test_pack(self):  # interrupted_str: bands stay, placeholders, counted segments, no label, conditional prior
        d = copy.deepcopy(DRAFT)
        d["model"] = {"class": "interrupted_str", "engine_features": []}
        d["motifs"]["interruption_reference_orientation"] = f(["TTG"])
        d["motifs"]["allele_classes"] = f({"pure": {"segments": [REST]},
                                           "one": {"orientation": "reference", "segments": [NINE, ONE, REST]}})
        d["motifs"]["class_priors"] = f({"long_range": {"one": 0.7}})
        pack, _, _ = self.build(d)
        self.assertEqual([(s["id"], s["kind"]) for s in pack["segments"]],
                         [("body", "repeat"), ("body2", "fixed"), ("body3", "fixed")])
        self.assertEqual(pack["ranges"]["counted_segments"], ["body", "body2", "body3"])
        self.assertIn("bands", pack["ranges"])
        self.assertEqual([(c["id"], c["weight"], "label" in c) for c in pack["allele_classes"]],
                         [("one", 0, False), ("pure", 0, False)])
        self.assertEqual(pack["allele_classes"][1]["segments"][0]["length"], {"kind": "uniform", "min": 5, "max": 30})
        self.assertIn("length-conditional", str(pack["provenance"]["/allele_classes/0/weight"]))
        d["motifs"]["allele_classes"] = f([{"class": "free text"}])  # free-text lists are not built
        self.assertNotIn("allele_classes", self.build(d)[0])



class ClassBands(unittest.TestCase):
    def test_bands_copied_and_checked(self):
        b = [{"label": "normal", "min": 6, "max": 35}, {"label": "pathogenic", "min": 39, "max": None}]
        self.assertEqual(pc.class_bands({"bands": b}, "x"), b)
        self.assertEqual(pc.class_bands({}, "x"), [])
        for bad in ([{"label": "benign", "min": 1, "max": 2}], [{"label": "normal", "min": 5, "max": 2}],
                    [b[1], b[0]], [{"label": "normal", "min": 6, "max": 40}, b[1]]):
            with self.assertRaises(pc.BuildError):
                pc.class_bands({"bands": bad}, "x")


class FloorNormal(unittest.TestCase):
    def test_lowest_normal_band_starts_at_the_fewest_countable_units(self):
        rep = lambda i: {"id": i, "kind": "repeat"}  # noqa: E731
        pack = {"segments": [rep("cta"), rep("ctg"), {"id": "sp", "kind": "fixed", "sequence": "CAGCAA", "unit_bp": 3}],
                "ranges": {"counted_segments": ["cta", "ctg", "sp"],
                           "bands": [{"label": "normal", "min": 15, "max": 50}, {"label": "pathogenic", "min": 71, "max": None}]},
                "allele_classes": [{"id": "c", "segments": [rep("ctg")], "bands": [{"label": "normal", "min": 11, "max": 29}]},
                                   {"id": "k", "segments": [], "bands": [{"label": "contraction_pathogenic", "min": 1, "max": 3}]}],
                "provenance": {}}
        pc.floor_normal(pack)
        self.assertEqual(pack["ranges"]["bands"][0]["min"], 4)  # 1 + 1 + 2 fixed units
        self.assertEqual(pack["allele_classes"][0]["bands"][0]["min"], 4)
        self.assertEqual(pack["allele_classes"][1]["bands"][0]["min"], 1)  # not a normal band: untouched
        self.assertIn("reported minimum 15", str(pack["provenance"]["/ranges/bands/0"]))


class RiskZygosity(unittest.TestCase):
    def test_rule(self):
        ranges = {"bands": [{"label": "normal", "min": 1, "max": 38}, {"label": "risk", "min": 100, "max": None}],
                  "zygosity_rule": "biallelic"}
        P = {}
        self.assertIs(pc.risk_zygosity({"length_model": {}}, ranges, P), ranges)  # absent: unchanged
        d = {"length_model": {"risk_zygosity_rule": f("monoallelic")}}
        self.assertEqual(pc.risk_zygosity(d, ranges, P)["risk_zygosity_rule"], "monoallelic")
        self.assertIn("/ranges/risk_zygosity_rule", P)
        with self.assertRaisesRegex(pc.BuildError, "monoallelic or biallelic"):
            pc.risk_zygosity({"length_model": {"risk_zygosity_rule": f("dominant")}}, ranges, {})
        with self.assertRaisesRegex(pc.BuildError, "without a risk"):
            pc.risk_zygosity(d, {"bands": ranges["bands"][:1]}, {})

if __name__ == "__main__":
    unittest.main()
