"""Unit tests for tools/pack_segments.py (ordered-segment loci) on tiny synthetic sequences.

    python3 -I -m unittest discover -s tools
"""
import copy
import unittest

import build_pack as bp
import pack_segments as ps
from test_build_pack import DRAFT, FLANK3, FLANK5, Genome, f

REP = lambda i, units, **kw: {"id": i, "kind": "repeat", "units": {u: u for u in units}, **kw}  # noqa: E731
FIX = lambda i, seq, **kw: {"id": i, "kind": "fixed", "sequence": seq, **kw}  # noqa: E731
# (CTG)8 + fixed prefix TTGCTGCTTTTGCTGCTG (an ATXN3-like layout), in a toy genome
BODY = "CTG" * 8 + "TTGCTGCTTTTGCTGCTG"
SEG_GENOME = FLANK5 + BODY + FLANK3


class Parse(unittest.TestCase):
    def test_repeat_then_fixed(self):
        segs = [REP("body", ["CTG"]), FIX("prefix", "TTGCTGCTTTTGCTGCTG", unit_bp=3)]
        (p,) = ps.parse(BODY, segs)
        self.assertEqual(p, (("CTG",) * 8, ()))
        self.assertEqual(ps.copies(segs, p), 14)  # 8 + 6 triplets of the fixed prefix
        self.assertEqual(ps.structure(segs, p), "(CTG)8 | TTGCTGCTTTTGCTGCTG")

    def test_ambiguous_boundary_is_two_parses(self):  # CAGA may end tract 1 or start tract 2
        segs = [REP("a", ["CAGG", "CAGA"]), REP("b", ["CAGA"])]
        self.assertEqual(len(ps.parse("CAGGCAGACAGA", segs)), 2)
        segs[0]["edge"] = ["CAGG"]  # an interruption is internal: tract 1 starts and ends with CAGG
        self.assertEqual(ps.parse("CAGGCAGACAGA", segs), ((("CAGG",), ("CAGA", "CAGA")),))
        self.assertEqual(ps.parse("CAGGCAGACAGGCAGA", segs), ((("CAGG", "CAGA", "CAGG"), ("CAGA",)),))

    def test_fixed_length_repeat(self):
        segs = [REP("s", ["A1", "B1"], length={"dist": "fixed", "value": 2}), REP("b", ["A1", "B1"])]
        self.assertEqual(ps.parse("B1A1B1A1A1", segs), ((("B1", "A1"), ("B1", "A1", "A1")),))

    def test_empty_fixed_and_no_parse(self):
        segs = [REP("a", ["CAG"]), FIX("gap", ""), REP("b", ["CCG"])]
        self.assertEqual(ps.parse("CAGCCG", segs), ((("CAG",), (), ("CCG",)),))
        self.assertEqual(ps.copies(segs, ps.parse("CAGCCG", segs)[0]), 2)  # empty fixed = 0 units
        self.assertEqual(ps.parse("CAGTCCG", segs), ())

    def test_one_parse_checks_flanks(self):
        segs = [REP("a", ["CAG"])]
        with self.assertRaisesRegex(bp.BuildError, "continues into the left flank"):
            ps.one_parse("CAGCAG", segs, "TTCAG", "TT", "x")
        with self.assertRaisesRegex(bp.BuildError, "more than one"):
            ps.one_parse("CAGAA", [REP("a", ["CAG", "A"]), REP("b", ["A"])], "TT", "TT", "x")

    def test_min_len(self):
        self.assertEqual(ps.min_len({"start": {"B": 1}, "transitions": {"B": {"A": 1}}, "end_states": ["A"]}), 2)


SEGMENTS = [{"id": "body", "kind": "repeat", "units": ["CTG"], "length": {"dist": "from_total_length"}},
            {"id": "prefix", "kind": "fixed", "sequence": "TTGCTGCTTTTGCTGCTG", "unit_bp": 3}]


class Build(Genome):
    genome = SEG_GENOME

    def draft(self):
        d = copy.deepcopy(DRAFT)
        d["model"]["class"] = "complex"
        d["motifs"]["segments"] = f(copy.deepcopy(SEGMENTS))
        d["coordinates"]["hg38"].update(start0=40, end=40 + len(BODY))
        d["reference_alleles"]["hg38"] = {"copies": 14, "normal": True}
        return d

    def test_pack(self):
        pack, _, _ = self.build(self.draft())
        self.assertEqual(pack["segments"][1], {"id": "prefix", "kind": "fixed", "sequence": "TTGCTGCTTTTGCTGCTG",
                                               "unit_bp": 3})
        self.assertEqual(pack["segments"][0]["length"], {"kind": "uniform", "min": 1, "max": 24})  # band 5-30 minus 6
        self.assertEqual(pack["builds"]["hg38"]["reference_allele"],
                         {"copies": 14, "normal": True, "structure": "(CTG)8 | TTGCTGCTTTTGCTGCTG"})
        self.assertEqual(pack["ranges"]["counted_segments"], ["body", "prefix"])
        self.assertEqual(bp.dump(pack), bp.dump(self.build(self.draft())[0]))

    def test_copy_mismatch_is_an_error(self):
        d = self.draft()
        d["reference_alleles"]["hg38"]["copies"] = 8
        with self.assertRaisesRegex(bp.BuildError, "draft 8 != genome 14"):
            self.build(d)

    def test_fixed_sequence_must_be_in_the_genome(self):
        d = self.draft()
        d["motifs"]["segments"]["value"][1]["sequence"] = "TTGCTGCTTTTGCTGCTA"
        with self.assertRaisesRegex(bp.BuildError, "no decomposition"):
            self.build(d)

    def test_unit_bp_must_divide(self):
        d = self.draft()
        d["motifs"]["segments"]["value"][1]["unit_bp"] = 4
        with self.assertRaisesRegex(bp.BuildError, "multiple of unit_bp"):
            self.build(d)

    def test_class_replaces_a_segment(self):
        d = self.draft()
        d["motifs"]["segment_classes"] = f({"no_prefix": {"segments": [{"id": "prefix", "kind": "fixed", "sequence": ""}]}})
        pack, _, _ = self.build(d)
        self.assertEqual(pack["allele_classes"], [{"id": "no_prefix", "weight": 0, "segments": [
            {"id": "prefix", "kind": "fixed", "sequence": ""}]}])

    def test_class_repeat_with_a_curated_chain(self):  # the RCPS_EIF4A3 c_expanded shape (C^n, optional final A)
        d = self.draft()
        chain = {"start": {"CTG": 1.0}, "transitions": {"CTG": {"CTG": 1.0}}, "end_states": ["CTG"]}
        seg = {"id": "body", "kind": "repeat", "units": ["CTG"], "chain": chain, "length": {"dist": "uniform", "min": 2, "max": 4}}
        d["motifs"]["segment_classes"] = f({"long": {"segments": [seg]}})
        pack, _, _ = self.build(d)
        self.assertEqual(pack["allele_classes"][0]["segments"][0]["chain"], chain)
        seg["units"] = ["CTG", "AAA"]
        with self.assertRaisesRegex(bp.BuildError, "known units"):
            self.build(d)
        seg["units"], seg["chain"] = ["CTG"], dict(chain, end_states=[])
        with self.assertRaisesRegex(bp.BuildError, "over its units"):  # end states are required
            self.build(d)
        d["motifs"]["segments"]["value"][0]["units"] = ["CTG", "CAG"]  # a second unit, as EIF4A3's C and A
        two = {"start": {"CTG": 1.0}, "transitions": {"CTG": {"CTG": 0.5, "CAG": 0.5}}, "end_states": ["CTG", "CAG"]}
        seg["units"], seg["chain"] = ["CTG", "CAG"], two
        self.assertEqual(self.build(d)[0]["allele_classes"][0]["segments"][0]["chain"], two)
        seg["chain"], seg["length"] = dict(two, end_states=["CAG"]), {"dist": "fixed", "value": 1}
        with self.assertRaisesRegex(bp.BuildError, "chain needs 2 units"):  # CTG then CAG: 2 units at least
            self.build(d)

    def test_class_fixed_cannot_replace_a_counted_repeat(self):
        # the uncounted case is OPDM_TBC1D7's pure_ccg class (make packs-check)
        d = self.draft()
        d["motifs"]["segment_classes"] = f({"no_body": {"segments": [{"id": "body", "kind": "fixed", "sequence": ""}]}})
        with self.assertRaisesRegex(bp.BuildError, "same kind"):
            self.build(d)

    def test_curated_chain_must_hold_the_reference(self):
        d = self.draft()
        body = d["motifs"]["segments"]["value"][0]
        body["chain"] = {"start": {"CTG": 1.0}, "transitions": {"CTG": {"CTG": 1.0}}, "end_states": ["CTG"]}
        pack, _, _ = self.build(d)
        self.assertEqual(pack["segments"][0]["chain"], body["chain"])
        body["chain"] = {"start": {"CTG": 1.0}, "transitions": {}, "end_states": ["CTG"]}
        with self.assertRaisesRegex(bp.BuildError, "not a path"):
            self.build(d)
        body["edge"] = ["CTG"]
        body["chain"] = {"start": {"CTG": 1.0}, "transitions": {"CTG": {"CTG": 1.0}}, "end_states": []}
        with self.assertRaisesRegex(bp.BuildError, "over its units"):  # end states are required
            self.build(d)
        body["units"], body["chain"] = ["CTG", "CAG"], {"start": {"CAG": 1.0, "CTG": 1.0}, "transitions": {"CTG": {"CTG": 1.0}},
                                                         "end_states": ["CTG"]}
        with self.assertRaisesRegex(bp.BuildError, "edge"):
            self.build(d)
        body["chain"] = {"start": {"CAG": 1.0}, "transitions": {}, "end_states": ["CAG"]}
        body["units"] = ["CTG"]
        with self.assertRaisesRegex(bp.BuildError, "over its units"):
            self.build(d)

    def test_stopped_locus(self):
        with self.assertRaisesRegex(bp.BuildError, "issue #16"):
            bp.build_pack("MRUPAV_PLIN4", dict(self.draft(), strchive_id="MRUPAV_PLIN4"), self.genomes, ["hg38"], self.lk)


if __name__ == "__main__":
    unittest.main()
