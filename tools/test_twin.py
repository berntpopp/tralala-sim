import gzip
import tempfile
import unittest
from pathlib import Path

import twin

PACK = {"segments": [{"id": "body", "kind": "repeat", "chain": {"start": {"CAG": 1.0}}}], "units": {"CAG": "CAG"},
        "builds": {"hg38": {"chrom": "chr4", "start0": 1000, "end": 1060, "reference_allele": {"copies": 20}}}}


def rep(sid, unit):
    return {"id": sid, "kind": "repeat", "length": {"kind": "uniform", "min": 1, "max": 50},
            "chain": {"start": {unit: 1.0}, "transitions": {unit: {unit: 1.0}}, "end_states": [unit]}}


# (CAG)4 CAACAG (CCG)3 at chr4:100-127, the HD_HTT layout in small
SEG = {"id": "SEG", "units": {"CAG": "CAG", "CCG": "CCG"},
       "segments": [rep("cag", "CAG"), {"id": "mid", "kind": "fixed", "sequence": "CAACAG"}, rep("ccg", "CCG")],
       "builds": {"hg38": {"chrom": "chr4", "start0": 100, "end": 127,
                           "reference_allele": {"copies": 8, "structure": "(CAG)4 | CAACAG | (CCG)3"}}}}
SPANS = [("cag", 100, 112, 4, "CAG"), ("ccg", 118, 127, 3, "CCG")]


class FakeFasta:
    def fetch(self, chrom, s, e):
        return ("N" * 100 + "CAG" * 4 + "CAACAG" + "CCG" * 3 + "N" * 100)[s:e]


class TwinTest(unittest.TestCase):
    def test_delta_from_truth_reference(self):
        # truth interval differs from the pack's (19 ref repeats there, 20 in the pack): shift by the delta
        rows = {"chr4": [(1003, 1060, "CTG", 19, 17, 25, "MULTI", None)]}
        self.assertEqual(twin.match(PACK, rows)[0], {"body": [18, 26]})
        # empty class placeholders do not make a pack multi-segment
        placeholder = dict(PACK, segments=PACK["segments"] + [{"id": "b2", "kind": "fixed", "sequence": ""}])
        self.assertEqual(twin.match(placeholder, rows)[0], {"body": [18, 26]})

    def test_motif_and_ambiguity(self):
        self.assertIsNone(twin.match(PACK, {"chr4": [(1000, 1060, "CAGG", 15, 15, 15, "HOM", None)]})[0])
        two = {"chr4": [(1000, 1030, "AGC", 10, 10, 11, "HET", None), (1030, 1060, "GCA", 10, 9, 10, "HET", None)]}
        self.assertIsNone(twin.match(PACK, two)[0])

    def test_t2t_length_conflict(self):
        # SCA8 in small: hg38 interval 60 bp, T2T interval 54 bp; a row with T2T count 2 below its reference fits,
        # one 3 below misplaces CHM13
        t2t = dict(PACK, builds=dict(PACK["builds"], t2t={"start0": 0, "end": 54}))
        self.assertIsNone(twin.t2t_length_conflict(t2t, [(1003, 1060, "CTG", 19, 17, 25, "HET", 17)]))
        self.assertIn("54 bp", twin.t2t_length_conflict(t2t, [(1003, 1060, "CTG", 19, 16, 25, "HET", 16)]))
        self.assertIsNone(twin.t2t_length_conflict(t2t, [(1003, 1060, "CTG", 19, 16, 25, "MULTI", None)]))
        self.assertIsNone(twin.t2t_length_conflict(PACK, [(1003, 1060, "CTG", 19, 16, 25, "HET", 16)]))

    def test_segment_spans(self):
        self.assertEqual(twin.segment_spans(SEG, FakeFasta()), (SPANS, None))
        patched = dict(SEG, builds={"hg38": dict(SEG["builds"]["hg38"], patches=[{}])})
        self.assertIn("patched", twin.segment_spans(patched, FakeFasta())[1])
        wrong = dict(SEG, builds={"hg38": dict(SEG["builds"]["hg38"], end=130)})
        self.assertIsNone(twin.segment_spans(wrong, FakeFasta())[0])

    def test_match_segments(self):
        b = SEG["builds"]["hg38"]
        # CAG row reaching into the fixed CAACAG: the cag segment; ccg keeps its 3 reference units
        lens, rows = twin.match(SEG, {"chr4": [(99, 115, "AGC", 5, 4, 9, "HET", None)]}, FakeFasta())
        self.assertEqual(lens, {"cag": [3, 8], "ccg": [3, 3]})
        self.assertEqual(len(rows), 1)
        both = [(100, 112, "CAG", 4, 4, 6, "HET", None), (118, 127, "GCC", 3, 2, 3, "HET", None)]
        self.assertEqual(twin.match_segments(b, {"chr4": both}, SPANS)[0], {"cag": [4, 6], "ccg": [2, 3]})
        # a hom-ref row with another motif is ignored; a changing one is not
        other = (105, 120, "CA", 7, 7, 7, "HOMREF", None)
        self.assertEqual(twin.match_segments(b, {"chr4": both + [other]}, SPANS)[0]["cag"], [4, 6])
        self.assertIn("matches no", twin.match_segments(b, {"chr4": [other[:4] + (6, 8, "HET", None)]}, SPANS)[1])
        spans2 = [("x", 100, 112, 4, "CAG"), ("y", 118, 127, 3, "CAG")]
        self.assertIn("spans segments x+y", twin.match_segments(b, {"chr4": [(100, 127, "CAG", 9, 9, 10, "HET", None)]},
                                                                spans2)[1])
        twice = [(100, 106, "CAG", 2, 2, 3, "HET", None), (106, 112, "CAG", 2, 2, 2, "HOM", None)]
        self.assertIn("both on segment cag", twin.match_segments(b, {"chr4": twice}, SPANS)[1])
        self.assertIn("0 truth rows", twin.match_segments(b, {}, SPANS)[1])
        self.assertIn("T2T", twin.match_segments(b, {"chr4": [(100, 112, "CAG", 4, 4, 6, "HET", 5)]}, SPANS)[1])
        self.assertIn("gives", twin.match_segments(b, {"chr4": [(100, 112, "CAG", 4, 0, 4, "HET", None)]}, SPANS)[1])

    def test_t2t_conflict(self):
        # SCA10-like: truth HOM 16/16, but CHM13 (T2T) has 15, so one haplotype is wrong; skip, not simulate it
        self.assertIn("T2T", twin.match(PACK, {"chr4": [(1000, 1060, "CAG", 20, 22, 22, "HOM", 21)]})[1])
        self.assertIsNotNone(twin.match(PACK, {"chr4": [(1000, 1060, "CAG", 20, 21, 22, "HET", 21)]})[0])

    def test_ref_chain_keeps_interruptions(self):
        p = {"units": {"CAG": "CAG", "CAA": "CAA"},
             "builds": {"hg38": {"reference_allele": {"structure": "(CAG)1 CAA (CAG)1 CAA (CAG)15"}}}}
        self.assertEqual(twin.ref_chain(p, 12), ["CAG", "CAA", "CAG", "CAA"] + ["CAG"] * 8)
        self.assertEqual(twin.ref_chain(p, 21), ["CAG", "CAA", "CAG", "CAA"] + ["CAG"] * 17)
        self.assertIsNone(twin.ref_chain(p, 4))  # the tail cannot shrink below one unit
        tie = {"units": {"CTG": "CTG", "ATG": "ATG"},
               "builds": {"hg38": {"reference_allele": {"structure": "(CTG)3 ATG (CTG)3"}}}}
        self.assertEqual(twin.ref_chain(tie, 8), ["CTG"] * 3 + ["ATG"] + ["CTG"] * 4)  # ties: the 3' run
        self.assertIsNone(twin.ref_chain({"units": {}, "builds": {"hg38": {"reference_allele": {}}}}, 3))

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
