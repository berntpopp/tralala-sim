"""Unit tests for tools/realism.py on tiny synthetic SAM text, no samtools or data needed."""
import unittest
from collections import Counter

import realism

LOCUS = ("chr1", 1000, 1030, "L")  # repeat chr1:1000-1030 (0-based half-open)


def sam(name, pos1, cigar, flag=0, mapq=60, tlen=0, tags=("NM:i:0",)):
    return "\t".join([name, str(flag), "chr1", str(pos1), str(mapq), cigar, "=", "1", str(tlen), "A", "I", *tags])


class Parse(unittest.TestCase):
    def test_flags_skipped(self):
        for flag in (0x4, 0x100, 0x800, 0x400, 0x200):
            self.assertIsNone(realism.parse_read(sam("r", 1, "10M", flag), 1000, 1030))

    def test_md_mismatch_positions_and_indels(self):
        # 5M 2I 5M 3D 10M from 0-based 100; MD: 2 match, A mismatch at 102, 7 match, ^GGG deletion, 3 match,
        # C mismatch at 116, 6 match
        x = realism.parse_read(sam("r", 101, "5M2I5M3D10M", tags=("MD:Z:2A7^GGG3C6", "NM:i:7")), 1000, 1030)
        self.assertEqual(x["mm"], [102, 116])
        self.assertEqual((x["ins"], x["dels"], x["end"], x["qlen"], x["nm"]), ([105], [110], 123, 22, 7))
        self.assertEqual(x["blocks"], [(100, 105), (105, 110), (113, 123)])

    def test_eqx_cigar_beats_md_and_no_md_is_unknown(self):
        x = realism.parse_read(sam("r", 1, "3=1X4=", tags=("MD:Z:8",)), 1000, 1030)
        self.assertEqual(x["mm"], [3])
        self.assertIsNone(realism.parse_read(sam("r", 1, "8M"), 1000, 1030)["mm"])

    def test_spanning_repeat_length(self):
        # starts 20 bp before the repeat, 6 bp insertion inside it: repeat length in the read is 36
        x = realism.parse_read(sam("r", 981, "4S30M6I40M2S"), 1000, 1030)
        self.assertEqual(x["span"], 36)
        self.assertEqual((x["sclip"], x["qlen"]), (6, 82))
        # a deletion that covers the repeat start still anchors the length (all 5 bp count: it touches the repeat)
        self.assertEqual(realism.parse_read(sam("r", 981, "19M5D46M"), 1000, 1030)["span"], 25)
        # an expansion left-aligned onto the anchor base just before the repeat still counts
        self.assertEqual(realism.parse_read(sam("r", 981, "19M27I60M"), 1000, 1030)["span"], 57)
        # too little anchor on the right: not spanning
        self.assertIsNone(realism.parse_read(sam("r", 981, "55M"), 1000, 1030)["span"])


class Distances(unittest.TestCase):
    def test_ks_w1_jsd(self):
        a = list(range(100))
        self.assertEqual(realism.ks(a, a), 0.0)
        self.assertEqual(realism.w1_iqr(a, a), 0.0)
        self.assertAlmostEqual(realism.ks([x + 50 for x in a], a), 0.5)
        self.assertAlmostEqual(realism.w1_iqr([x + 50 for x in a], a), 1.0, places=1)  # shift 50 / IQR 50
        self.assertEqual(realism.w1_iqr([1, 1], [1, 1]), 0.0)
        self.assertEqual(realism.jsd([1, 1], [2, 2]), 0.0)
        self.assertAlmostEqual(realism.jsd([1, 0], [0, 1]), 1.0)

    def test_bins(self):
        self.assertEqual([realism.bin_of("mapq", q) for q in (0, 5, 30, 59, 60)], [0, 1, 2, 3, 4])
        self.assertEqual([realism.bin_of("repeat_len_dev_bp", d) for d in (0, 2, 3, 6, 40)], [0, 1, 2, 3, 3])
        self.assertEqual([realism.bin_of("gc_bin", g) for g in (0.1, 0.4, 0.5, 0.6, 0.9)], [0, 1, 2, 3, 4])


class Features(unittest.TestCase):
    def reads(self):
        out = []
        for i in range(10):  # fixed-end reads spanning the repeat, one with a 3 bp stutter
            cig = "30M3I40M" if i == 0 else "70M"
            out.append(realism.parse_read(sam(f"s{i}", 981, cig, tags=("MD:Z:70",)), 1000, 1030))
        for i in range(10):  # flank reads, proper pairs, one mismatch each
            out.append(realism.parse_read(
                sam(f"f{i}", 101 + 50 * i, "100M", flag=0x1 | 0x2 | 0x40, tlen=-300, tags=("MD:Z:50A49",)),
                1000, 1030))
        return out

    def test_locus_features(self):
        cont, cat, scal = realism.locus_features(self.reads(), LOCUS, 1000, None)
        self.assertEqual(cont["insert_size"], [300] * 10)
        self.assertEqual(cont["mismatch_rate_flank"], [0.01] * 10)
        self.assertEqual(cat["mismatches_per_read_flank"], Counter({1: 10}))
        self.assertEqual(sorted(cont["repeat_len_dev_bp"]), [0] * 9 + [3])
        self.assertEqual(cont["mismatch_rate_in_repeat"], [0.0] * 10)
        self.assertEqual(scal["fixed_start_frac"], 0.5)  # the 10 spanning reads share start 980
        self.assertGreater(scal["repeat_flank_depth_ratio"], 1)  # 10 reads on the repeat, ~2 per flank base

    def test_signed_length_error_vs_truth(self):
        # spans 30 (x9) and 33; truth 32/40: errors -2 (x9) and +1; without truth, no error metric
        cont, cat, scal = realism.locus_features(self.reads(), LOCUS, 1000, None, [32, 40])
        self.assertEqual(sorted(cont["repeat_len_err_bp"]), [-2] * 9 + [1])
        self.assertEqual(cat["repeat_len_err_bp_cat"], Counter({2: 9, 4: 1}))
        self.assertEqual(scal["repeat_len_bias_bp"], -2)
        self.assertNotIn("repeat_len_err_bp", realism.locus_features(self.reads(), LOCUS, 1000, None)[0])
        self.assertEqual([realism.bin_of("repeat_len_err_bp", e) for e in (-9, -3, -1, 0, 2, 5, 6)], list(range(7)))

    def test_compare_identical_sides_pass(self):
        loci = [LOCUS]
        s = realism.side({"L": self.reads()}, loci, 1000, {"L": None})
        rows = realism.compare(s, s, s, s, ["pooled", "L"])
        gated = [r for r in rows if r[11]]
        self.assertTrue(gated)
        self.assertTrue(all(r[11] == "pass" for r in gated), gated)


if __name__ == "__main__":
    unittest.main()
