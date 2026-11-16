"""Unit tests for tools/spike.py (windows, header check, removal by name), no tools or data needed."""
import unittest
from pathlib import Path

import spike

HAPS = [{"locus": "L", "map": [{"flank_ref_start0": 1000, "hap": [0, 300]}, {"hap": [300, 330], "segment": "s"},
                               {"flank_ref_start0": 1360, "hap": [330, 630]}]},
        {"locus": "L", "map": [{"flank_ref_start0": 1000, "hap": [0, 300]},
                               {"flank_ref_start0": 1360, "hap": [900, 1200]}]}]
PROV = {"inputs": {"region/L": "x", "paralog/L.paralog1": {"chrom": "chr2", "start0": 50, "end": 900, "sha256": "y"}}}


def rec(name, chrom, pos, cigar="10M", flag=0):
    return f"{name}\t{flag}\t{chrom}\t{pos}\t60\t{cigar}\t=\t1\t0\tA\tI\tRG:Z:x\n"


class Spike(unittest.TestCase):
    def test_mate_windows(self):
        """Mates outside the regions -> mate pos +- MATE_PAD; inside, unpaired, mate-unmapped: none."""
        def r(flag, rnext, pnext):
            return f"q\t{flag}\tchr1\t100\t60\t10M\t{rnext}\t{pnext}\t0\tA\tI\n"
        regs = [("chr1", 0, 5000)]
        self.assertEqual(spike.mate_windows([r(1, "=", 200), r(0, "chrM", 9000), r(9, "chrM", 9000),
                                             r(1, "chrM", 9000), r(1, "=", 5001), r(1, "*", 0)], regs),
                         [("chr1", 4000, 6000), ("chrM", 7999, 9999)])

    def test_read_bed(self):
        import tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
            f.write("# x\nchrM\t0\t16569\n\nchr3\t93469360\t93471673\tAATGG\n")
        self.assertEqual(spike.read_bed(f.name), [("chrM", 0, 16569), ("chr3", 93469360, 93471673)])
        Path(f.name).write_text("chr1\t10\t5\n")
        with self.assertRaises(SystemExit):
            spike.read_bed(f.name)

    def test_windows(self):
        self.assertEqual(spike.windows(HAPS, {"L": ("chr1", "1000", {}, {})}, PROV),
                         [("chr1", 1000, 1660), ("chr2", 50, 900)])
        with self.assertRaises(SystemExit):
            spike.windows(HAPS, {}, {})

    def test_flank_mids_stay_inside_flanks(self):
        mids = spike.flank_mids(HAPS, {"L": ("chr1", "1000", {}, {})})
        self.assertTrue(mids)
        for c, a, b in mids:  # strictly inside some flank record, never in the repeat
            self.assertTrue(any(m["flank_ref_start0"] < a < b < m["flank_ref_start0"] + m["hap"][1] - m["hap"][0]
                                for h in HAPS for m in h["map"] if "flank_ref_start0" in m))

    def test_overlap_uses_cigar_reference_length(self):
        w = [("chr1", 1000, 1660)]
        # 1-based 991 + 10M covers 0-based 990..999: just left of the window; 5M5D reaches 1000 (D consumes ref).
        self.assertFalse(spike.overlaps(rec("a", "chr1", 991).split("\t"), w))
        self.assertTrue(spike.overlaps(rec("a", "chr1", 992, "5M5D5M").split("\t"), w))
        self.assertTrue(spike.overlaps(rec("a", "chr1", 1660, "*").split("\t"), w))  # unmapped mate placed in it
        self.assertFalse(spike.overlaps(rec("a", "chr1", 1661).split("\t"), w))
        self.assertFalse(spike.overlaps(rec("a", "*", 0, "*").split("\t"), w))

    def test_drop_by_name_removes_both_mates(self):
        bg = [rec("in", "chr1", 1200), rec("in", "chr1", 5000, flag=128),  # mate far outside: dropped too
              rec("out", "chr1", 100), rec("out", "chr1", 300), rec("other", "chr2", 1200)]
        kept = spike.drop_windows(bg, [("chr1", 1000, 1660), ("chr2", 50, 900)])
        self.assertEqual([k.split("\t")[0] for k in kept], ["out", "out", "other"])

    def test_headers(self):
        bg = spike.sq(["@HD\tVN:1.6\tSO:coordinate\n", "@SQ\tSN:chr1\tLN:5000\n", "@SQ\tSN:chrUn_alt\tLN:9\n"])
        spike.check_headers(bg, {"chr1": 5000, "chrEBV": 7}, [("chr1", 1, 2)])  # extra contigs either side: fine
        for sim, w in [({"chr1": 4999}, [("chr1", 1, 2)]), ({"chr1": 5000}, [("chr2", 1, 2)])]:
            with self.assertRaises(SystemExit):
                spike.check_headers(bg, sim, w)

    def test_merged_header_and_rg(self):
        h = spike.merged_header(["@HD\tVN:1.6\tSO:coordinate\n", "@SQ\tSN:chr1\tLN:5\n", "@RG\tID:a\tSM:HG002\n"],
                                ["@SQ\tSN:chr1\tLN:5\n", "@SQ\tSN:chrEBV\tLN:7\n", "@RG\tID:b\tSM:bench\n"], "bench")
        self.assertEqual(h, ["@HD\tVN:1.6\n", "@SQ\tSN:chr1\tLN:5\n", "@SQ\tSN:chrEBV\tLN:7\n",
                             "@RG\tID:spike\tSM:bench\n"])
        self.assertTrue(spike.set_rg(rec("a", "chr1", 1)).endswith("\tI\tRG:Z:spike\n"))

    def test_depth(self):
        reads = [rec("a", "chr1", 1, "10M"), rec("b", "chr1", 6, "5M2D5M"), rec("d", "chr1", 1, flag=1024)]
        self.assertAlmostEqual(spike.depth(reads, "chr1", 0, 10), 1.5)  # 10 + 5 bases, the duplicate skipped


if __name__ == "__main__":
    unittest.main()
