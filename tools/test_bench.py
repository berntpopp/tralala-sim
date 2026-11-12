"""Unit tests for tools/bench.py (truth vs ExpansionHunter comparison, sweep values), no tools needed.

    python3 -I -m unittest discover -s tools
"""
import tempfile
import unittest
from pathlib import Path

import bench

TRUTH = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
         "chr3\t100\tSCA7\tN\tN\t.\tPASS\tTRID=SCA7;END=130;MOTIFS=CAG;STRUC=<TR>\tGT:AL:MC:REPCN\t1|2:114,30:38,10:38/10\n"
         "chr3\t500\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\n"
         "chr4\t100\tDM2\tN\tN\t.\tPASS\tTRID=DM2;END=190;MOTIFS=CCTG,TG;STRUC=<TR>\tGT:AL:MC:REPCN\t1|1:90,90:20_5,20_5:20/20\n")
EH = ("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbench\n"
      "chr3\t100\t.\tC\t<STR38>\t.\tPASS\tEND=130;REF=10;REPID=SCA7\tGT:SO:REPCN:REPCI\t0/1:x:10/38:10-10/38-38\n"
      "chr4\t100\t.\tC\t<STR22>\t.\tPASS\tEND=190;REF=20;REPID=DM2\tGT:SO:REPCN:REPCI\t1/1:x:22/22:22-22/22-22\n")


def parse(text):
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "x.vcf"
        p.write_text(text)
        return bench.records(p)


class Compare(unittest.TestCase):
    def test_unphased_exact_and_error(self):
        rows = {r["locus"]: r for r in bench.compare(parse(TRUTH), parse(EH))}
        self.assertEqual(set(rows), {"SCA7", "DM2"})  # the flank SNP record is skipped
        self.assertEqual((rows["SCA7"]["exact"], rows["SCA7"]["abs_err"]), (1, 0))  # 38/10 vs 10/38
        # DM2: truth counts 20 CCTG, EH's (CCTG)* over the whole 90 bp sees 22.5 -> 22: AL units match
        self.assertEqual((rows["DM2"]["exact"], rows["DM2"]["abs_err"], rows["DM2"]["al_units"]), (0, 4, "22/22"))
        self.assertEqual(rows["DM2"]["exact_al_units"], 1)

    def test_no_call(self):
        (row,) = [r for r in bench.compare(parse(TRUTH), {}) if r["locus"] == "SCA7"]
        self.assertEqual((row["eh_repcn"], row["exact"], row["abs_err"]), (".", 0, "NA"))


class Sweep(unittest.TestCase):
    def test_values_and_segment(self):
        pack = {"ranges": {"bands": [{"min": 4, "max": 27}, {"min": 28, "max": 33}, {"min": 37, "max": None}],
                           "counted_segments": ["cag"]},
                "segments": [{"id": "q", "kind": "repeat", "length": {"kind": "fixed", "value": 9}},
                             {"id": "a", "kind": "repeat", "length": {"kind": "uniform", "min": 1, "max": 9}},
                             {"id": "cag", "kind": "repeat", "length": {"kind": "uniform", "min": 1, "max": 30}},
                             {"id": "x", "kind": "fixed"}]}
        self.assertEqual(bench.sweep_values(pack), [4, 27, 28, 33, 37, 74])
        self.assertEqual(bench.swept_segment(pack), "cag")
        self.assertEqual(bench.sweep_values({"ranges": {}}), [])


if __name__ == "__main__":
    unittest.main()
