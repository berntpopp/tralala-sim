"""Unit tests for tools/callers_long.py (composition scoring, truth units, oracle phase tag), no tools needed.

    python3 -I -m unittest discover -s tools
"""
import tempfile
import unittest
from pathlib import Path

import callers_long as cl

# CJD_PRNP-like copy: fixed r1 (5 bp), body R2 R2 R3 (4 bp units), fixed r4, in 3 bp flanks.
SEQ = "fffAAAAACCCCCCCCGGGGTTTTTfff"
HAP = {"locus": "L", "copy": 1, "fraction": 1.0, "haplotype": "L.c1.1",
       "map": [{"flank_ref_start0": 0, "hap": [0, 3]}, {"hap": [3, 8], "segment": "r1"},
               {"hap": [8, 12], "segment": "body"}, {"hap": [12, 16], "segment": "body"},
               {"hap": [16, 20], "segment": "body"}, {"hap": [20, 25], "segment": "r4"},
               {"flank_ref_start0": 9, "hap": [25, 28]}],
       "segments": [{"id": "r1", "repeat": False}, {"id": "body", "repeat": True}, {"id": "r4", "repeat": False}]}


class Units(unittest.TestCase):
    def test_truth_and_fixed_units(self):
        seqs = {"L.c1.1": SEQ}
        self.assertEqual(cl.truth_units([HAP], seqs), {"L": [["AAAAA", "CCCC", "CCCC", "GGGG", "TTTTT"]]})
        self.assertEqual(cl.fixed_units([HAP], seqs), {"L": ["AAAAA", "TTTTT"]})

    def test_largest_component_wins(self):
        minor = {**HAP, "fraction": 0.3, "haplotype": "L.c1.2"}
        major = {**HAP, "fraction": 0.7}
        self.assertIs(cl.main_components([minor, major])[("L", 1)], major)


class Composition(unittest.TestCase):
    def test_edit(self):
        self.assertEqual(cl.edit(list("AAB"), list("AB")), 1)
        self.assertEqual(cl.edit([], list("AB")), 2)

    def test_comp_acc_pairs_alleles(self):
        t = [list("AAB"), list("AAAAB")]
        self.assertEqual(cl.comp_acc(t, [list("AAAAB"), list("AAB")]), 1.0)  # order-free
        self.assertAlmostEqual(cl.comp_acc(t, [list("AAB"), list("AAAB")]), 1 - 1 / 8)
        self.assertIsNone(cl.comp_acc(t, [list("AAB")]))  # a lost allele is no composition call
        self.assertEqual(cl.comp_acc([list("AB")], [list("CDEFG")]), 0.0)  # floored


class DirectCram(unittest.TestCase):
    def test_cram_passes_through_with_the_flag(self):
        from types import SimpleNamespace
        a = SimpleNamespace(tralala_cram=True, reference="r.fa", tool_path="")
        self.assertEqual(cl.bam_of(a, Path("x.cram"), Path("/nonexistent"), []), Path("x.cram"))
        self.assertEqual(cl.bam_of(SimpleNamespace(), Path("x.bam"), Path("/nonexistent"), []), Path("x.bam"))


class MateRegions(unittest.TestCase):
    def test_mates_and_supplementaries(self):
        sam = ("r1\t65\tchr9\t100\t60\t150M\t=\t5000\t0\tA\tI\n"
               "r2\t2113\tchr9\t69000000\t0\t92M58S\tchr9\t112525919\t0\tA\tI\tSA:Z:chr2,700,+,58M92S,0,0;\n"
               "r3\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n")
        self.assertEqual(cl.mate_regions(sam, pad=100),
                         {"chr9:4900-5100", "chr9:112525819-112526019", "chr2:600-800"})


class Phase(unittest.TestCase):
    def test_nanorepeat_three_alleles(self):
        row = "chr9\t1\t19\tGAA\t3\t130\t9\tAllele_Repeat_Size;Allele_Num_Support_Reads|9;17|58;1|130;19".split("\t")
        self.assertEqual(cl.nr_sizes(row), [130.0, 9.0])
        self.assertEqual(cl.nr_sizes(row[:4] + ["0"] + row[7:]), [])

    def test_haploid_collapses_equal_alleles_only(self):
        self.assertEqual(cl.rec("chrX", 5, [34.2, 33.9], hap=True)[3]["REPCN"], "34")
        self.assertEqual(cl.rec("chrX", 5, [34, 40], hap=True)[3]["REPCN"], "34/40")
        self.assertEqual(cl.rec("chr1", 5, [34, 34])[3]["REPCN"], "34/34")

    def test_tralala_rows(self):
        head = "sample\tlocus\tchrom\tpos\tend\tmotifs\tploidy\tgt\trepcn\trepci\tal_bp\tmc\tclass\tgq"
        text = "\n".join([head, "s\tA\tchr4\t11\t70\tCAG\t2\t1/2\t.\t.\t60,93\t20,31\tdefault,default\t50",
                          "s\tB\tchrX\t11\t40\tGCC\t1\t1\t.\t.\t.\t.\tdefault\t0",
                          "s\tZ\tchr1\t1\t9\tA\t2\t.\t.\t.\t5,5\t5,5\tdefault,default\t10"])
        prim = {"A": ("chr4", 10, "CAG"), "B": ("chrX", 10, "GCC")}
        calls = cl.tralala_rows(text, prim, lambda c: c == "chrX")
        self.assertEqual(calls["A"][3]["REPCN"], "20/31")
        self.assertEqual(calls["B"][3]["REPCN"], ".")
        self.assertNotIn("Z", calls)  # loci outside the run's catalogue are ignored

    def test_tralala_rows_missing_required_columns_fail_loudly(self):
        cols = ["sample", "locus", "chrom", "pos", "end", "motifs", "ploidy", "gt",
                "repcn", "repci", "al_bp", "mc", "class", "gq"]
        row = ["s", "A", "chr4", "11", "70", "CAG", "2", "1/2", "20/31", "20-20/31-31", "60,93", "20,31", "default", "50"]
        prim = {"A": ("chr4", 10, "CAG")}
        for col in ("locus", "motifs", "repcn", "repci", "al_bp", "mc", "gq"):
            renamed = [f"{c}_renamed" if c == col else c for c in cols]
            text = "\t".join(renamed) + "\n" + "\t".join(row)
            with self.assertRaises(KeyError, msg=f"renaming {col} should fail"):
                cl.tralala_rows(text, prim, lambda c: False)
        with self.assertRaises(ValueError):
            cl.tralala_rows("", prim, lambda c: False)

    def test_with_filter_missing_vcf_fails_loudly(self):
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaises(FileNotFoundError):
                cl.with_filter({}, Path(t) / "missing.vcf")

    def test_tralala_caller_arg_defaults_to_tralala(self):
        import argparse
        p = argparse.ArgumentParser()
        cl.add_args(p)
        self.assertEqual(p.parse_args([]).tralala_caller, "tralala")

    def test_tralala_pack_rows_and_mc(self):
        head = "sample\tlocus\tchrom\tpos\tend\tmotifs\tploidy\tgt\trepcn\trepci\tal_bp\tmc\tclass\tgq"
        text = "\n".join([head, "s\tA\tchr6\t11\t70\tCAT,CTG\t2\t1/2\t29/58\t28-30/56-60\t87,174\t0_29,6_52\tdefault\t42"])
        calls = cl.tralala_rows(text, {"A": ("chr6", 10, "CTG")}, lambda c: False, repcn=True)
        self.assertEqual(calls["A"][3]["REPCN"], "29/58")
        self.assertEqual(calls["A"][3]["REPCI"], "28-30/56-60")
        row = {"locus": "A", "truth_mc": "29_0,52_6", "truth_motifs": "CTG,CAT"}
        no_mos = {"mosaic_repcn": ".", "truth_mosaic": ".", "mosaic_hit": "NA"}
        mc = {"mc_exact": 1, "mc_unknown": 0, "mc": "6CAT+52CTG/29CTG", "truth_mc": "6CAT+52CTG/29CTG"}
        self.assertEqual(cl.extra("tralala_pack", calls, row), {"gq": "42", "filter": "NA", **mc, **no_mos})
        self.assertEqual(cl.extra("tralala_pack", {}, row)["mc_exact"], 0)  # no call
        self.assertEqual(cl.extra("tralala_caller", calls, row), {"gq": "42", "filter": "NA", **mc, **no_mos})
        wrong = {**row, "truth_mc": "29_0,41_17"}  # right length split wrongly between motifs (SCA37-like)
        self.assertEqual(cl.extra("tralala_caller", calls, wrong)["mc_exact"], 0)
        for raw in (".", "0_29,."):  # "don't know", whole or per allele: unknown, not exact, no crash
            calls["A"][3]["MC"] = raw
            got = cl.extra("tralala_caller", calls, row)
            self.assertEqual((got["mc_exact"], got["mc_unknown"], got["mc"]), (0, 1, "."))
        self.assertEqual(cl.extra("tralala_caller", {}, row)["mc_unknown"], 0)  # no call at all is not "unknown"
        nocall = cl.tralala_rows("\n".join([head, "s\tA\tchr6\t11\t70\tCAT,CTG\t2\t.\t.\t.\t.\t.\tdefault\t."]),
                                 {"A": ("chr6", 10, "CTG")}, lambda c: False, repcn=True)
        self.assertEqual(cl.extra("tralala_caller", nocall, row)["mc_unknown"], 0)  # a present no-call row neither
        with tempfile.TemporaryDirectory() as t:
            vcf = Path(t) / "c.vcf"
            vcf.write_text("#h\nchr6\t11\tA\tN\t<STR>\t.\tLowSupport\tTRID=A;MOSAIC_REPCN=57;MOSAIC_FRAC=0.12\n")
            self.assertEqual(cl.with_filter(calls, vcf)["A"][3]["FILTER"], "LowSupport")
            self.assertEqual(calls["A"][3]["MOSAIC_REPCN"], "57")

    def test_mosaic_flag_columns(self):
        f = lambda m: {"MOSAIC_REPCN": m} if m else {}  # noqa: E731
        row = {"truth_mosaic": "34", "al_units": "21/21", "truth_repcn": "19/19"}  # al_units = REPCN + 2 here
        self.assertEqual(cl.mosaic(f("35"), row, al_units=False)["mosaic_hit"], "hit")  # REPCN space: 35 vs 34
        self.assertEqual(cl.mosaic(f("37"), row, al_units=False)["mosaic_hit"], "miss")
        self.assertEqual(cl.mosaic(f("36"), row, al_units=True),  # al space: truth 34 + 2 = 36
                         {"mosaic_repcn": "36", "truth_mosaic": "36", "mosaic_hit": "hit"})
        self.assertEqual(cl.mosaic({}, row, al_units=False)["mosaic_hit"], "miss")
        uneven = {"truth_mosaic": "30", "al_units": "12/40", "truth_repcn": "10/35"}  # offsets 2 (short), 5 (long)
        self.assertEqual(cl.mosaic(f("32"), uneven, al_units=True)["mosaic_hit"], "hit")  # from the short allele
        self.assertEqual(cl.mosaic(f("35"), uneven, al_units=True)["mosaic_hit"], "hit")  # from the long allele
        clean = {"truth_mosaic": ".", "al_units": "19/19", "truth_repcn": "19/19"}
        self.assertEqual(cl.mosaic(f("40"), clean, al_units=False)["mosaic_hit"], "fp")
        self.assertEqual(cl.mosaic({}, clean, al_units=True)["mosaic_hit"], "NA")

    def test_amplicon_lifts_read_cap(self):
        import argparse
        amp = argparse.Namespace(sex="female", threads=4, assay="amplicon")
        self.assertEqual(cl.tralala_common(amp)[-2:], ["--max-long-reads", 0])
        self.assertNotIn("--max-long-reads", cl.tralala_common(argparse.Namespace(sex="male", threads=4, assay="wgs")))
        keep = argparse.Namespace(sex="female", threads=4, assay="amplicon", keep_read_cap=True)
        self.assertNotIn("--max-long-reads", cl.tralala_common(keep))

    def test_hp_tag(self):
        self.assertTrue(cl.hp_tag("tll:20dc781a:SCA7_ATXN7.c2.1:67\t0\tchr3").endswith("\tHP:i:2"))
        self.assertEqual(cl.hp_tag("@HD\tVN:1.6"), "@HD\tVN:1.6")
        self.assertEqual(cl.hp_tag("other_read\t0\tchr3"), "other_read\t0\tchr3")


class Flank(unittest.TestCase):
    def test_aligned_flank(self):
        # DM1 EMQN amplicon: reads at 45770128 over [45770204, 45770264); 35 bp aligned right flank, one clipped read
        alns = [(45770128, "77M21D74M")] * 3 + [(45770128, "139M75S")]
        self.assertEqual(cl.aligned_flank(45770204, 45770264, alns), 35)
        self.assertEqual(cl.aligned_flank(45770204, 45770264, [(45770128, "139M75S")]), 2)
        self.assertIsNone(cl.aligned_flank(1, 2, []))

    def test_flank_opt(self):
        a = type("A", (), {})()
        self.assertEqual(cl.flank_opt(a, "--flank-len", 250), [])  # not measured: the caller's default
        a.read_flank = 35
        self.assertEqual(cl.flank_opt(a, "--flank-len", 250), ["--flank-len", 25])
        a.read_flank = 4
        self.assertEqual(cl.flank_opt(a, "--flank-len", 250), ["--flank-len", 10])
        a.read_flank = 8000  # WGS
        self.assertEqual(cl.flank_opt(a, "--flank-len", 250), [])


if __name__ == "__main__":
    unittest.main()
