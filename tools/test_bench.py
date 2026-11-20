"""Unit tests for tools/bench.py (truth vs ExpansionHunter comparison, sweep values), no tools needed.

    python3 -I -m unittest discover -s tools
"""
import tempfile
import tomllib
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

    def test_expansionhunter_filter_reaches_the_row(self):
        import callers_long as cl
        eh = parse(EH.replace("\tPASS\tEND=190", "\tLowDepth\tEND=190"))
        rows = {r["locus"]: r for r in bench.compare(parse(TRUTH), eh)}
        self.assertEqual({k: cl.extra("expansionhunter", eh, r) for k, r in rows.items()},
                         {"SCA7": {"filter": "PASS"}, "DM2": {"filter": "LowDepth"}})
        self.assertEqual(cl.extra("expansionhunter", {}, rows["SCA7"]), {"filter": "NA"})  # no call
        self.assertEqual(cl.EXTRA_COLS["expansionhunter"], ["filter"])

    def test_al_units_scoring_for_interval_callers(self):
        # #87: a caller reporting the whole interval in primary units is scored on al_units, not truth REPCN
        rows = {r["locus"]: r for r in bench.compare(parse(TRUTH), parse(EH), repcn=False)}
        self.assertEqual((rows["DM2"]["exact"], rows["DM2"]["abs_err"], rows["DM2"]["within1"]), (1, 0, 1))

    def test_cost_and_prov_columns(self):
        import argparse
        a = argparse.Namespace(caller="tralala_pack", tralala_caller="python3", tool_path=None)
        self.assertEqual(len(bench.caller_sha(a)), 12)
        c = bench.cost(0, 0)
        self.assertEqual(set(c), {"wall_s", "cpu_s", "max_rss_mb"})
        with tempfile.TemporaryDirectory() as d:
            p = bench.prov(a, Path(d), "x")
        self.assertEqual(set(p) | set(c), set(bench.PROV_COLS))

    def test_no_call(self):
        (row,) = [r for r in bench.compare(parse(TRUTH), {}) if r["locus"] == "SCA7"]
        self.assertEqual((row["eh_repcn"], row["exact"], row["abs_err"]), (".", 0, "NA"))

    def test_partial_genotype_is_no_call(self):
        # Low-coverage ExpansionHunter: a missing allele ('12/.', './.') is a no-call, not a crash.
        self.assertEqual([bench.counts(t) for t in ("./.", "12/.", "./12", "12/10")], [None, None, None, [10, 12]])
        for repcn, repci in (("12/.", "12-12/."), ("./.", "./.")):
            eh = EH.replace("10/38:10-10/38-38", f"{repcn}:{repci}")
            (row,) = [r for r in bench.compare(parse(TRUTH), parse(eh)) if r["locus"] == "SCA7"]
            self.assertEqual((row["eh_repcn"], row["exact"], row["ci_contains"]), (".", 0, ""))

    def test_per_segment_join(self):
        # HTT-style EH output: one record per VariantId, joined to truth.json segments.
        truth = parse("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"
                      "chr4\t10\tHTT\tN\tN\t.\tPASS\tTRID=HTT;END=90;MOTIFS=CAG,CCG;STRUC=<TR>\tGT:AL:MC:REPCN\t1|2:60,90:x:19/26\n")
        eh = parse("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tb\n"
                   "chr4\t10\t.\tC\t.\t.\tPASS\tREPID=HTT_cag\tGT:REPCN\t0/1:19/26\n"
                   "chr4\t80\t.\tC\t.\t.\tPASS\tREPID=HTT_ccg\tGT:REPCN\t0/0:7/8\n")
        haps = [{"locus": "HTT", "copy": c, "fraction": 1.0, "segments": [
            {"id": "cag", "repeat": True, "units": n}, {"id": "ccg", "repeat": True, "units": 7}]}
            for c, n in [(1, 26), (2, 19)]]
        haps.append({"locus": "HTT", "copy": 2, "fraction": 0.0, "segments": []})  # minor component
        rows = {r["locus"]: r for r in bench.compare(truth, eh, bench.segment_truth(haps))}
        self.assertEqual(set(rows), {"HTT_cag", "HTT_ccg"})
        self.assertEqual((rows["HTT_cag"]["exact"], rows["HTT_cag"]["truth_repcn"]), (1, "19/26"))
        self.assertEqual((rows["HTT_ccg"]["exact"], rows["HTT_ccg"]["abs_err"]), (0, 1))


H = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbench\n"


class LongRead(unittest.TestCase):
    # Record lines from the SCA7 12/60 pilot (hg38, PBSIM3 HiFi), sequences shortened.
    def test_callers_to_units(self):
        longtr = H + ("chr3\t63912686\tSCA7\tCAG\tC,C\t.\t.\tSTART=63912686;END=63912715;MOTIF=CAG;PERIOD=3\t"
                      "GT:GB:Q\t1|2:6|150:1.00\n")
        straglr = H + ("chr3\t63912685\t.\tG\t<CNV:TR>,<CNV:TR>\t.\tPASS\tEND=63912715;LOCUS=SCA7;RUS_REF=CAG;"
                       "RB=37,180\tGT:DP:AS\t1/2:30:15,15\n"
                       "chr4\t100\t.\tG\t<CNV:TR>\t.\tPASS\tEND=130;LOCUS=HOM;RUS_REF=CAG;RB=36\tGT\t0/1\n")
        strkit = H + "chr3\t63912685\tSCA7\tG\tG,G\t.\t.\tVT=str;MOTIF=CAG\tGT:DP:MC\t1/2:30:12,59\n"
        nocall = H + "chr3\t63912686\tSCA7\tCAG\t.\t.\t.\tSTART=63912686;END=63912715;PERIOD=3\tGT:GB\t.:.\n"
        rep = lambda t, c: {k: v[3]["REPCN"] for k, v in bench.lr_records(t, c).items()}
        self.assertEqual(bench.lr_records(longtr, "longtr", {"SCA7": "CAG"})["SCA7"][3]["REPCN"], "12/60")
        self.assertEqual(bench.lr_records(longtr.replace("1|2:6|150", "1/2:6/150"), "longtr", {"SCA7": "CAG"})
                         ["SCA7"][3]["REPCN"], "12/60")  # unphased GB (#79)
        # FRDA pilot record: a motif list gives PERIOD=-1, so units use the catalogue's first motif (18 bp + GB)
        frda = H + ("chr9\t69037286\tFRDA\tGAA\tG,G\t.\t.\tSTART=69037287;END=69037304;MOTIF=GAA,GAAGGA;PERIOD=-1\t"
                    "GT:GB\t1|2:-3|44\n")
        self.assertEqual(bench.lr_records(frda, "longtr", {"FRDA": "GAA,GAAGGA"})["FRDA"][3]["REPCN"], "5/21")
        straglr += "chr3\t138946020\t.\tC\t\t.\tPASS\tEND=138946062;LOCUS=FOXL2;RUL_REF=12\tGT:DP:AS\t0:28:28\n"
        motifs = {"SCA7": "CAG", "HOM": "CAG", "FOXL2": "CGC"}
        self.assertEqual({k: v[3]["REPCN"] for k, v in bench.lr_records(straglr, "straglr", motifs).items()},
                         {"SCA7": "12/60", "HOM": "10/12", "FOXL2": "14/14"})  # 0 = ref (30 bp); lone allele = hom
        hemi = straglr.replace("chr3\t138946020", "chrX\t138946020")  # X in XY: the lone allele is the one allele
        self.assertEqual(bench.lr_records(hemi, "straglr", motifs, lambda c: c == "chrX")["FOXL2"][3]["REPCN"], "14")
        self.assertEqual(rep(strkit, "strkit"), {"SCA7": "12/59"})
        self.assertEqual(bench.lr_records(nocall, "longtr", {"SCA7": "CAG"})["SCA7"][3]["REPCN"], ".")
        truth = parse(TRUTH)  # SCA7 truth 38/10
        (row,) = [r for r in bench.compare(truth, bench.lr_records(strkit, "strkit")) if r["locus"] == "SCA7"]
        self.assertEqual((row["eh_repcn"], row["exact"], row["abs_err"]), ("12/59", 0, 23))

    def test_straglr_loci_lists_every_motif(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "straglr.bed").write_text("chr4\t39348424\t39348479\tAAGGG\tRFC1\n")
            (d / "longtr.bed").write_text("chr4\t39348425\t39348479\tAAGGG,AAAAG,ACAGG\tRFC1\n")
            self.assertEqual(bench.straglr_loci(d, d / "p").read_text(),
                             "chr4\t39348424\t39348479\tAAGGG,AAAAG,ACAGG\tRFC1\n")

    def test_trgt(self):
        # TRGT v0.5.0 on the SCA7 23/33 sweep point (hg38, PBSIM3 HiFi), ALT sequences shortened; then a no-call
        trgt = H + ("chr3\t63912686\t.\tCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG\tCAGCAG,CAGCAGCAG\t0\t.\t"
                    "TRID=SCA7_ATXN7;END=63912715;MOTIFS=CAG;STRUC=(CAG)n\tGT:AL:ALLR:SD:MC:MS:AP:AM\t"
                    "1/2:69,99:63-72,95-102:13,14:23,33:0(0-69),0(0-99):1,1:.,.\n"
                    "chr4\t100\t.\tCCTGCCTG\t.\t0\t.\tTRID=DM2;END=107;MOTIFS=CCTG,TG;STRUC=(CCTG)n(TG)n\t"
                    "GT:AL:ALLR:SD:MC:MS:AP:AM\t.:.:.:.:.:.:.:.\n")
        calls = bench.lr_records(trgt, "trgt")
        self.assertEqual(calls["SCA7_ATXN7"][3], {"REPCN": "23/33", "REPCI": "63-72,95-102"})
        self.assertEqual(calls["DM2"][3]["REPCN"], ".")


class Tolerant(unittest.TestCase):
    def test_metrics(self):
        # CIs follow their REPCN allele, not their own sort order (#79)
        self.assertEqual(bench.paired_ci({"REPCN": "20/15", "REPCI": "10-30/14-16"}), "14-16/10-30")
        self.assertEqual(bench.tolerant([15, 20], [15, 20], bench.paired_ci({"REPCN": "15/20", "REPCI": "14-16/10-30"}))
                         ["ci_contains"], 1)
        self.assertIsNone(bench.paired_ci({"REPCN": "15/20"}))
        self.assertEqual(bench.paired_ci({"REPCN": ".", "REPCI": "."}), ".")
        m = bench.tolerant([10, 38], [11, 36], "10-12/30-37")
        self.assertEqual(m, {"within1": 0, "within5pct": 0, "within10pct": 1, "signed_err": -1, "ci_contains": 0})
        m = bench.tolerant([10, 100], [9, 105], "8-10/101-110")  # 5 % of 100 = 5; 1 unit floor for 10
        self.assertEqual((m["within1"], m["within5pct"], m["signed_err"], m["ci_contains"]), (0, 1, 4, 0))
        self.assertEqual(bench.tolerant([10, 100], [10, 100], "10-10/95-104")["ci_contains"], 1)
        self.assertEqual(bench.tolerant([10, 38], None, None),
                         {"within1": 0, "within5pct": 0, "within10pct": 0, "signed_err": "NA", "ci_contains": ""})

    def test_strata_and_rows(self):
        self.assertEqual([bench.stratum(b) for b in (100, 101, 150, 151, 300, 1000, 1001)],
                         ["<=100", "101-150", "101-150", "151-300", "151-300", "301-1000", ">1000"])
        rows = {r["locus"]: r for r in bench.compare(parse(TRUTH), parse(EH))}
        self.assertEqual((rows["SCA7"]["stratum"], rows["SCA7"]["ci_contains"], rows["DM2"]["signed_err"]),
                         ("101-150", 1, 4))
        rows = {r["locus"]: r for r in bench.compare(parse(TRUTH), parse(EH), ci=False)}
        self.assertEqual(rows["SCA7"]["ci_contains"], "")


class Config(unittest.TestCase):
    def run_config(self, d, *extra):
        pack = Path(d) / "pack.json"
        pack.write_text('{"id": "P", "builds": {"hg38": {}}, "ranges": {"bands": [{"min": 4, "max": 9}]},'
                        '"segments": [{"id": "r", "kind": "repeat", "length": {"kind": "uniform", "min": 1, "max": 9}}]}')
        a = bench.argparse.Namespace(pack=str(pack), build="hg38", fasta="x.fa", out=f"{d}/run.toml", out_dir=None,
                                     align="region", coverage=30.0, reads="short", flank=2000, seed=1, threads=4,
                                     reseq_profile=None, snps_per_kb=0.0)
        for kv in extra:
            setattr(a, *kv)
        bench.config(a)
        return (Path(d) / "run.toml").read_text()

    def test_snps_and_reseq(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertNotIn("[emit]", self.run_config(d))
            text = self.run_config(d, ("snps_per_kb", 0.5))
            self.assertTrue(text.endswith('\n[emit]\nsnps = { random_per_kb = 0.5, region = "flanks" }\n'))
            prof = Path(d) / "p.reseq"
            with self.assertRaises(SystemExit):  # no .ipf next to the profile
                prof.write_text("")
                self.run_config(d, ("reads", "short-reseq"), ("reseq_profile", str(prof)))
            Path(f"{prof}.ipf").write_text("")
            text = self.run_config(d, ("reads", "short-reseq"), ("reseq_profile", str(prof)))
            self.assertIn('align    = { reseq2 = "bwa_mem_markdup" }', text)
            toml = (Path(d) / "adapters" / "reseq2.toml").read_text()
            self.assertIn(f'params = {{ stats = "{prof.resolve()}", ipf = "{prof.resolve()}.ipf", read_len = "151" }}', toml)
            adapter = tomllib.loads(toml)  # what tralala validates: read_len_param names a length > 0
            self.assertGreater(int(adapter["params"][adapter["read_len_param"]]), 0)
            self.assertIs(adapter["skip_rounded_zero"], True)
            self.assertTrue((Path(d) / "adapters" / "aligners" / "bwa_mem.toml").is_file())
            text = self.run_config(d, ("reads", "short-wide"))  # shipped adapter: no copy, no profile
            self.assertIn('adapters = ["native_illumina_pcrfree"]', text)
            self.assertTrue((bench.ADAPTERS / "native_illumina_pcrfree.toml").is_file())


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
