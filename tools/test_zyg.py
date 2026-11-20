import unittest

import zyg

GLS = {"ranges": {"bands": [{"label": "normal", "min": 1, "max": 38}, {"label": "uncertain", "min": 39, "max": 99},
                            {"label": "risk", "min": 100, "max": 679}, {"label": "pathogenic", "min": 680, "max": None}],
                  "zygosity_rule": "biallelic", "risk_zygosity_rule": "monoallelic"}}
HD = {"ranges": {"bands": [{"label": "normal", "min": 1, "max": 35}, {"label": "reduced_penetrance", "min": 36, "max": 39},
                           {"label": "pathogenic", "min": 40, "max": None}], "zygosity_rule": "monoallelic"},
      "allele_classes": [{"id": "pure", "bands": [{"label": "normal", "min": 1, "max": 50},
                                                  {"label": "pathogenic", "min": 51, "max": None}]}]}
D = ["default", "default"]


class Expected(unittest.TestCase):
    def test_gls_dominant_risk_under_biallelic_disease(self):
        self.assertEqual(zyg.expected(GLS, [21, 150], D), "at_risk")
        self.assertEqual(zyg.expected(GLS, [21, 99], D), "unaffected")    # uncertain is not risk
        # one pathogenic allele misses the biallelic disease rule but counts toward the monoallelic risk rule, as in the
        # caller's clinical.rs (user decision for GLS): at_risk outranks carrier
        self.assertEqual(zyg.expected(GLS, [21, 700], D), "at_risk")
        self.assertEqual(zyg.expected(GLS, [99, 700], D), "at_risk")
        self.assertEqual(zyg.expected(GLS, [150, 700], D), "at_risk")     # P + R meets the monoallelic risk rule
        self.assertEqual(zyg.expected(GLS, [700, 800], D), "affected")
        no_risk_rule = {"ranges": dict(GLS["ranges"], risk_zygosity_rule=None)}
        del no_risk_rule["ranges"]["risk_zygosity_rule"]
        self.assertEqual(zyg.expected(no_risk_rule, [21, 150], D), "carrier")  # falls back to biallelic: one risk allele carries

    def test_risk_allele_carrier_under_biallelic(self):
        fraxe = {"ranges": {"bands": [{"label": "normal", "min": 0, "max": 39}, {"label": "premutation", "min": 40, "max": 200},
                                      {"label": "pathogenic", "min": 201, "max": None}], "zygosity_rule": "biallelic"}}
        self.assertEqual(zyg.expected(fraxe, [21, 100], D), "carrier")     # lone premutation, female
        self.assertEqual(zyg.expected(fraxe, [100], ["default"]), "at_risk")  # hemizygous male
        self.assertEqual(zyg.expected(fraxe, [100, 150], D), "at_risk")
        unsure = {"ranges": dict(fraxe["ranges"], bands=[{"label": "uncertain", "min": 30, "max": 39}] + fraxe["ranges"]["bands"])}
        self.assertEqual(zyg.expected(unsure, [35, 300], D), "carrier")  # a pathogenic allele carries despite an uncertain one
        self.assertEqual(zyg.expected(unsure, [35, 100], D), "unaffected")  # uncertain + premutation: not carrier

    def test_monoallelic_haploid_and_class_bands(self):
        self.assertEqual(zyg.expected(HD, [20, 37], D), "at_risk")
        self.assertEqual(zyg.expected(HD, [20, 42], D), "affected")
        self.assertEqual(zyg.expected(HD, [20, 42], ["default", "pure"]), "unaffected")  # class bands win
        self.assertEqual(zyg.expected(GLS, [700], ["default"]), "affected")  # haploid: one allele suffices

    def test_motif_gated_and_benign(self):
        gated = {"ranges": {"zygosity_rule": "monoallelic"},
                 "allele_classes": [{"id": "ins", "label": "pathogenic"}, {"id": "ok", "label": "benign"}]}
        self.assertEqual(zyg.expected(gated, [18, 202], ["default", "ins"]), "affected")
        self.assertEqual(zyg.expected(gated, [18, 30], D), "unaffected")
        benign = dict(HD, allele_classes=[{"id": "ok", "label": "benign"}])
        self.assertEqual(zyg.expected(benign, [20, 60], ["default", "ok"]), "unaffected")


class Files(unittest.TestCase):
    def test_records_without_trid_are_skipped(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as t:
            v = Path(t) / "truth.vcf"
            v.write_text("##fileformat=VCFv4.2\n"
                         "chr9\t69037231\t.\tA\tT\t.\tPASS\t.\tGT\t0|1\n"  # flank SNP / flank_deletion record
                         "chr9\t69037286\tFRDA_FXN\tA\t<STR>\t.\tPASS\tTRID=FRDA_FXN\tGT:REPCN\t1|2:9/99\n")
            self.assertEqual(list(zyg.vcf_records(v)), ["FRDA_FXN"])

    def test_single_run_dir_and_failed_caller(self):
        import io, json, sys, tempfile
        from contextlib import redirect_stdout
        from pathlib import Path
        with tempfile.TemporaryDirectory() as t:
            w, run, packs = Path(t) / "w", Path(t) / "w" / "runs" / "hd", Path(t) / "packs"
            run.mkdir(parents=True)
            (packs / "HD").mkdir(parents=True)
            (packs / "HD" / "pack.json").write_text(json.dumps({"id": "HD", **HD}))
            (w / "strata.tsv").write_text(f"sweep_dir\tindex\tstratum\n{run}\t0\tnormal\n")
            (run / "truth.vcf").write_text("chr4\t1\tHD\tA\t<STR>\t.\tPASS\tTRID=HD\tGT:REPCN\t1|2:20/42\n")
            (run / "truth.json").write_text(json.dumps([{"locus": "HD", "copy": c, "class": "default", "fraction": 1.0}
                                                        for c in (1, 2)]))
            argv, sys.argv = sys.argv, ["zyg", str(w), "--packs", str(packs), "--tag", "itX"]
            buf = io.StringIO()
            try:
                with redirect_stdout(buf):
                    zyg.main()  # gate4 layout: the run dir is its own sweep; no calls.vcf at all = failed
            finally:
                sys.argv = argv
            self.assertIn("normal\t1\t0\t0\t0\t1", buf.getvalue())
            out = run / "bench" / "x.itX.tralala_pack"
            out.mkdir(parents=True)
            for word in ("inconclusive", "indeterminate"):  # the caller renamed indeterminate -> inconclusive (50bf84f)
                (out / "calls.vcf").write_text(f"chr4\t1\t.\tA\t<STR>\t.\tPASS\tTRID=HD;STR_ZYG={word}\tGT:REPCN\t0/1:20/42\n")
                argv, sys.argv = sys.argv, ["zyg", str(w), "--packs", str(packs), "--tag", "itX"]
                buf = io.StringIO()
                try:
                    with redirect_stdout(buf):
                        zyg.main()
                finally:
                    sys.argv = argv
                self.assertIn("normal\t1\t0\t1\t0\t0", buf.getvalue(), word)  # abstained, not wrong


if __name__ == "__main__":
    unittest.main()
