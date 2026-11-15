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
        self.assertEqual(zyg.expected(GLS, [21, 700], D), "carrier")      # one pathogenic, biallelic rule
        self.assertEqual(zyg.expected(GLS, [150, 700], D), "at_risk")     # P + R meets the monoallelic risk rule
        self.assertEqual(zyg.expected(GLS, [700, 800], D), "affected")
        no_risk_rule = {"ranges": dict(GLS["ranges"], risk_zygosity_rule=None)}
        del no_risk_rule["ranges"]["risk_zygosity_rule"]
        self.assertEqual(zyg.expected(no_risk_rule, [21, 150], D), "unaffected")  # falls back to biallelic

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


if __name__ == "__main__":
    unittest.main()
