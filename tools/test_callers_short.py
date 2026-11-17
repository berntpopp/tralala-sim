"""Unit tests for tools/callers_short.py (catalogue conversions and caller parsers), no tools needed.

    python3 -I -m unittest discover -s tools
"""
import json
import tempfile
import unittest
from pathlib import Path

import bench
import callers_short as cs

LOCI = [("chr3", 63912685, 63912715, "CAG", "SCA7"), ("chr20", 4699370, 4699493, "CCTCATGGTGGTGGCTGGGGGCAG", "PRNP")]
H = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbench\n"


class Catalogues(unittest.TestCase):
    def test_conventions(self):
        with tempfile.TemporaryDirectory() as d:
            Path(d, "straglr.bed").write_text("chr3\t63912685\t63912715\tCAG\tSCA7\tSCA7\n")
            self.assertEqual(cs.loci(d), [LOCI[0]])
        self.assertEqual(cs.gangstr_bed(LOCI).splitlines()[0], "chr3\t63912686\t63912715\t3\tCAG")
        self.assertEqual(cs.hipstr_bed(LOCI), "chr3\t63912686\t63912715\t3\t10.0\tSCA7\n")  # period 24 left out
        self.assertEqual(cs.scattr_tsv(LOCI).splitlines()[:2],
                         ["id\tcontig\tstart\tend\tmotif", "SCA7\tchr3\t63912685\t63912715\tCAG"])

    def test_motifs(self):
        self.assertEqual(cs.canon("AGC"), cs.canon("CTG"))
        self.assertTrue(cs.same_motif("AGC", "CAG") and cs.same_motif("CCG", "CGGCGG"))
        self.assertFalse(cs.same_motif("AAG", "CAG"))


class Parsers(unittest.TestCase):
    # Record lines from the diverse set, hg38 SCA7 (ReSeq2 30x), sequences shortened.
    def test_gangstr(self):
        vcf = H + ("chr3\t63912686\t.\tcag\tcag,cag\t.\t.\tEND=63912715;RU=cag;PERIOD=3;REF=10\t"
                   "GT:DP:Q:REPCN:REPCI:RC\t1/2:48:0.31:33,15:21-33,15-15:9,16,0,23\n"
                   "chr9\t1\t.\tA\tA\t.\t.\tEND=5\tGT:REPCN\t0/0:5,5\n")  # not in the catalogue
        self.assertEqual(cs.parse_gangstr(vcf, LOCI), {"SCA7": ("chr3", "63912686", {}, {"REPCN": "15/33", "REPCI": "15-15/21-33"})})

    def test_hipstr(self):
        vcf = H + ("chr3\t63912686\tSCA7\tCAG\tCAG\t.\t.\tSTART=63912686;END=63912715;PERIOD=3\tGT:GB:Q\t1|1:15|15:1.00\n"
                   "chr3\t63912686\tSCA7b\tCAG\t.\t.\t.\tSTART=63912686;END=63912715;PERIOD=3\tGT:GB\t.:.\n")
        calls = cs.parse_hipstr(vcf, LOCI + [("chr3", 63912685, 63912715, "CAG", "SCA7b")])
        self.assertEqual((calls["SCA7"][3]["REPCN"], calls["SCA7b"][3]["REPCN"]), ("15/15", "."))

    def test_discovery(self):
        strling = ("#chrom\tleft\tright\trepeatunit\tallele1_est\tallele2_est\tanchored_reads\n"
                   "chr3\t63912716\t63912716\tAGC\t0.00\t137.79\t28\n"
                   "chr3\t63912716\t63912716\tAAC\t0.00\t300.0\t28\n"  # other motif: not joined
                   "chr1\t5\t5\tAGC\t0.00\tnan\t3\n")
        calls = cs.join_discovery(cs.parse_strling(strling), LOCI)
        self.assertEqual(calls, {"SCA7": ("chr3", "63912716", {}, {"REPCN": "0/138", "REPCI": "."})})
        # EHdn: 25 anchored IRRs, 151 bp reads at 30x: (151 + 25 * 151 / 15) / 3 = 134 units (EHdn wrote 693812058)
        ehdn = ("contig\tstart\tend\tmotif\tnum_anc_irrs\tnorm_num_anc_irrs\thet_str_size\n"
                "chr3\t63912315\t63913356\tAGC\t25\t206765168.05\t693812058\n")
        self.assertEqual(cs.join_discovery(cs.parse_ehdn(ehdn, 30.0, 151), LOCI)["SCA7"][3]["REPCN"], "134")

    def test_scattr_and_advntr(self):
        js = json.dumps({"SCA7": {"reference_region": "chr3:63912685-63912715", "repeat_unit": "CAG",
                                  "genotype": "10/106", "genotype_conf_int": "10-10/104-109"}})
        self.assertEqual(cs.parse_scattr(js)["SCA7"], ("chr3", "63912685", {}, {"REPCN": "10/106", "REPCI": "10-10/104-109"}))
        self.assertEqual(cs.parse_advntr("1\n5/6\n2\nNone\n", {"1": "PRNP", "2": "X"}),
                         {"PRNP": (".", ".", {}, {"REPCN": "5/6", "REPCI": "."}), "X": (".", ".", {}, {"REPCN": ".", "REPCI": "."})})


class Stats(unittest.TestCase):
    def test_scattr_stats(self):
        s = cs.scattr_stats([30] * 9880 + [29] * 100 + [90] * 20, [400] * 50 + [380, 420] * 25, 151)
        self.assertEqual(s["read_length"], 151)
        self.assertAlmostEqual(sum(s["depth_distr"]), 1.0)
        self.assertEqual(len(s["depth_distr"]), 31)  # 0.99 of the mass reached at 30: the 90x tail is cut
        self.assertGreater(min(s["depth_distr"]), 0)  # one pseudocount per bin: no zero (infinite-cost) depth
        self.assertAlmostEqual(s["depth_mean"], 29.9, delta=0.1)
        # "nearest" borders repeat the last bin (420) past the end, as ScatTR does: the mean shifts up a little
        self.assertAlmostEqual(s["insert_size_mean"], 400, delta=6)
        self.assertGreater(s["insert_size_sd"], 6)  # smoothed with sigma 6
        self.assertEqual(cs.smooth([0, 0, 1, 0, 0], 1e-3), [0, 0, 1, 0, 0])


class Table(unittest.TestCase):
    def test_strata_join_and_detection(self):
        with tempfile.TemporaryDirectory() as d:
            sweep = Path(d) / "runs" / "reseq2" / "hg38-SCA7-XX-30x"
            sweep.mkdir(parents=True)
            Path(d, "strata.tsv").write_text(
                "sweep_dir\tindex\tstratum\tpack\tbuild\tarm\tsex\tcoverage\tlengths\tnormal_max\n"
                f"{sweep}\t0\tnormal\tSCA7\thg38\treseq2\tXX\t30\t15/27\t27\n"
                f"{sweep}\t1\tbeyond_2x\tSCA7\thg38\treseq2\tXX\t30\t15/100\t27\n")
            rows = [dict(zip(bench.COLS, [""] * len(bench.COLS)), run=str(sweep / f"sweep-{i:04d}"), truth_repcn=t,
                         al_units=t, eh_repcn=c, eh_repci=".", stratum=b)
                    for i, t, c, b in [(0, "15/27", ".", "<=100"), (1, "15/100", "0/77", "301-1000")]]
            (sweep / "calls.strling.tsv").write_text("\t".join(bench.COLS) + "\n" + "".join(
                "\t".join(r[k] for k in bench.COLS) + "\n" for r in rows))
            out = [ln.split("\t") for ln in cs.table(d, ["strling"]).splitlines()]
        hdr = out[0]
        got = {r[hdr.index("stratum")]: dict(zip(hdr, r)) for r in out[1:]}
        self.assertEqual((got["normal"]["detected_normal"], got["normal"]["no_call"]), ("0/1", "1"))
        # discovery callers are sized on the longer allele: 77 vs 100
        self.assertEqual((got["beyond_2x"]["detected_expanded"], got["beyond_2x"]["mean_signed_err"]), ("1/1", "-23.0"))
        self.assertEqual((got["normal"]["allele_bp"], got["beyond_2x"]["allele_bp"]), ("<=100", "301-1000"))


class Diverse(unittest.TestCase):
    def test_strata(self):
        import diverse
        pack = {"id": "P", "chrom_class": "autosome", "units": {"CAG": "CAG"},
                "ranges": {"bands": [{"label": "normal", "min": 4, "max": 27}, {"label": "intermediate", "min": 28, "max": 33},
                                     {"label": "pathogenic", "min": 37, "max": None}], "zygosity_rule": "biallelic"},
                "segments": [{"id": "b", "kind": "repeat", "chain": {"start": {"CAG": 1.0}},
                              "length": {"kind": "uniform", "min": 4, "max": 30}}],
                "allele_classes": [{"id": "pure"}]}
        got = {label: [h.get("lengths", {}).get("b", h.get("class")) for h in haps] for label, haps in diverse.strata(pack)}
        self.assertEqual(got, {"normal": [15, 27], "intermediate": [15, 28], "exp_in_read": [15, 37],
                               "beyond_2x": [15, 100], "beyond_5x": [15, 250], "very_long": [15, 500],
                               "hom_expanded": [100, 100], "class:pure": [15, "pure"]})
        pack["chrom_class"] = "X"
        self.assertEqual([s[0] for s in diverse.strata(pack, "XY")], ["normal", "exp_in_read", "beyond_2x"])
        self.assertEqual(diverse.toml_value([{"copy": 2, "lengths": {"b": 9}, "class": "x-y"}]),
                         '[{ copy = 2, lengths = { b = 9 }, class = "x-y" }]')

    def test_flank_snps(self):
        import diverse
        import tomllib
        kw = dict(seed=1, out="o", build="hg38", fasta="f.fa", sex="XX", pack="p.json", coverage=30.0,
                  library='adapters = ["reseq2"]', points="  [],\n")
        v3 = diverse.RUN.format(emit=diverse.emit_block(0), **kw)
        self.assertNotIn("[emit]", v3)
        self.assertIn('adapters = ["reseq2"]\n\n[sweep]', v3)  # 0 keeps the v3 config text
        cfg = tomllib.loads(diverse.RUN.format(emit=diverse.emit_block(diverse.SNPS_PER_KB), **kw))
        self.assertEqual(cfg["emit"]["snps"], {"random_per_kb": 1.5, "region": "flanks"})
        self.assertEqual(cfg["library"][0]["coverage"], 30.0)  # [emit] does not swallow the library table


if __name__ == "__main__":
    unittest.main()
