import io
import json
import random
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace

import score

HEAD = "run\tbam\tlocus\ttruth_repcn\tal_units\teh_repcn\tgq\n"


class ScoreTest(unittest.TestCase):
    def test_genotype_metrics(self):
        g = score.genotype([10, 40], [11, 40])
        self.assertEqual((g["exact"], g["within1"], g["within10pct"], g["diffs"]), (0, 1, 1, [1, 0]))
        self.assertEqual(score.genotype([10], None)["no_call"], 1)

    def test_truth_follows_the_caller(self):
        r = {"run": "r", "bam": "b", "locus": "L", "truth_repcn": "17/26", "al_units": "24/33", "eh_repcn": "24/33"}
        self.assertEqual(score.scored("tralala_caller", r)["exact"], 1)  # interval units: al_units
        self.assertEqual(score.scored("tralala_pack", r)["exact"], 0)    # pack REPCN: truth REPCN

    def test_missing_call_file_is_a_no_call(self):
        with tempfile.TemporaryDirectory() as t:
            w = Path(t)
            sw = w / "runs" / "reseq2" / "hg38-A-XX-30x"
            sw.mkdir(parents=True)
            (w / "strata.tsv").write_text(f"sweep_dir\tindex\tstratum\tpack\tbuild\tarm\n{sw}\t0\tnormal\tA\thg38\treseq2\n"
                                          f"{sw}\t1\tclass:x\tA\thg38\treseq2\n")
            with self.assertRaises(SystemExit):  # a normal sweep without truth.vcf: never a silent _seg
                list(score.short_rows(w, "gangstr"))
            (sw / "sweep-0000").mkdir()
            (sw / "sweep-0000" / "catalogs").mkdir()
            (sw / "sweep-0000" / "catalogs" / "trgt.bed").write_text("c\t9\t20\tID=A;MOTIFS=CAG\n")
            (sw / "sweep-0000" / "catalogs" / "expansionhunter.json").write_text('[{"LocusId": "A", "ReferenceRegion": "c:9-20"}]')
            (sw / "sweep-0000" / "truth.vcf").write_text(
                "#CHROM\n" "c\t10\tA\tA\t.\t.\tPASS\tTRID=A;MOTIFS=CAG\tGT:AL:MC:REPCN\t0|1:30,60:x:10/20\n")
            rows = list(score.short_rows(w, "gangstr"))
            self.assertEqual([k for k, _ in rows], [("gangstr", "sr-reseq2", "wgs", "normal"),
                                                    ("gangstr", "sr-reseq2", "wgs", "normal_cmp"),
                                                    ("gangstr", "sr-reseq2", "wgs", "class")])
            self.assertTrue(all(r["no_call"] for _, r in rows))
            (sw / "calls.gangstr.tsv").write_text(HEAD + f"{sw}/sweep-0000\tb\tA\t10/20\t10/20\t10/20\tNA\n")
            rows = dict(score.short_rows(w, "gangstr"))
            self.assertEqual(rows[("gangstr", "sr-reseq2", "wgs", "normal")]["exact"], 1)
            self.assertEqual(rows[("gangstr", "sr-reseq2", "wgs", "class")]["no_call"], 1)

    def test_long_single_tech_case_scores_only_its_tech(self):
        with tempfile.TemporaryDirectory() as t:
            w = Path(t)
            (w / "cases.tsv").write_text("case\tkind\tpacks\tstratum\n"
                                         "A.ont\twgs\tA\texpanded\nB\twgs\tB\texpanded\n")
            (w / "A.ont" / "out" / "reads").mkdir(parents=True)
            (w / "A.ont" / "out" / "reads" / "L0.native_ont.bam").write_text("")
            (w / "B").mkdir()  # no reads kept: both wgs techs, as before
            keys = [k for k, _ in score.long_rows(w, "longtr")]
            self.assertEqual(keys, [("longtr", "ont", "wgs", "expanded"),
                                    ("longtr", "hifi", "wgs", "expanded"), ("longtr", "ont", "wgs", "expanded")])

    def test_patched_locus_is_na(self):
        self.assertEqual(score.na("DBQD2_XYLT1", "hg38", "normal"), "na")
        self.assertEqual(score.na("DBQD2_XYLT1", "t2t", "normal"), "normal")
        self.assertEqual(score.na("HD_HTT", "hg38", "normal"), "normal")

    def test_single_run_dir_is_its_own_sweep(self):
        with tempfile.TemporaryDirectory() as t:
            w = Path(t)
            run = w / "runs" / "sr" / "hg38-A-XX-30x"
            run.mkdir(parents=True)
            (w / "strata.tsv").write_text(f"sweep_dir\tindex\tstratum\tpack\tbuild\tarm\n{run}\t0\tclean\tA\thg38\tsr\n")
            (run / "calls.tralala_pack.tsv").write_text(HEAD + f"{run}\tb\tA\t10/20\t10/20\t10/20\tNA\n")
            rows = dict(score.short_rows(w, "tralala_pack"))
            self.assertEqual(rows[("tralala_pack", "sr-sr", "wgs", "clean")]["exact"], 1)

    def test_tagged_caller_spec(self):
        self.assertEqual(score.calls_file("/d", "tralala_pack:it0"), Path("/d/calls.tralala_pack.it0.tsv"))
        r = {"run": "r", "bam": "b", "locus": "L", "truth_repcn": "17/26", "al_units": "24/33", "eh_repcn": "17/26"}
        self.assertEqual(score.scored("tralala_pack:it0", r)["exact"], 1)

    def test_diff_lists_changed_calls(self):
        head = "set\tcaller\ttech\tassay\tstratum\tid\ttruth\tcall\texact\tno_call\tgq\tdiffs\n"
        row = "t\tc\tsr-reseq2\twgs\tnormal\t{id}\t10/20\t{call}\t{ex}\t0\t30\t\n"
        with tempfile.TemporaryDirectory() as t:
            a, b = Path(t) / "a", Path(t) / "b"
            a.write_text(head + row.format(id="x", call="10/21", ex=0) + row.format(id="y", call="10/20", ex=1))
            b.write_text(head + row.format(id="x", call="10/20", ex=1) + row.format(id="y", call="10/20", ex=1))
            buf = io.StringIO()
            with redirect_stdout(buf):
                score.diff(SimpleNamespace(old=str(a), new=str(b)))
            out = buf.getvalue().splitlines()
            self.assertEqual(out[0], "# 1 of 2 genotypes changed: 1 now exact, 0 no longer exact")
            self.assertEqual(out[2].split("\t")[3:7], ["x", "10/20", "10/21", "10/20"])

    def test_hist_and_filters(self):
        head = "set\tcaller\ttech\tassay\tstratum\tid\ttruth\tcall\texact\tno_call\tgq\tdiffs\tfilter\n"
        with tempfile.TemporaryDirectory() as t:
            f = Path(t) / "r"
            f.write_text(head + "s\tc\thifi\twgs\tn\ta\t10/20\t11/20\t0\t0\t5\t1,0\tLowGQ\n"
                         + "s\tc\thifi\twgs\tn\tb\t10/20\t10/15\t1\t0\t50\t0,-5\tPASS\n")
            buf = io.StringIO()
            with redirect_stdout(buf):
                score.hist(SimpleNamespace(rows=[str(f)]))
                score.filters(SimpleNamespace(rows=[str(f)]))
            lines = buf.getvalue().splitlines()
            self.assertEqual(lines[1].split("\t")[4:13], ["2", "4", "1", "0", "0", "2", "1", "0", "0"])
            self.assertEqual(lines[1].split("\t")[13], "0.250")
            self.assertIn("s\tc\thifi\twgs\tLowGQ\t1\t1\t1.000", lines)

    def test_cell_and_gates(self):
        rows = [score.genotype([10, 10], [10, 10])] * 9 + [score.genotype([10, 10], [11, 10])]
        c = score.cell([{**r, "gq": "NA"} for r in rows], random.Random(1))
        self.assertEqual((c["n"], c["exact"], c["plus1"], c["minus1"]), (10, "0.900", "0.050", "0.000"))
        lo, hi = (float(x) for x in c["exact_ci"].split("-"))
        self.assertTrue(lo <= 0.9 <= hi)
        with tempfile.TemporaryDirectory() as t:
            f = Path(t) / "s.tsv"
            line = "\t".join(["tuning", "tralala_caller", "sr-reseq2", "wgs", "normal", "10", "0.900", "0.8-1",
                              "1", "1-1", "1", "1-1", "0", "+0.05", "0.05", "0", "NA", "NA", "NA"])
            body = [line, line.replace("normal", "intermediate")]
            f.write_text("\t".join(score.COLS) + "\n" + "".join(x + "\n" for x in body + [b.replace("\tnormal\t", "\tnormal_cmp\t").replace("\tintermediate\t", "\tintermediate_cmp\t") for b in body]))
            buf = io.StringIO()
            with redirect_stdout(buf):
                score.gates(SimpleNamespace(short=str(f), long=None, baseline=None, clean="normal", sealed=True,
                                            tralala="tralala_caller", pack="tralala_pack"))
            self.assertIn("gate 1 short reseq2 normal/intermediate (comparable genotypes) exact >= EH - 0.02 or >= 0.80: PASS\n", buf.getvalue())
            self.assertIn("legacy gate 1 (v0.2.0) short reseq2 normal/intermediate exact >= 0.80: PASS\n", buf.getvalue())
            self.assertIn("N/A", buf.getvalue())
            buf = io.StringIO()
            with redirect_stdout(buf):  # a rung with no short and no long set: N/A, never FAIL
                score.gates(SimpleNamespace(short=None, long=None, baseline=None, clean="normal", sealed=True,
                                            tralala="tralala_caller", pack="tralala_pack"))
            self.assertNotIn("FAIL", buf.getvalue())

    def test_gate1_eh_relative(self):
        """0.79 fails the 0.80 bar but passes against EH 0.80 (>= 0.78); 0.75 fails against EH 0.80; no EH row: 0.80 only."""
        def run(stratum_rows):
            with tempfile.TemporaryDirectory() as t:
                f = Path(t) / "s.tsv"
                f.write_text("\t".join(score.COLS) + "\n" + "".join("\t".join(
                    ["v3", c, "sr-reseq2", "wgs", st + "_cmp", "100", ex, "0.7-0.9", "1", "1-1", "1", "1-1", nc, "+0", "0", "0",
                     "NA", "NA", "NA"]) + "\n" for c, st, ex, nc in (r + ("0",) * (4 - len(r)) for r in stratum_rows)))
                buf = io.StringIO()
                with redirect_stdout(buf):
                    score.gates(SimpleNamespace(short=str(f), long=None, baseline=None, clean="normal", sealed=False,
                                                tralala="tralala_caller:R45", pack="tralala_pack:R45"))
                return {ln.split(":")[0]: ln for ln in buf.getvalue().splitlines() if "gate 1" in ln}
        G1 = "gate 1 short reseq2 normal/intermediate (comparable genotypes) exact >= EH - 0.02 or >= 0.80"
        g = run([("tralala_caller:R45", "normal", "0.790"), ("expansionhunter", "normal", "0.800")])
        self.assertIn(": PASS | normal_cmp 0.790 [0.7-0.9] n=100 EH 0.800", g[G1])
        self.assertIn("N/A", g["legacy gate 1 (v0.2.0) short reseq2 normal/intermediate exact >= 0.80"])  # plain strata absent
        g = run([("tralala_caller:R45", "normal", "0.750"), ("expansionhunter", "normal", "0.800")])
        self.assertIn(": FAIL", g[G1])
        g = run([("tralala_caller:R45", "normal", "0.900"), ("expansionhunter", "normal", "0.800"),
                 ("expansionhunter", "intermediate", "0.800")])  # EH judged intermediate, the caller has no row
        self.assertIn(": FAIL", g[G1])
        self.assertIn("no caller row for v3/intermediate_cmp", g[G1])
        with self.assertRaises(SystemExit):
            run([("tralala_caller:R45", "normal", "0.900"), ("expansionhunter:a", "normal", "0.8"), ("expansionhunter:b", "normal", "0.7")])
        with tempfile.TemporaryDirectory() as t:  # an old --short (plain strata only): FAIL, not a silent N/A
            f = Path(t) / "s.tsv"
            f.write_text("\t".join(score.COLS) + "\n" + "\t".join(["v3", "tralala_caller:R45", "sr-reseq2", "wgs", "normal",
                         "100", "0.900", "0.8-1", "1", "1-1", "1", "1-1", "0", "+0", "0", "0", "NA", "NA", "NA"]) + "\n")
            buf = io.StringIO()
            with redirect_stdout(buf):
                score.gates(SimpleNamespace(short=str(f), long=None, baseline=None, clean="normal", sealed=False,
                                            tralala="tralala_caller:R45", pack="tralala_pack:R45"))
            self.assertIn(": FAIL | no normal_cmp/intermediate_cmp cells", buf.getvalue())
        g = run([("tralala_caller:R45", "normal", "0.790")])
        self.assertIn(": FAIL | normal_cmp 0.790 [0.7-0.9] n=100 EH none (>= 0.80 only)", g[G1])
        g = run([("tralala_caller:R45", "normal", "0.000", "1.000"), ("expansionhunter", "normal", "0.000", "1.000")])
        self.assertIn(": FAIL | no calls (no_call 1.000) in expansionhunter normal_cmp, tralala_caller:R45 normal_cmp", g[G1])
        g = run([("tralala_caller:R45", "normal", "0.900"), ("expansionhunter", "normal", "0.000", "1.000")])
        self.assertIn(": FAIL | no calls", g[G1])  # an empty EH cell would lower the bar to 0

    def test_comparable_genotypes(self):
        """EH's region == the whole interval when truth REPCN equals round(AL / motif length) per allele."""
        hdr = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        rec = "c\t10\tL\tA\t.\t.\tPASS\tTRID=L;END=20;MOTIFS=CAG\tGT:AL:MC:REPCN\t0|1:{al}:x:{cn}\n"
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            (d / "catalogs").mkdir()
            (d / "catalogs" / "trgt.bed").write_text("c\t9\t20\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n")
            eh = lambda rr: (d / "catalogs" / "expansionhunter.json").write_text(json.dumps([{"LocusId": "L", "ReferenceRegion": rr}]))  # noqa: E731
            eh("c:9-20")
            (d / "truth.vcf").write_text(hdr + rec.format(al="57,102", cn="19/34"))
            self.assertTrue(score.comparable(d))
            eh("c:12-20")  # same REPCN, but EH measures a different stretch (CJD_PRNP)
            self.assertFalse(score.comparable(d))
            eh(["c:9-14", "c:15-20"])  # multi-region EH entry
            self.assertFalse(score.comparable(d))
            eh(["c:9-20"])  # a one-region list equal to the interval counts
            self.assertTrue(score.comparable(d))
            (d / "catalogs" / "expansionhunter.json").write_text("[]")  # locus skipped in the catalogues
            self.assertFalse(score.comparable(d))
            eh("c:9-20")
            (d / "truth.vcf").write_text(hdr + rec.format(al="72,111", cn="13/26"))  # HTT-like: uncounted units
            self.assertFalse(score.comparable(d))
            (d / "truth.vcf").write_text(hdr)
            self.assertFalse(score.comparable(d))

    def gate2(self, new, stress=None, base="0.900\t0.880-0.920", sealed=False, bases=("tralala_caller:it0",),
              tralala="tralala_caller"):
        """gate 2 line for baseline rows (exact/exact_ci = base, one per caller in bases) vs new rows (n, exact, ci
        [, within1, within1_ci])."""
        def tsv(path, rows, caller):
            path.write_text("\t".join(score.COLS) + "\n" + "".join("\t".join(
                ["lr2n", c, "hifi", "wgs", "normal", *(*row, "1", "1-1")[:5], "1", "1-1", "0", "+0", "0", "0", "NA",
                 "NA", "NA"]) + "\n" for c in caller for row in rows))
        with tempfile.TemporaryDirectory() as t:
            b, n, s = Path(t) / "b", Path(t) / "n", Path(t) / "s"
            tsv(b, [("126", *base.split("\t"))], bases)
            tsv(n, new, ["tralala_caller"])
            if stress:
                tsv(s, stress, ["tralala_caller"])
            buf = io.StringIO()
            with redirect_stdout(buf):
                score.gates(SimpleNamespace(short=None, long=str(n), baseline=[str(b)], stress=[str(s)] if stress else
                                            None, clean="normal", sealed=sealed, tralala=tralala,
                                            pack="tralala_pack"))
            return next(ln for ln in buf.getvalue().splitlines() if ln.startswith("gate 2"))

    def test_gate2_comparing_nothing_fails(self):
        # the rows' caller is tralala_caller, --tralala names another arm: no cell is compared, which must not PASS
        out = self.gate2([("126", "0.500", "0.450-0.550")], tralala="tralala_caller:it1")
        self.assertIn(": FAIL | no cell of tralala_caller:it1 matches the baseline", out)

    def test_longer_only_caller_is_scored_on_the_longer_allele(self):
        r = {"run": "r", "bam": "b", "locus": "L", "truth_repcn": "17/26", "al_units": "17/26", "eh_repcn": "26"}
        self.assertEqual(score.scored("ehdn", r)["exact"], 1)
        self.assertEqual(score.scored("gangstr", r)["exact"], 0)  # sizes both alleles: one estimate is wrong

    def test_missing_panel_case_misses_every_locus(self):
        with tempfile.TemporaryDirectory() as t:
            w = Path(t)
            (w / "cases.tsv").write_text("case\tkind\tpacks\tstratum\ncas9.normal\tcas9\tA,B,C\tnormal\n")
            (w / "cas9.normal").mkdir()
            rows = [r for _, r in score.long_rows(w, "longtr")]
            self.assertEqual([r["id"] for r in rows], ["cas9.normal|hifi|A", "cas9.normal|hifi|B", "cas9.normal|hifi|C"])
            self.assertTrue(all(r["no_call"] for r in rows))

    def test_call_rows_matching_no_stratum_are_an_error(self):
        with tempfile.TemporaryDirectory() as t:
            w = Path(t)
            sw = w / "runs" / "reseq2" / "hg38-A-XX-30x"
            sw.mkdir(parents=True)
            (w / "strata.tsv").write_text(f"sweep_dir\tindex\tstratum\tpack\tbuild\tarm\n{sw}\t0\tnormal\tA\thg38\treseq2\n")
            (sw / "calls.gangstr.tsv").write_text(HEAD + "/elsewhere/runs/reseq2/hg38-A-XX-30x/sweep-0000\tb\tA\t10/20\t10/20\t10/20\tNA\n")
            with self.assertRaises(SystemExit) as e:
                list(score.short_rows(w, "gangstr"))
            self.assertIn("match no strata.tsv sweep", str(e.exception))

    def test_gate2_counted_drop_fails(self):
        out = self.gate2([("126", "0.850", "0.800-0.890")])
        self.assertIn(": FAIL | worst drop +0.050 (exact hifi/wgs/normal); 0 drop(s)", out)

    def test_gate2_small_n_drop_is_excused(self):
        self.assertIn(": PASS | no counted drop; 1 drop(s) > 0.02 excused (n < 20 or baseline inside the new CI), "
                      "worst +0.050 (exact hifi/wgs/normal)", self.gate2([("19", "0.850", "0.800-0.890")]))

    def test_gate2_drop_inside_ci_is_excused(self):
        self.assertIn(": PASS | no counted drop; 1 drop(s)", self.gate2([("126", "0.850", "0.780-0.910")]))

    def test_gate2_stress_drop_never_fails(self):
        out = self.gate2([("126", "0.900", "0.860-0.940")], stress=[("126", "0.700", "0.600-0.800")])
        self.assertIn(": PASS | no counted drop; 0 drop(s)", out)
        self.assertIn("stress: 1 cells would fail (report only)", out)

    def test_gate2_two_baseline_tags_exit(self):
        with self.assertRaises(SystemExit):
            self.gate2([("126", "0.900", "0.860-0.940")], bases=("tralala_caller:it0", "tralala_caller:it1"))

    def test_gate2_sealed_within1_drop(self):
        out = self.gate2([("126", "0.900", "0.860-0.940", "0.900", "0.850-0.950")], sealed=True,
                         stress=[("126", "0.700", "0.600-0.800")])
        self.assertEqual(out, f"gate {score.GATE2}: FAIL")


if __name__ == "__main__":
    unittest.main()
