import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

import status

HEAD = ["run", "locus", "truth_repcn", "al_units", "eh_repcn", "within10pct", "ci_contains"]
BANDS = [{"label": "normal", "min": 0, "max": 30}, {"label": "pathogenic", "min": 31, "max": None}]


def run(argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        status.main(argv)
    return out.getvalue()


class Status(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        status.BANDS.clear()
        status.BENIGN.clear()

    def tearDown(self):
        self.tmp.cleanup()

    def build(self, name, rows, vcf_ci=("5-5/40-.", "5-5/20-25"), stratum="beyond_2x", classes=()):
        s = Path(self.tmp.name) / name
        pack = Path(self.tmp.name) / "pack.json"
        pack.write_text(json.dumps({"ranges": {"bands": BANDS}, "allele_classes": list(classes)}))
        (s / "configs" / "reseq2").mkdir(parents=True)
        (s / "configs" / "reseq2" / "c.toml").write_text(f'pack = "{pack}"\n')
        c = s / "runs" / "reseq2" / "c"
        c.mkdir(parents=True)
        (s / "strata.tsv").write_text("sweep_dir\tindex\tstratum\n" + "".join(f"{c}\t{i}\t{stratum}\n" for i in range(len(rows))))
        lines = []
        for i, (row, ci) in enumerate(zip(rows, vcf_ci)):
            r = c / f"sweep-{i:04d}"
            d = r / "bench" / "L0.reseq2.T.tralala_caller"
            d.mkdir(parents=True)
            (d / "calls.vcf").write_text("#h\nchr1\t1\t.\tA\t<STR>\t.\tPASS\tTRID=L;END=2\tGT:REPCN:REPCI\t" f"0/1:x:{ci}\n")
            lines.append("\t".join([str(r), "L", *row]))
        for t in ("calls.tralala_caller.T.tsv", "calls.tralala_pack.T.tsv", "calls.expansionhunter.tsv"):
            (c / t).write_text("\t".join(HEAD) + "\n" + "\n".join(lines) + "\n")
        return s

    def test_locus_skipped_by_the_run_catalogue_is_reported_apart(self):
        s = self.build("s", [["5/40", "6/42", "6/44", "1", "0"], ["5/20", "5/20", "5/35", "0", "0"]])
        (s / "runs" / "reseq2" / "c" / "sweep-0001" / "catalogs").mkdir()
        (s / "runs" / "reseq2" / "c" / "sweep-0001" / "catalogs" / "skipped.tsv").write_text("L\tpatched_build\n")
        got = run([str(s), "tralala_caller:T"])
        self.assertIn("pathogenic:1/1 | missed_path 0/1 false_path 0/0 (rows not in the run catalogue: 1, loci L)", got)
        self.assertNotIn("not in the run catalogue", run([str(s), "tralala_pack:T"]))  # pack mode is still scored

    def test_benign_class_is_judged_by_label(self):
        # An interrupted benign class: truth 5/40 counts into the pathogenic band, but its label is benign. Row 1 calls
        # 5/35 (pathogenic band): wrong, and a false pathogenic. Row 2 calls 5/20 (normal band): right.
        s = self.build("s", [["5/40", "5/40", "5/35", "0", "0"], ["5/40", "5/40", "5/20", "0", "0"]],
                       stratum="class:ib", classes=[{"id": "ib", "label": "benign"}])
        got = run([str(s), "tralala_caller:T"])  # catalogue mode cannot see classes: the rows are reported apart
        self.assertIn("tralala_caller:T            | missed_path 0/0 false_path 0/0 (benign-class rows not scored for "
                      "tralala_caller: 2)", got)
        got = run([str(s), "tralala_pack:T"])  # pack mode detects classes: judged by label
        self.assertIn("tralala_pack:T             benign:1/2 | missed_path 0/0 false_path 1/2", got)

    def test_bands_offset_and_vcf_ci(self):
        # Row 1: truth 5/40 pathogenic, caller al_units 6/42 (offset +1/+2), call 6/44 -> pack 5/42, band correct; the VCF
        # interval 40-open holds truth al 42. Row 2: truth 5/20 normal, call 5/35 -> pathogenic (a false pathogenic); the VCF
        # interval 20-25 holds truth al 20. EH reads ci_contains from its TSV ("0" twice).
        s = self.build("s", [["5/40", "6/42", "6/44", "1", "0"], ["5/20", "5/20", "5/35", "0", "0"]])
        got = run([str(s), "tralala_caller:T", "expansionhunter:-"])
        self.assertIn("tralala_caller:T           normal:0/1 pathogenic:1/1 | missed_path 0/1 false_path 1/1", got)
        self.assertIn("expanded: beyond_2x w10 1/2 ci 2/2", got.splitlines()[1])
        self.assertIn("expanded: beyond_2x w10 1/2 ci 0/2", got.splitlines()[3])

    def test_open_lower_end_and_no_call_do_not_contain(self):
        s = self.build("s", [["5/40", "5/40", "5/40", "1", "1"], ["5/40", "5/40", ".", "0", "0"]], ("5-5/.-.", "5-5/38-42"))
        got = run([str(s), "tralala_caller:T"])
        self.assertIn("ci 0/2", got)  # "." lower end -> no interval; a no-call row never contains
        self.assertIn("missed_path 1/2", got)  # the no-call row's truth is pathogenic

    def test_allele_count_mismatch_is_no_call_and_hom_repci(self):
        # Row 1: a single-value call 44 on a two-allele truth is a no call (not shifted by the short allele's offset).
        # Row 2: a haploid row (truth 40, al 42, call 42) with REPCI "38-42" (no "/") contains truth.
        s = self.build("s", [["5/40", "6/42", "44", "0", "0"], ["40", "42", "42", "1", "1"]], ("5-5/40-.", "38-42"))
        got = run([str(s), "tralala_caller:T"])
        self.assertIn("pathogenic:1/2 | missed_path 1/2", got)
        self.assertIn("ci 1/2", got)

    def test_missing_vcf_record_and_unknown_run_are_errors(self):
        s = self.build("s", [["5/40", "5/40", "5/40", "1", "1"]], ("5-5/38-42",))
        v = next((s / "runs").glob("*/*/sweep-0000/bench/*/calls.vcf"))
        v.write_text(v.read_text().replace("TRID=L;", "TRID=OTHER;"))
        with self.assertRaises(SystemExit) as e:
            run([str(s), "tralala_caller:T"])
        self.assertIn("want one L record", str(e.exception.code))
        (s / "strata.tsv").write_text("sweep_dir\tindex\tstratum\n")
        with self.assertRaises(SystemExit) as e:
            run([str(s), "expansionhunter:-"])
        self.assertIn("not in", str(e.exception.code))

    def arm(self, s, tag, rows, ci):
        """Add a tralala_caller arm TAG to set s: rows (truth, al, call, within10) per existing sweep, VCF REPCI ci."""
        c = s / "runs" / "reseq2" / "c"
        lines = []
        for i, (row, x) in enumerate(zip(rows, ci, strict=True)):
            r = c / f"sweep-{i:04d}"
            d = r / "bench" / f"L0.reseq2.{tag}.tralala_caller"
            d.mkdir(parents=True)
            (d / "calls.vcf").write_text(f"#h\nchr1\t1\t.\tA\t<STR>\t.\tPASS\tTRID=L;END=2\tGT:REPCN:REPCI\t0/1:x:{x}\n")
            lines.append("\t".join([str(r), "L", *row, "0"]))
        (c / f"calls.tralala_caller.{tag}.tsv").write_text("\t".join(HEAD) + "\n" + "\n".join(lines) + "\n")

    def test_gate5_drop_counted_excused_and_sealed(self):
        # 30 expanded rows (truth 5/40 pathogenic). Baseline T: all within 10 % -> ok 30/30. N: 20 rows fall to a normal
        # band call 5/20 with no CI -> ok 10/30, a counted drop (n >= 20, baseline 1.0 outside the new CI) -> FAIL.
        good, bad = ["5/40", "5/40", "5/40", "1"], ["5/40", "5/40", "5/20", "0"]
        for name in ("s", "mos_ho"):
            s = self.build(name, [good + ["0"]] * 30, ["5-5/40-40"] * 30)
            self.arm(s, "N", [bad] * 20 + [good] * 10, ["5-5/20-20"] * 30)
            got = run(["--gate", str(s), "tralala_caller:T", "tralala_caller:N"])
            self.assertTrue(got.startswith("gate 5 expanded"), got)
            if name == "s":
                self.assertIn(": FAIL | new 10/30 vs baseline 30/30; 1 strata compared; worst counted drop +0.667 (beyond_2x n=30", got)
            else:
                self.assertTrue(got.rstrip().endswith(": FAIL"), got)  # sealed: verdict only
        self.assertIn(": PASS | new 30/30 vs baseline 30/30; 1 strata compared; no drop > 0.02",
                      run(["--gate", str(Path(self.tmp.name) / "s"), "tralala_caller:T", "tralala_caller:T"]))

    def test_gate5_small_stratum_is_excused(self):
        good, bad = ["5/40", "5/40", "5/40", "1"], ["5/40", "5/40", "5/20", "0"]
        s = self.build("s", [good + ["0"]] * 10, ["5-5/40-40"] * 10)
        self.arm(s, "N", [bad] * 10, ["5-5/20-20"] * 10)
        got = run(["--gate", str(s), "tralala_caller:T", "tralala_caller:N"])
        self.assertIn(": PASS | new 0/10 vs baseline 10/10; 1 strata compared; worst excused drop +1.000 (beyond_2x n=10", got)

    def test_gate5_small_drop_passes_and_empty_new_run_fails(self):
        good, bad = ["5/40", "5/40", "5/40", "1"], ["5/40", "5/40", "5/20", "0"]
        s = self.build("s", [good + ["0"]] * 100, ["5-5/40-40"] * 100)
        self.arm(s, "N", [bad] + [good] * 99, ["5-5/20-20"] + ["5-5/40-40"] * 99)  # drop 0.01 <= 0.02
        self.assertIn(": PASS | new 99/100 vs baseline 100/100; 1 strata compared; no drop > 0.02",
                      run(["--gate", str(s), "tralala_caller:T", "tralala_caller:N"]))
        c = s / "runs" / "reseq2" / "c"
        (c / "calls.tralala_caller.E.tsv").write_text("\t".join(HEAD) + "\n")  # a crashed run: header only
        self.assertIn(": FAIL | no expanded stratum matches the baseline",
                      run(["--gate", str(s), "tralala_caller:T", "tralala_caller:E"]))

    def test_ci_contains_rescues_a_call_outside_10_pct(self):
        # truth 5/40, call 5/48 (20 % off, within10 "0") but REPCI 35-50 holds truth al 40 and the band is right: ok.
        s = self.build("s", [["5/40", "5/40", "5/48", "0", "0"]], ("5-5/35-50",))
        self.assertIn("w10 0/1 ci 1/1 ok 1/1", run([str(s), "tralala_caller:T"]))

    def test_band_wrong_but_within10_is_not_ok(self):
        # truth 5/31 (pathogenic, min 31), call 5/30 (normal): within 10 % and CI holds truth, but the band is wrong.
        s = self.build("s", [["5/31", "5/31", "5/30", "1", "1"]], ("5-5/29-32",))
        self.assertIn("ok 0/1", run([str(s), "tralala_caller:T"]))

    def test_sealed_prints_pooled_only(self):
        s = self.build("mos_ho", [["5/40", "6/42", "6/44", "1", "0"], ["5/20", "5/20", "5/35", "0", "0"]])
        got = run([str(s), "tralala_caller:T"])
        self.assertEqual(len(got.splitlines()), 1)
        self.assertIn("pooled status 1/2 = 0.500 | missed_path 0/1 false_path 1/1 | expanded within10 1/2 ci 2/2", got)

    def test_missing_vcf_and_typo_tag_are_errors(self):
        s = self.build("s", [["5/40", "5/40", "5/40", "1", "1"]], ("5-5/38-42",))
        with self.assertRaises(SystemExit) as e:
            run([str(s), "tralala_caller:TYPO"])
        self.assertIn("calls.tralala_caller.TYPO.tsv", str(e.exception.code))
        for v in (s / "runs").glob("*/*/sweep-0000/bench/*/calls.vcf"):
            v.unlink()
        with self.assertRaises(SystemExit) as e:
            run([str(s), "tralala_caller:T"])
        self.assertIn("want one", str(e.exception.code))


if __name__ == "__main__":
    unittest.main()
