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

    def tearDown(self):
        self.tmp.cleanup()

    def build(self, name, rows, vcf_ci=("5-5/40-.", "5-5/20-25")):
        s = Path(self.tmp.name) / name
        pack = Path(self.tmp.name) / "pack.json"
        pack.write_text(json.dumps({"ranges": {"bands": BANDS}}))
        (s / "configs" / "reseq2").mkdir(parents=True)
        (s / "configs" / "reseq2" / "c.toml").write_text(f'pack = "{pack}"\n')
        c = s / "runs" / "reseq2" / "c"
        c.mkdir(parents=True)
        (s / "strata.tsv").write_text("sweep_dir\tindex\tstratum\n" + "".join(f"{c}\t{i}\tbeyond_2x\n" for i in range(len(rows))))
        lines = []
        for i, (row, ci) in enumerate(zip(rows, vcf_ci)):
            r = c / f"sweep-{i:04d}"
            d = r / "bench" / "L0.reseq2.T.tralala_caller"
            d.mkdir(parents=True)
            (d / "calls.vcf").write_text("#h\nchr1\t1\t.\tA\t<STR>\t.\tPASS\tTRID=L;END=2\tGT:REPCN:REPCI\t" f"0/1:x:{ci}\n")
            lines.append("\t".join([str(r), "L", *row]))
        for t in ("calls.tralala_caller.T.tsv", "calls.expansionhunter.tsv"):
            (c / t).write_text("\t".join(HEAD) + "\n" + "\n".join(lines) + "\n")
        return s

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
