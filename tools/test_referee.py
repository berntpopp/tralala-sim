import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parent


def run(tool, *args):
    return subprocess.run([sys.executable, "-I", str(TOOLS / tool), *map(str, args)], capture_output=True, text=True)


def raw(sw, tag, rows, head=("locus", "repcn", "gq", "str_flags", "mc")):
    d = sw / "bench" / f"L0.reseq2.{tag}.tralala_pack"
    d.mkdir(parents=True)
    (d / "calls.tsv").write_text("\t".join(head) + "\n" + "".join("\t".join(r) + "\n" for r in rows))


def sweep(root, name="cfg", loci=("L", "M")):
    sw = root / "runs" / "reseq2" / name / "sweep-0000"
    sw.mkdir(parents=True)
    (sw / "truth.json").write_text(json.dumps([{"locus": x} for x in loci]))
    return sw


class Colid(unittest.TestCase):
    def test_only_named_columns_may_differ(self):
        with tempfile.TemporaryDirectory() as t:
            sw = sweep(Path(t) / "open")
            raw(sw, "A", [("L", "10/11", "40", ".", "9_1,10_1"), ("M", "5/5", "50", ".", ".")])
            raw(sw, "B", [("L", "10/11", "40", ".", "9_1,9_2"), ("M", "5/5", "50", ".", ".")])
            self.assertIn("differing columns (ignoring ['mc']): none", run("colid.py", "A", "B", "mc", Path(t) / "open").stdout)
            self.assertIn("{'mc': 1}", run("colid.py", "A", "B", "none", Path(t) / "open").stdout)

    def test_missing_calls_are_errors_unless_catalogue_skipped(self):
        with tempfile.TemporaryDirectory() as t:
            sw = sweep(Path(t) / "s")
            raw(sw, "A", [("L", "1/1", "1", ".", ".")])
            self.assertIn("one tag only", run("colid.py", "A", "B", "none", Path(t) / "s").stderr)
            sk = sweep(Path(t) / "k", loci=("X",))
            self.assertIn("not catalogue-skipped", run("colid.py", "A", "B", "none", Path(t) / "k").stderr)
            (sk / "catalogs").mkdir()
            (sk / "catalogs" / "skipped.tsv").write_text("id\treason\nX\tpatched_build\n")
            r = run("colid.py", "A", "B", "none", Path(t) / "k")
            self.assertIn("no rows compared", r.stderr)  # every sweep skipped: nothing was checked, so not "identical"
            self.assertIn("no rows compared", run("colid.py", "A", "B", "none", Path(t) / "nowhere").stderr)


class Thinchk(unittest.TestCase):
    def test_capped_flag_only_and_unexpected(self):
        for name in ("open", "heldout"):
            with tempfile.TemporaryDirectory() as t:
                sw = sweep(Path(t) / name, loci=("C", "F", "U", "V", "W", "X", "Y", "S"))
                raw(sw, "A", [("C", "23/24", "40", ".", "."), ("F", "8/9", "10", ".", "."), ("U", "8/12", "40", ".", "."),
                              ("V", "20/21", "40", ".", "."), ("W", "20/21", "40", ".", "."), ("X", "9/10", "40", ".", "."),
                              ("Y", "9/10", "15", "THIN_PM1", "."), ("S", "5/5", "60", ".", ".")])
                raw(sw, "B", [("C", "23/24", "15", "THIN_PM1", "."), ("F", "8/9", "10", "THIN_PM1", "."),
                              ("U", "8/12", "15", "THIN_PM1", "."), ("V", "20/21", "14", "THIN_PM1", "."),
                              ("W", "20/22", "40", ".", "."), ("X", "9/10", "15", "THIN_PM1,LOWDP", "."),
                              ("Y", "9/10", "15", ".", "."), ("S", "5/5", "60", ".", ".")])
                r = run("thinchk.py", "A", "B", Path(t) / name)
                # U not +-1; V below the floor; W the call moved (gq/flags equal); X an extra flag; Y lost THIN_PM1
                self.assertEqual(r.returncode, 1)
                self.assertIn("rows 8 changed 7: capped 1 flag-only 1 unexpected 5", r.stdout)
                self.assertEqual("UNEXPECTED" in r.stdout, name == "open")  # sealed sets: counts only
                self.assertIn("no rows compared", run("thinchk.py", "A", "TYPO", Path(t) / "nowhere").stderr)
                self.assertIn("one tag only", run("thinchk.py", "A", "TYPO", Path(t) / name).stderr)  # a mistyped tag


class Expcard(unittest.TestCase):
    def test_scores_tralala_and_eh_on_expanded_rows(self):
        with tempfile.TemporaryDirectory() as t:
            s = Path(t) / "set"
            pack = Path(t) / "L.json"
            pack.write_text(json.dumps({"id": "L", "units": {"CAA": "CAA", "CAG": "CAG"},  # alphabetical, CAA first
                                        "segments": [{"id": "body", "kind": "repeat", "chain": {"end_states": ["CAG"]}}],
                                        "ranges": {"bands": [{"min": 0, "max": 30, "label": "normal"},
                                                             {"min": 31, "max": None, "label": "pathogenic"}]}}))
            (s / "configs" / "reseq2").mkdir(parents=True)
            (s / "configs" / "reseq2" / "cfg.toml").write_text(f'pack = "{pack}"\n')
            cfg = s / "runs" / "reseq2" / "cfg"
            sw = cfg / "sweep-0000"
            (sw / "bench" / "L0.reseq2.T.tralala_caller").mkdir(parents=True)
            (sw / "bench" / "L0.reseq2.T.tralala_caller" / "calls.vcf").write_text(
                "#h\nchr1\t1\t.\tN\t.\t.\tPASS\tTRID=L;END=2\tGT:REPCN:REPCI\t0/1:10,45:10-10/40-60\n")
            head = "run\tlocus\ttruth_repcn\tal_units\ttruth_al_bp\teh_repcn\texact\twithin10pct\tci_contains\tfilter\n"
            sk = cfg / "sweep-0001"  # a sweep whose catalogue left L out: set apart, not a missed pathogenic
            (sk / "catalogs").mkdir(parents=True)
            (sk / "catalogs" / "skipped.tsv").write_text("id\treason\nL\tpatched_build\n")
            (cfg / "calls.tralala_caller.T.tsv").write_text(head + f"{sw}\tL\t10/50\t10/50\t30/150\t10/45\t0\t1\t.\tPASS\n"
                                                            + f"{sw}\tL\t10/12\t10/12\t30/36\t10/12\t1\t1\t.\tPASS\n"
                                                            + f"{sk}\tL\t10/60\t10/60\t30/180\t.\t0\t0\t.\t.\n")
            (cfg / "calls.expansionhunter.tsv").write_text(head + f"{sw}\tL_cag\t10/50\t10/50\t.\t10/30\t0\t0\t0\t.\n"
                                                            + f"{sw}\tL_ccg\t7/7\t7/7\t.\t7/7\t1\t1\t1\t.\n")
            r = run("expcard.py", "T", s)
            self.assertEqual(r.returncode, 0, r.stderr)
            out = r.stdout.split("## TOTAL")[0]
            # only the 10/50 row is expanded; tralala: band right, w10, CI 40-60 holds 50, PASS but not exact
            self.assertIn("ALL             tralala n    1 band    1 missed   0 false   0 | med|err| 0.10 signed -0.10 w10    1 ci    1", out)
            self.assertIn("PASS right 0 wrong 1", out)
            # EH: matched to its counted sub-locus L_cag (largest truth), 30 is normal -> missed pathogenic
            self.assertIn("ALL             EH      n    1 band    0 missed   1", out)
            self.assertIn("CAG/CTG", out)  # the counted repeat's motif, not the alphabetically first unit (CAA)
            self.assertIn("rows set apart (not scored): catalogue-skipped 1", r.stdout)
            sealed_set = Path(t) / "x_heldout"
            shutil.copytree(s, sealed_set)  # a real copy: sealed() resolves symlinks
            r = run("expcard.py", "T", s, sealed_set)
            total = r.stdout.split("## TOTAL")[1]
            self.assertIn("ALL lines only", total)
            self.assertNotIn("CAG/CTG", total)  # no per-class lines once a sealed set is pooled in


if __name__ == "__main__":
    unittest.main()
