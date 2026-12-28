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


def zsweep(cell, cfg, loc, repcn, zyg, haps, idx=0, arm="reseq2", tag="T", adapter="L0.reseq2"):
    """A pack-mode sweep: truth.vcf REPCN, truth.json (copy, class, fraction) and a calls.vcf with STR_ZYG (None: no
    STR_ZYG, "nofile": no calls.vcf)."""
    sw = cell / "runs" / arm / cfg / f"sweep-{idx:04d}"
    sw.mkdir(parents=True)
    (sw / "truth.vcf").write_text("#h\nchr1\t5\t.\tA\tT\t.\tPASS\t.\tGT\t0|1\n"  # flank SNP: no TRID
                                  f"chr1\t1\t{loc}\tA\t<STR>\t.\tPASS\tTRID={loc}\tGT:REPCN\t1|2:{repcn}\n")
    (sw / "truth.json").write_text(json.dumps([{"locus": loc, "copy": c, "class": k, "fraction": f} for c, k, f in haps]))
    if zyg == "empty":  # a calls.vcf without this locus's record
        d = sw / "bench" / f"{adapter}.{tag}.tralala_pack"
        d.mkdir(parents=True)
        (d / "calls.vcf").write_text("#h\n")
    elif zyg != "nofile":
        d = sw / "bench" / f"{adapter}.{tag}.tralala_pack"
        d.mkdir(parents=True)
        z = "" if zyg is None else f";STR_ZYG={zyg}"
        (d / "calls.vcf").write_text(f"#h\nchr1\t1\t.\tA\t<STR>\t.\tLowQ\tTRID={loc}{z}\tGT:REPCN\t0/1:{repcn}\n")


def zpacks(root):
    for loc in ("L", "M", "N"):
        (root / loc).mkdir(parents=True)
        (root / loc / "pack.json").write_text(json.dumps({
            "id": loc, "ranges": {"zygosity_rule": "monoallelic", "bands": [{"min": 0, "max": 30, "label": "normal"},
                                                                          {"min": 31, "max": None, "label": "pathogenic"}]},
            "allele_classes": [{"id": "ins", "label": "pathogenic"}]}))
    return root


D2 = [(1, "default", 1.0), (2, "default", 1.0)]


class Exscore(unittest.TestCase):
    def test_controls_split_and_missed_expansion(self):
        with tempfile.TemporaryDirectory() as t:
            packs = zpacks(Path(t) / "packs")
            for name in ("ex", "ex_ho"):
                cell = Path(t) / name
                for i, z in enumerate(("unaffected", "affected", "inconclusive", None, "nofile")):
                    zsweep(cell, "c", "L", "10/12", z, D2, i)
                zsweep(cell, "e", "L", "10/50", "unaffected", D2)  # expanded, called unaffected
                zsweep(cell, "m", "M", "10/60", "affected", D2)  # a locus with an expansion only
                zsweep(cell, "n", "N", "10/12", "empty", D2)  # no record: no_call
                zsweep(cell, "n", "N", "10/12", "indeterminate", D2, 1)  # pre-50bf84f word for inconclusive
                r = run("exscore.py", cell, "T", "--packs", packs)
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assertIn("(missing calls: 1)", r.stdout)
                self.assertIn("L\t4\t75.0\twrong 25.0% inconclusive 25.0% no_call 25.0%", r.stdout)
                self.assertIn("M\t0\t0.0\t", r.stdout)  # 0 controls, not 1
                self.assertIn("N\t2\t100.0\twrong 0.0% inconclusive 50.0% no_call 50.0%", r.stdout)
                if name == "ex":
                    self.assertIn("expanded 10/50 truth affected call unaffected LowQ MISSED", r.stdout)
                    self.assertIn("expanded 10/60 truth affected call affected LowQ FLAGGED", r.stdout)
                else:  # sealed: counts only
                    self.assertNotIn("10/50", r.stdout)
                    self.assertIn("expanded 1 FLAGGED 0 NOCALL 0 MISSED 1", r.stdout)
            self.assertIn("no sweeps", run("exscore.py", Path(t) / "ex", "T", "--packs", packs, "--arm", "ont").stderr)
            self.assertIn("no pack", run("exscore.py", Path(t) / "ex", "T", "--packs", Path(t)).stderr)

    def test_non_reseq2_arm(self):
        with tempfile.TemporaryDirectory() as t:
            packs = zpacks(Path(t) / "packs")
            cell = Path(t) / "ex_hifi"
            zsweep(cell, "c", "L", "10/12", "unaffected", D2, arm="hifi", adapter="L0.native_hifi")
            zsweep(cell, "e", "L", "10/50", "affected", D2, arm="hifi", adapter="L0.native_hifi")
            r = run("exscore.py", cell, "T", "--packs", packs, "--arm", "hifi")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("(missing calls: 0)", r.stdout)
            self.assertIn("L\t1\t0.0\t", r.stdout)
            self.assertIn("FLAGGED", r.stdout)


class Famescore(unittest.TestCase):
    def test_fn_fp_rare_and_low_coverage_tolerance(self):
        with tempfile.TemporaryDirectory() as t:
            packs = zpacks(Path(t) / "packs")
            carrier = [(1, "default", 1.0), (2, "ins", 1.0)]
            for name in ("fame", "fame_ho"):
                cell = Path(t) / name
                zsweep(cell, "fn-30x-0", "L", "10/50", "unaffected", carrier)  # FN
                zsweep(cell, "fp-30x-0", "L", "10/12", "affected", D2)  # normal called affected: FP
                zsweep(cell, "rare-30x-0", "L", "10/12", "affected",  # pathogenic class only at 3 %
                       [(1, "default", 1.0), (2, "default", 0.97), (2, "ins", 0.03)])
                zsweep(cell, "lo-10x-0", "L", "10/50", "inconclusive", carrier)  # tolerated at 10x
                zsweep(cell, "hi-30x-0", "L", "10/50", "inconclusive", carrier)  # not at 30x
                zsweep(cell, "ok-30x-0", "L", "10/50", "affected", carrier)
                zsweep(cell, "empty-30x-0", "L", "10/50", "empty", carrier)  # no record: no_call, an abstain at 30x
                zsweep(cell, "hap-30x-0", "L", "50", "unaffected", [(1, "ins", 1.0)])  # haploid carrier: FN
                zsweep(cell, "split-10x-0", "L", "10/50", "indeterminate",  # split copy; old abstain word: tol
                       [(1, "default", 1.0), (2, "default", 0.4), (2, "ins", 0.6)])
                zsweep(cell, "gone-30x-0", "L", "10/50", "nofile", carrier)
            r = run("famescore.py", "T", "--packs", packs, Path(t) / "fame", Path(t) / "fame_ho")
            self.assertEqual(r.returncode, 0, r.stderr)
            for cell in ("fame", "fame_ho"):
                for kind, res, n in (("carrier", "FN", 2), ("normal", "FP", 1), ("rare", "FP", 1),
                                     ("carrier", "tol", 2), ("carrier", "abstain", 2), ("carrier", "ok", 1)):
                    self.assertIn(f"{cell}\treseq2\tL\t{kind}\t{res}\t{n}", r.stdout)
            self.assertIn("# T: missing 2 FN 4 FP 4 abstain 4 ok 2 tol 4", r.stdout)
            self.assertIn("FN fame/reseq2 fn-30x-0/sweep-0000 L truth 10/50 want affected got unaffected", r.stdout)
            self.assertIn("FP fame/reseq2 rare-30x-0/sweep-0000", r.stdout)
            self.assertNotIn("empty-30x-0", r.stdout)  # abstain is not listed
            self.assertIn("FN fame/reseq2 hap-30x-0/sweep-0000 L truth 50 want affected got unaffected", r.stdout)
            self.assertNotIn("fame_ho/", r.stdout)  # sealed: counts only
            self.assertIn("no pack", run("famescore.py", "T", "--packs", Path(t), Path(t) / "fame").stderr)

    def test_hifi_and_ont_arms(self):
        with tempfile.TemporaryDirectory() as t:
            packs = zpacks(Path(t) / "packs")
            carrier = [(1, "default", 1.0), (2, "ins", 1.0)]
            cell = Path(t) / "fame_long"
            zsweep(cell, "ok-30x-0", "L", "10/50", "affected", carrier, arm="hifi", adapter="L0.native_hifi")
            zsweep(cell, "ok-30x-0", "L", "10/50", "affected", carrier, arm="ont", adapter="L0.native_ont")
            r = run("famescore.py", "T", "--packs", packs, cell)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("fame_long\thifi\tL\tcarrier\tok\t1", r.stdout)
            self.assertIn("fame_long\tont\tL\tcarrier\tok\t1", r.stdout)
            self.assertIn("# T: missing 0 ok 2", r.stdout)


if __name__ == "__main__":
    unittest.main()
