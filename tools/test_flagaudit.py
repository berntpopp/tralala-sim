import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import flagaudit

HEAD = ["run", "locus", "truth_repcn", "al_units", "truth_al_bp", "eh_repcn", "eh_repci", "exact_al_units",
        "stratum", "gq", "filter"]


def tsv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(HEAD) + "\n" + "".join("\t".join(r) + "\n" for r in rows))


def vcf(run, tag, locus, motifs, al, repcn, repci):
    d = Path(run) / "bench" / f"L0.reseq2.{tag}.tralala_caller"
    d.mkdir(parents=True, exist_ok=True)
    (d / "calls.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbench\n"
        f"chr1\t100\t.\tA\t<STR>\t.\tLowerBound\tTRID={locus};END=130;MOTIFS={motifs}\tGT:AL:REPCN:REPCI\t"
        f"0/1:{al}:{repcn}:{repci}\n")


def run(argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        flagaudit.main(argv)
    return out.getvalue()


class FlagAudit(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.set = Path(self.tmp.name) / "s"
        self.cfg = self.set / "runs" / "reseq2" / "c"

    def tearDown(self):
        self.tmp.cleanup()

    def test_lowerbound_reads_the_vcf_not_the_tsv(self):
        # The caller TSV has no REPCI ("."); the lower end must come from the VCF. The point estimate (28) is above truth
        # (27), but the VCF lower end 21 units = 168 - 7 * 6 = 126 bp is below it, so the bound holds.
        r1, r2 = str(self.cfg / "sweep-0000"), str(self.cfg / "sweep-0001")
        tsv(self.cfg / "calls.tralala_caller.NEW.tsv", [
            [r1, "C9", "13/27", "13/27", "78,162", "13/28", ".", "0", "151-300", "5", "LowGQ;LowerBound"],
            [r2, "C9", "13/27", "13/27", "78,162", "13/30", ".", "0", "151-300", "5", "LowerBound"]])
        tsv(self.cfg / "calls.tralala_caller.OLD.tsv", [
            [r1, "C9", "13/27", "13/27", "78,162", "13/28", ".", "0", "151-300", "30", "PASS"],
            [r2, "C9", "13/27", "13/27", "78,162", "13/27", ".", "1", "151-300", "30", "PASS"]])
        vcf(r1, "NEW", "C9", "GGCCCC", "78,168", "13/28", "13-13/21-.")
        vcf(r2, "NEW", "C9", "GGCCCC", "78,180", "13/30", "13-13/29-.")  # lower 174 bp > truth 162 bp
        got = run(["lowerbound", "NEW", "OLD", str(self.set)])
        self.assertIn("TOTAL n=2 LowerBound=2 inside=1 outside=1 no_ci=0 mixed_motif=0 was_PASS=2 was_exact=1", got)
        self.assertIn("outside C9 c 13/27 13/30 truth_bp 162 lower_bp 174", got)

    def one(self, set_dir, truth_bp, motifs="GGCCCC", repci="13-13/29-.", al="78,180"):
        c = set_dir / "runs" / "reseq2" / "c"
        r = str(c / "sweep-0000")
        tsv(c / "calls.tralala_caller.NEW.tsv",
            [[r, "C9", "13/27", "13/27", truth_bp, "13/30", ".", "0", "151-300", "5", "LowerBound"]])
        vcf(r, "NEW", "C9", motifs, al, "13/30", repci)
        return run(["lowerbound", "NEW", "-", str(set_dir)])

    def test_lowerbound_missing_vcf_is_an_error(self):
        tsv(self.cfg / "calls.tralala_caller.NEW.tsv",
            [[str(self.cfg / "sweep-0000"), "C9", "13/27", "13/27", "78,162", "13/28", ".", "0", "s", "5", "LowerBound"]])
        with self.assertRaises(SystemExit) as e:
            run(["lowerbound", "NEW", "-", str(self.set)])
        self.assertIn("want one", str(e.exception.code))

    def test_lowerbound_open_lower_end_is_no_ci_and_mixed_motifs_are_not_judged(self):
        self.assertIn("inside=0 outside=0 no_ci=1 mixed_motif=0", self.one(self.set, "78,162", repci="13-13/.-."))
        self.assertIn("no_ci=0 mixed_motif=1", self.one(Path(self.tmp.name) / "m", "78,162", motifs="CAGG,CA"))

    def test_lowerbound_truth_long_allele_is_the_longest_copy(self):
        # Truth in copy order 162,78 (copy 2 shorter): the long allele is 162 bp, below the 174 bp lower end, so outside;
        # reading copy 2 (78) would also say outside but for the wrong allele, and 200,78 must come out inside.
        self.assertIn("outside=1", self.one(self.set, "162,78"))
        self.assertIn("inside=1 outside=0", self.one(Path(self.tmp.name) / "u", "200,78"))

    def test_lowerbound_sealed_prints_total_only(self):
        got = self.one(Path(self.tmp.name) / "work" / "heldout" / "sr", "78,162")
        self.assertIn("TOTAL n=1 LowerBound=1 inside=0 outside=1", got)
        self.assertNotIn("outside C9", got)
        self.assertNotIn("\tC9\t", got)

    def test_pass_flips_and_floor(self):
        rows = lambda f1, g1, f2, g2: [  # noqa: E731
            [str(self.cfg / "sweep-0000"), "L", "5/9", "5/9", "15,27", "5/9", ".", "1", "s", g1, f1],
            [str(self.cfg / "sweep-0001"), "L", "5/9", "5/9", "15,27", "5/8", ".", "0", "s", g2, f2]]
        tsv(self.cfg / "calls.tralala_caller.A.tsv", rows("PASS", "30", "PASS", "12"))
        tsv(self.cfg / "calls.tralala_caller.B.tsv", rows("PASS", "30", "LowGQ", "9"))
        got = run(["pass", "A", "B", str(self.set)])
        self.assertIn("A        n     2 exact     1 PASS     2 right     1 wrong   1", got)
        self.assertIn("A->B paired 2: right PASS lost 0 gained 0 | wrong PASS removed 1 added 0 | call changed 0", got)
        # A projected floor of 15 removes A's GQ-12 wrong PASS before comparing.
        self.assertIn("A        n     2 exact     1 PASS     1 right     1 wrong   0", run(["pass", "A", "B", str(self.set), "--floor", "15"]))

    def test_missing_arm_is_an_error(self):
        tsv(self.cfg / "calls.tralala_caller.A.tsv", [[str(self.cfg / "sweep-0000"), "L", "5/9", "5/9", "15,27", "5/9", ".",
                                                       "1", "s", "30", "PASS"]])
        with self.assertRaises(SystemExit) as e:
            run(["pass", "A", "TYPO", str(self.set)])
        self.assertIn("calls.tralala_caller.TYPO.tsv", str(e.exception.code))

    def test_sealed_sets_print_counts_only(self):
        for sealed in (Path(self.tmp.name) / "mos_ho", Path(self.tmp.name) / "work" / "heldout" / "lr2"):
            c = sealed / "runs" / "reseq2" / "c"
            for t in ("A", "B"):
                tsv(c / f"calls.tralala_caller.{t}.tsv",
                    [[str(c / "sweep-0000"), "L", "5/9", "5/9", "15,27", "5/8", ".", "0", "s", "20", "PASS"]])
            got = run(["pass", "A", "B", str(sealed)])
            self.assertIn("(sealed: counts only)", got)
            self.assertNotIn("wrong-left", got)


if __name__ == "__main__":
    unittest.main()
