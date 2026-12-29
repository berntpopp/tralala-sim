"""Unit tests for tools/gate/realexp.py (sealed Tier-C real short-read expansion holdout gate)."""
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

GATE = Path(__file__).resolve().parent / "gate"
REALEXP = GATE / "realexp.py"
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"


def run_realexp(*args, env_extra=None):
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin")}
    if env_extra:
        env.update(env_extra)
    return subprocess.run(
        [sys.executable, "-W", "error", "-I", str(REALEXP), *map(str, args)],
        capture_output=True,
        text=True,
        env=env,
    )


def vcf_rec(trid, flt="PASS", zyg="unaffected", band="normal,normal", gt="0/1", cn="17/19", ci="17-17/19-19", flags=""):
    info = f"TRID={trid};END=3090;MOTIFS=CAG;STR_BAND={band};STR_ZYG={zyg}"
    if flags:
        info += f";STR_FLAGS={flags}"
    return f"chr1\t3000\t{trid}\tA\t.\t.\t{flt}\t{info}\tGT:REPCN:REPCI\t{gt}:{cn}:{ci}\n"


def write_truth(path, rows, cols=("sample", "locus", "truth_status", "truth_min", "truth_max", "vcf")):
    lines = ["\t".join(cols)]
    for row in rows:
        lines.append("\t".join(str(row.get(c, "")) for c in cols))
    path.write_text("\n".join(lines) + "\n")


class RealExpGateTests(unittest.TestCase):
    def setUp(self):
        self.d = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.d)

    def _make_passing_cohort(self):
        v1 = self.d / "s1.vcf"
        v1.write_text(
            HEAD
            + vcf_rec("LOCUS_SECRET_HTT", flt="PASS", zyg="affected", band="normal,pathogenic",
                      cn="17/47", ci="17-17/41-52")
            + vcf_rec("LOCUS_SECRET_NEG", flt="PASS", zyg="unaffected", band="normal,normal",
                      cn="18/20", ci="18-18/20-20")
        )
        v2 = self.d / "s2.vcf"
        v2.write_text(
            HEAD
            + vcf_rec("LOCUS_SECRET_FMR1", flt="LowGQ;LowerBound;WideCI", zyg="affected",
                      band="normal,pathogenic", cn="30/160", ci="30-30/120-.")
            + vcf_rec("LOCUS_SECRET_FXN", flt="LowerBound", zyg="affected",
                      band="normal,pathogenic", cn="9/260", ci="9-9/210-350")
            + vcf_rec("LOCUS_SECRET_PRE", flt="PASS", zyg="at_risk",
                      band="normal,premutation", cn="30/80", ci="30-30/75-85")
        )
        truth = self.d / "truth.tsv"
        cols = ("sample", "locus", "truth_status", "truth_min", "truth_max", "vcf", "eh_status", "trgt_status")
        write_truth(
            truth,
            [
                {"sample": "SAMPLE_SECRET_01", "locus": "LOCUS_SECRET_HTT", "truth_status": "affected",
                 "truth_min": "40", "truth_max": "55", "vcf": v1, "eh_status": "affected", "trgt_status": "affected"},
                {"sample": "SAMPLE_SECRET_01", "locus": "LOCUS_SECRET_NEG", "truth_status": "unaffected",
                 "truth_min": "15", "truth_max": "22", "vcf": v1, "eh_status": "unaffected", "trgt_status": "unaffected"},
                {"sample": "SAMPLE_SECRET_02", "locus": "LOCUS_SECRET_FMR1", "truth_status": "affected",
                 "truth_min": ">200", "truth_max": ".", "vcf": v2, "eh_status": "unaffected", "trgt_status": "affected"},
                {"sample": "SAMPLE_SECRET_02", "locus": "LOCUS_SECRET_FXN", "truth_status": "affected",
                 "truth_min": ">200", "truth_max": ".", "vcf": v2, "eh_status": "affected", "trgt_status": "."},
                {"sample": "SAMPLE_SECRET_02", "locus": "LOCUS_SECRET_PRE", "truth_status": "premutation",
                 "truth_min": "55", "truth_max": "199", "vcf": v2, "eh_status": "premutation", "trgt_status": "premutation"},
            ],
            cols=cols,
        )
        return truth

    def test_seal_refusal_and_missing_tag(self):
        truth = self._make_passing_cohort()
        audit = self.d / "audit.log"
        r = run_realexp(truth, "--tag-sha", "v0.8.0-rc1", "--audit-log", audit)
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertIn("sealed", r.stderr.lower())
        self.assertFalse(audit.exists())

        r_zero = run_realexp(truth, "--tag-sha", "v0.8.0-rc1", "--audit-log", audit,
                             env_extra={"UNLOCK_TIER_C_RELEASE_SCORE": "0"})
        self.assertEqual(r_zero.returncode, 2, r_zero.stdout + r_zero.stderr)

        r_notag = run_realexp(truth, "--unlock-tier-c", "--audit-log", audit)
        self.assertEqual(r_notag.returncode, 2, r_notag.stdout + r_notag.stderr)

        r_blank = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "   ", "--audit-log", audit)
        self.assertEqual(r_blank.returncode, 2, r_blank.stdout + r_blank.stderr)

    def test_pass_in_band_censored_compare_privacy_and_audit(self):
        truth = self._make_passing_cohort()
        audit = self.d / "nested" / "logs" / "holdout_audit.log"
        r = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "v0.8.0-rc1", "--audit-log", audit)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        lines = r.stdout.splitlines()
        self.assertTrue(lines[0].startswith("# realexp.py sha256:"), lines[0])
        self.assertIn(" common:", lines[0])
        self.assertIn("rows=5 nocall=0 wrong_pass=0", r.stdout)
        self.assertIn("status 5/5 1.0000 CI95", r.stdout)
        self.assertIn("sensitivity 4/4", r.stdout)
        self.assertIn("specificity 1/1", r.stdout)
        self.assertIn("bounds 5/5", r.stdout)
        self.assertIn("lowerbound total=2 consistent=2 overshoot=0", r.stdout)
        self.assertIn("compare_eh 4/5", r.stdout)
        self.assertIn("compare_trgt 4/4", r.stdout)
        self.assertEqual(lines[-1], "REALEXP PASS")

        # Privacy seal: zero sample IDs or locus IDs leaked anywhere.
        audit_text = audit.read_text()
        for blob in (r.stdout, r.stderr, audit_text):
            for secret in ("SAMPLE_SECRET_01", "SAMPLE_SECRET_02", "LOCUS_SECRET_HTT",
                           "LOCUS_SECRET_FMR1", "LOCUS_SECRET_FXN", "LOCUS_SECRET_NEG", "LOCUS_SECRET_PRE"):
                self.assertNotIn(secret, blob)
        self.assertIn("tag=v0.8.0-rc1", audit_text)
        self.assertIn("REALEXP PASS", audit_text)

        # Unlock via environment variable appends a second audit line.
        r_env = run_realexp(truth, "--tag-sha", "abc1234", "--audit-log", audit,
                            env_extra={"UNLOCK_TIER_C_RELEASE_SCORE": "1"})
        self.assertEqual(r_env.returncode, 0, r_env.stdout + r_env.stderr)
        self.assertEqual(len(audit.read_text().splitlines()), 2)

    def test_wrong_status_pass_fails_with_exit_1(self):
        v = self.d / "bad.vcf"
        v.write_text(
            HEAD
            + vcf_rec("L_CARRIER", flt="PASS", zyg="unaffected", band="normal,normal", cn="17/19", ci="17-17/19-19")
            + vcf_rec("L_CTRL", flt="LowGQ", zyg="affected", band="normal,pathogenic", cn="17/60", ci="17-17/50-70")
        )
        truth = self.d / "truth.tsv"
        write_truth(truth, [
            {"sample": "S1", "locus": "L_CARRIER", "truth_status": "affected", "truth_min": "40", "truth_max": "55", "vcf": v},
            {"sample": "S1", "locus": "L_CTRL", "truth_status": "unaffected", "truth_min": "15", "truth_max": "22", "vcf": v},
        ])
        audit = self.d / "audit.log"
        r = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "cand123", "--audit-log", audit)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("wrong_pass=1", r.stdout)
        self.assertIn("REALEXP FAIL", r.stdout)
        self.assertIn("REALEXP FAIL", audit.read_text())

        # Non-PASS wrong status alone does not trigger the wrong-status PASS hard gate.
        v.write_text(
            HEAD
            + vcf_rec("L_CARRIER", flt="LowGQ", zyg="unaffected", band="normal,normal", cn="17/19", ci="17-17/19-19")
        )
        write_truth(truth, [
            {"sample": "S1", "locus": "L_CARRIER", "truth_status": "affected", "truth_min": "40", "truth_max": "55", "vcf": v},
        ])
        r2 = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "cand123", "--audit-log", audit)
        self.assertEqual(r2.returncode, 0, r2.stdout + r2.stderr)
        self.assertIn("wrong_pass=0", r2.stdout)
        self.assertIn("status 0/1", r2.stdout)
        self.assertIn("REALEXP PASS", r2.stdout)

    def test_censored_out_of_bounds_and_lowerbound_overshoot(self):
        v = self.d / "lb.vcf"
        v.write_text(
            HEAD
            + vcf_rec("L_CENS", flt="LowGQ", zyg="unaffected", band="normal,normal", cn="20/30", ci="20-20/28-32")
            + vcf_rec("L_OVER", flt="LowerBound", zyg="affected", band="normal,pathogenic", cn="17/95", ci="17-17/80-120")
            + vcf_rec("L_FLAG_OK", flt="LowGQ", zyg="affected", band="normal,pathogenic", cn="10/250",
                      ci="10-10/210-.", flags="LOWER_BOUND_SIZE")
            + vcf_rec("L_FLAG_OVER", flt="LowGQ", zyg="affected", band="normal,pathogenic", cn="10/90",
                      ci="10-10/75-120", flags="LOWER_BOUND_SIZE")
        )
        truth = self.d / "truth.tsv"
        write_truth(truth, [
            {"sample": "S1", "locus": "L_CENS", "truth_status": "affected", "truth_min": ">200", "truth_max": ".", "vcf": v},
            {"sample": "S1", "locus": "L_OVER", "truth_status": "affected", "truth_min": "40", "truth_max": "55", "vcf": v},
            {"sample": "S1", "locus": "L_FLAG_OK", "truth_status": "affected", "truth_min": ">200", "truth_max": ".", "vcf": v},
            {"sample": "S1", "locus": "L_FLAG_OVER", "truth_status": "affected", "truth_min": "40", "truth_max": "55", "vcf": v},
        ])
        r = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "cand123", "--audit-log", self.d / "audit.log")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("bounds 1/4", r.stdout)
        self.assertIn("lowerbound total=3 consistent=1 overshoot=2", r.stdout)

    def test_motif_switched_worst_severity_band(self):
        # CANVAS_RFC1: shorter pathogenic AAGGG allele listed before longer benign AAAGG allele
        v = self.d / "rfc1.vcf"
        v.write_text(
            HEAD
            + vcf_rec("CANVAS_RFC1", flt="PASS", zyg="carrier", band="pathogenic,normal",
                      cn="400/600", ci="350-450/550-650")
        )
        truth = self.d / "truth.tsv"
        write_truth(truth, [
            {"sample": "S1", "locus": "CANVAS_RFC1", "truth_status": "pathogenic", "truth_min": ">300",
             "truth_max": ".", "vcf": v},
        ])
        r = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "cand123", "--audit-log", self.d / "audit.log")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("status 1/1 1.0000", r.stdout)
        self.assertIn("wrong_pass=0", r.stdout)
        self.assertIn("REALEXP PASS", r.stdout)

    def test_nocall_in_vcf_and_pass_nocall_fails(self):
        v = self.d / "nc.vcf"
        v.write_text(
            HEAD
            + vcf_rec("L_DOT", flt="NoReads", zyg=".", band=".", gt="./.", cn=".", ci=".")
            + vcf_rec("L_NA", flt="NotAssessable", zyg=".", band=".", gt="./.", cn=".", ci=".")
        )
        truth = self.d / "truth.tsv"
        write_truth(truth, [
            {"sample": "S1", "locus": "L_DOT", "truth_status": "affected", "truth_min": "40", "truth_max": "55", "vcf": v},
            {"sample": "S1", "locus": "L_NA", "truth_status": "unaffected", "truth_min": "15", "truth_max": "22", "vcf": v},
        ])
        r = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "cand123", "--audit-log", self.d / "audit.log")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("rows=2 nocall=2 wrong_pass=0", r.stdout)
        self.assertIn("status 0/2", r.stdout)
        self.assertIn("bounds 0/2", r.stdout)

        # A PASS no-call must trigger FAIL (exit 1).
        v.write_text(HEAD + vcf_rec("L_DOT", flt="PASS", zyg=".", band=".", gt="./.", cn=".", ci="."))
        write_truth(truth, [
            {"sample": "S1", "locus": "L_DOT", "truth_status": "affected", "truth_min": "40", "truth_max": "55", "vcf": v},
        ])
        r_pass_nc = run_realexp(truth, "--unlock-tier-c", "--tag-sha", "cand123", "--audit-log", self.d / "audit.log")
        self.assertEqual(r_pass_nc.returncode, 1, r_pass_nc.stdout + r_pass_nc.stderr)
        self.assertIn("wrong_pass=1", r_pass_nc.stdout)

    def test_missing_or_invalid_inputs_exit_2(self):
        audit = self.d / "audit.log"
        # Missing truth file
        r = run_realexp(self.d / "nope.tsv", "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit)
        self.assertEqual(r.returncode, 2)

        # Empty (0-row) truth file
        empty = self.d / "empty.tsv"
        write_truth(empty, [])
        self.assertEqual(
            run_realexp(empty, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit).returncode, 2
        )

        # Missing required column
        bad_cols = self.d / "bad_cols.tsv"
        bad_cols.write_text("sample\tlocus\nS1\tL1\n")
        self.assertEqual(
            run_realexp(bad_cols, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit).returncode, 2
        )

        # Missing VCF
        miss_vcf = self.d / "miss_vcf.tsv"
        write_truth(miss_vcf, [
            {"sample": "S1", "locus": "L1", "truth_status": "affected", "truth_min": "40", "truth_max": "55",
             "vcf": self.d / "missing.vcf"},
        ])
        r_mv = run_realexp(miss_vcf, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit)
        self.assertEqual(r_mv.returncode, 2)
        self.assertIn("missing or empty", r_mv.stderr)

        # Headerless / empty VCF
        bad_vcf = self.d / "bad.vcf"
        bad_vcf.write_text("not a vcf\n")
        write_truth(miss_vcf, [
            {"sample": "S1", "locus": "L1", "truth_status": "affected", "truth_min": "40", "truth_max": "55",
             "vcf": bad_vcf},
        ])
        self.assertEqual(
            run_realexp(miss_vcf, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit).returncode, 2
        )

        # Header-only (0-record) VCF -> fail closed (exit 2)
        hdr_only = self.d / "hdr_only.vcf"
        hdr_only.write_text(HEAD)
        write_truth(miss_vcf, [
            {"sample": "S1", "locus": "SECRET_MISSING_LOC", "truth_status": "affected", "truth_min": "40",
             "truth_max": "55", "vcf": hdr_only},
        ])
        r_hdr = run_realexp(miss_vcf, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit)
        self.assertEqual(r_hdr.returncode, 2, r_hdr.stdout + r_hdr.stderr)
        self.assertNotIn("SECRET_MISSING_LOC", r_hdr.stdout + r_hdr.stderr)

        # Truth locus absent from non-empty VCF (wrong catalog / dropped locus) -> exit 2, no locus leak
        ok_vcf = self.d / "ok.vcf"
        ok_vcf.write_text(HEAD + vcf_rec("L1"))
        write_truth(miss_vcf, [
            {"sample": "SECRET_SAMPLE", "locus": "SECRET_DROPPED_LOC", "truth_status": "unaffected",
             "truth_min": "15", "truth_max": "22", "vcf": ok_vcf},
        ])
        r_drop = run_realexp(miss_vcf, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit)
        self.assertEqual(r_drop.returncode, 2, r_drop.stdout + r_drop.stderr)
        self.assertNotIn("SECRET_DROPPED_LOC", r_drop.stdout + r_drop.stderr)
        self.assertNotIn("SECRET_SAMPLE", r_drop.stdout + r_drop.stderr)

        # Inverted numeric bounds (min > max) -> exit 2
        inv = self.d / "inv.tsv"
        write_truth(inv, [
            {"sample": "S1", "locus": "L1", "truth_status": "unaffected", "truth_min": "50", "truth_max": "10",
             "vcf": ok_vcf},
        ])
        self.assertEqual(
            run_realexp(inv, "--unlock-tier-c", "--tag-sha", "v0.8", "--audit-log", audit).returncode, 2
        )

    def test_wilson95_math(self):
        spec = importlib.util.spec_from_file_location("realexp", REALEXP)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        self.assertEqual(mod.wilson95(0, 0), (0.0, 1.0))
        lo, hi = mod.wilson95(10, 10)
        self.assertAlmostEqual(lo, 0.722467, places=4)
        self.assertAlmostEqual(hi, 1.0, places=6)
        lo, hi = mod.wilson95(0, 10)
        self.assertAlmostEqual(lo, 0.0, places=6)
        self.assertAlmostEqual(hi, 0.277533, places=4)
        lo, hi = mod.wilson95(50, 100)
        self.assertAlmostEqual(lo, 0.403832, places=4)
        self.assertAlmostEqual(hi, 0.596168, places=4)
        self.assertAlmostEqual(lo + hi, 1.0, places=6)


if __name__ == "__main__":
    unittest.main()
