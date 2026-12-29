"""Unit tests for tools/gate/triomie.py (sealed Tier-C trio Mendelian concordance gate)."""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

GATE = Path(__file__).resolve().parent / "gate"
TRIOMIE = GATE / "triomie.py"


def vcf_head(sample="SECRET_SAMPLE", tag="v0.9.0-rc1", sex="XY"):
    lines = [
        "##fileformat=VCFv4.2",
        f"##source=tralala-{tag}",
        f"##tralala_sex=<Value={sex},Source=user>",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chrX,length=156040895>",
        "##contig=<ID=chrY,length=57227415>",
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}",
    ]
    return "\n".join(lines) + "\n"


def rec(chrom, pos, trid, cn="10/12", ci="10-10/12-12", flt="PASS", gq="65",
        end=None, flags="", ridge=False, fmt_ridge=False):
    end = pos + 30 if end is None else end
    info = f"TRID={trid};END={end};MOTIFS=CAG"
    if flags:
        info += f";STR_FLAGS={flags}"
    if ridge:
        info += ";BIALLELIC_RIDGE"
    fmt_keys = "GT:REPCN:REPCI:GQ"
    gt = "0" if "/" not in cn and cn != "." else ("./." if cn == "." else "0/1")
    fmt_vals = f"{gt}:{cn}:{ci}:{gq}"
    if fmt_ridge:
        fmt_keys += ":BIALLELIC_RIDGE"
        fmt_vals += ":1"
    return f"{chrom}\t{pos}\t{trid}\tA\t.\t.\t{flt}\t{info}\t{fmt_keys}\t{fmt_vals}\n"


def run_triomie(*args, env_extra=None):
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin")}
    if env_extra:
        env.update(env_extra)
    return subprocess.run(
        [sys.executable, "-W", "error", "-I", str(TRIOMIE), *map(str, args)],
        capture_output=True,
        text=True,
        env=env,
    )


class TrioMieGateTests(unittest.TestCase):
    def setUp(self):
        self.d = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.d)

    def _write_trio(self, prefix, p_recs, m_recs, f_recs, tag="v0.9.0-rc1", sex="XY"):
        p = self.d / f"{prefix}_proband.vcf"
        m = self.d / f"{prefix}_mother.vcf"
        f = self.d / f"{prefix}_father.vcf"
        p.write_text(vcf_head(f"SECRET_PROBAND_{prefix}", tag=tag, sex=sex) + "".join(p_recs))
        m.write_text(vcf_head(f"SECRET_MOTHER_{prefix}", tag=tag, sex="XX") + "".join(m_recs))
        f.write_text(vcf_head(f"SECRET_FATHER_{prefix}", tag=tag, sex="XY") + "".join(f_recs))
        return p, m, f

    def test_seal_refusal_and_tag_sha_validation(self):
        p, m, f = self._write_trio(
            "seal",
            [rec("chr1", 1000, "LOC_SECRET_1", "10/12", "10-10/12-12")],
            [rec("chr1", 1000, "LOC_SECRET_1", "10/15", "10-10/15-15")],
            [rec("chr1", 1000, "LOC_SECRET_1", "12/18", "12-12/18-18")],
        )
        audit = self.d / "holdout_audit.log"

        # Missing unlock -> exit 2, no audit file
        r = run_triomie("--proband", p, "--mother", m, "--father", f,
                        "--tag-sha", "v0.9.0-rc1", "--audit-log", audit)
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertIn("sealed", r.stderr.lower())
        self.assertFalse(audit.exists())

        # Env unlock=0 -> exit 2
        r0 = run_triomie("--proband", p, "--mother", m, "--father", f,
                         "--tag-sha", "v0.9.0-rc1", "--audit-log", audit,
                         env_extra={"UNLOCK_TIER_C_RELEASE_SCORE": "0"})
        self.assertEqual(r0.returncode, 2)

        # Missing or bogus --tag-sha -> exit 2
        for bad in ("", "   ", "bogus", "v99.99.99", "deadbeef", "v0.8.0"):
            rb = run_triomie("--proband", p, "--mother", m, "--father", f,
                             "--unlock-tier-c", "--tag-sha", bad, "--audit-log", audit)
            self.assertEqual(rb.returncode, 2, (bad, rb.stdout, rb.stderr))
            self.assertFalse(audit.exists())

        # Empty ##tralala_sha= must NEVER prefix-match an unverified hex SHA
        pe = self.d / "empty_sha_p.vcf"
        me = self.d / "empty_sha_m.vcf"
        fe = self.d / "empty_sha_f.vcf"
        hdr_es = "##fileformat=VCFv4.2\n##tralala_sha=\n##tralala_sex=<Value=XY,Source=user>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        pe.write_text(hdr_es + rec("chr1", 1000, "L1", "10/12", "10-10/12-12"))
        me.write_text(hdr_es + rec("chr1", 1000, "L1", "10/15", "10-10/15-15"))
        fe.write_text(hdr_es + rec("chr1", 1000, "L1", "12/18", "12-12/18-18"))
        r_es = run_triomie("--proband", pe, "--mother", me, "--father", fe,
                           "--unlock-tier-c", "--tag-sha", "deadbeef", "--audit-log", audit)
        self.assertEqual(r_es.returncode, 2, r_es.stdout + r_es.stderr)

    def test_overlapping_ci_concordance_and_zero_leakage(self):
        p, m, f = self._write_trio(
            "ci",
            [
                rec("chr1", 1000, "LOC_SECRET_EXACT", "10/12", "10-10/12-12", gq="65"),
                # Overlapping CIs (point estimates 11/16 differ from parents 10/15, but CIs [9-12] & [14-17] overlap!)
                rec("chr1", 2000, "LOC_SECRET_OVLP", "11/16", "9-12/14-17", gq="45"),
            ],
            [
                rec("chr1", 1000, "LOC_SECRET_EXACT", "10/15", "10-10/15-15", gq="70"),
                rec("chr1", 2000, "LOC_SECRET_OVLP", "10/20", "8-10/20-20", gq="50"),
            ],
            [
                rec("chr1", 1000, "LOC_SECRET_EXACT", "12/18", "12-12/18-18", gq="62"),
                rec("chr1", 2000, "LOC_SECRET_OVLP", "15/22", "15-15/22-22", gq="42"),
            ],
        )
        audit = self.d / "logs" / "holdout_audit.log"
        r = run_triomie("--proband", p, "--mother", m, "--father", f,
                        "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", audit)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        lines = r.stdout.splitlines()
        self.assertTrue(lines[0].startswith("# triomie.py sha256:"), lines[0])
        self.assertIn(" common:", lines[0])
        self.assertIn("evaluated=2 mie=0 denovo=0 unresolvable=0", r.stdout)
        self.assertEqual(lines[-1], "TRIOMIE PASS")

        # Rule 5 zero-leakage check across stdout, stderr, and audit log
        audit_text = audit.read_text()
        for blob in (r.stdout, r.stderr, audit_text):
            for secret in ("SECRET_PROBAND", "SECRET_MOTHER", "SECRET_FATHER",
                           "LOC_SECRET_EXACT", "LOC_SECRET_OVLP"):
                self.assertNotIn(secret, blob)
        self.assertIn("tag=v0.9.0-rc1", audit_text)
        self.assertIn("TRIOMIE PASS", audit_text)

    def test_lowerbound_and_biallelic_ridge_are_non_mie(self):
        p, m, f = self._write_trio(
            "lb",
            [
                rec("chr1", 1000, "L_OK", "10/12", "10-10/12-12", gq="65"),
                # Disjoint point CIs, but LowerBound FILTER -> unresolvable (non-MIE)
                rec("chr1", 2000, "L_LB_FLT", "10/250", "10-10/220-280", flt="LowerBound", gq="20"),
                # PASS call with LOWER_BOUND_SIZE in STR_FLAGS -> unresolvable (non-MIE)
                rec("chr1", 3000, "L_LB_FLAG", "10/260", "10-10/230-300", flt="PASS", gq="60", flags="LOWER_BOUND_SIZE"),
                # PASS call with INFO BIALLELIC_RIDGE -> unresolvable (non-MIE)
                rec("chr1", 4000, "L_RIDGE_INFO", "180/220", "170-190/210-230", flt="PASS", gq="60", ridge=True),
                # PASS call with FORMAT BIALLELIC_RIDGE (VCFv4.5) -> unresolvable (non-MIE)
                rec("chr1", 5000, "L_RIDGE_FMT", "180/220", "170-190/210-230", flt="PASS", gq="60", fmt_ridge=True),
                # Open CI upper bound -> unresolvable (non-MIE)
                rec("chr1", 6000, "L_OPEN_CI", "10/250", "10-10/200-.", flt="PASS", gq="60"),
                # SumRidge FILTER without BIALLELIC_RIDGE INFO -> unresolvable (non-MIE)
                rec("chr1", 7000, "L_SUMRIDGE", "180/220", "170-190/210-230", flt="SumRidge", gq="60"),
                # Sibling <VNTRMUT> row (no REPCN/REPCI) must be skipped, NOT counted as nocall!
                "chr1\t8000\tMUC1:VNTRMUT\tA\t<VNTRMUT>\t.\tPASS\tVMUT_TRID=MUC1;VMUT_STATUS=not_detected\tGT\t0/0\n",
            ],
            [
                rec("chr1", 1000, "L_OK", "10/15", "10-10/15-15", gq="65"),
                rec("chr1", 2000, "L_LB_FLT", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 3000, "L_LB_FLAG", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 4000, "L_RIDGE_INFO", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 5000, "L_RIDGE_FMT", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 6000, "L_OPEN_CI", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 7000, "L_SUMRIDGE", "10/12", "10-10/12-12", gq="65"),
                "chr1\t8000\tMUC1:VNTRMUT\tA\t<VNTRMUT>\t.\tPASS\tVMUT_TRID=MUC1;VMUT_STATUS=not_detected\tGT\t0/0\n",
            ],
            [
                rec("chr1", 1000, "L_OK", "12/18", "12-12/18-18", gq="65"),
                rec("chr1", 2000, "L_LB_FLT", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 3000, "L_LB_FLAG", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 4000, "L_RIDGE_INFO", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 5000, "L_RIDGE_FMT", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 6000, "L_OPEN_CI", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 7000, "L_SUMRIDGE", "10/12", "10-10/12-12", gq="65"),
                "chr1\t8000\tMUC1:VNTRMUT\tA\t<VNTRMUT>\t.\tPASS\tVMUT_TRID=MUC1;VMUT_STATUS=not_detected\tGT\t0/0\n",
            ],
        )
        r = run_triomie("--proband", p, "--mother", m, "--father", f,
                        "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("evaluated=1 mie=0 denovo=0 unresolvable=6 filtered=0 nocall=0", r.stdout)
        self.assertEqual(r.stdout.splitlines()[-1], "TRIOMIE PASS")

    def test_sex_chromosomes_male_chrx_chry_and_par_diploid(self):
        # Male (XY) proband:
        # - non-PAR chrX (pos 50_000_000): maternal-only (father's chrX ignored even if discordant/filtered!)
        # - non-PAR chrY (pos 10_000_000): paternal-only (mother absent!)
        # - PAR1 chrX (pos 500_000): diploid (requires BOTH mother and father!)
        # - PAR2 chrX (pos 155_800_000): diploid (requires BOTH mother and father!)
        p, m, f = self._write_trio(
            "xy_ok",
            [
                rec("chrX", 50_000_000, "X_NONPAR", "30", "30-30", gq="65"),
                rec("chrY", 10_000_000, "Y_NONPAR", "15", "15-15", gq="65"),
                rec("chrX", 500_000, "X_PAR1", "14/18", "14-14/18-18", gq="65"),
                rec("chrX", 155_800_000, "X_PAR2", "20/25", "20-20/25-25", gq="65"),
            ],
            [
                rec("chrX", 50_000_000, "X_NONPAR", "20/30", "20-20/30-30", gq="65"),
                # Mother has NO chrY record
                rec("chrX", 500_000, "X_PAR1", "14/22", "14-14/22-22", gq="65"),
                rec("chrX", 155_800_000, "X_PAR2", "20/30", "20-20/30-30", gq="65"),
            ],
            [
                rec("chrX", 50_000_000, "X_NONPAR", "99", "99-99", flt="LowGQ", gq="5"),
                rec("chrY", 10_000_000, "Y_NONPAR", "15", "15-15", gq="65"),
                rec("chrX", 500_000, "X_PAR1", "18/26", "18-18/26-26", gq="65"),
                rec("chrX", 155_800_000, "X_PAR2", "25/35", "25-25/35-35", gq="65"),
            ],
            sex="XY",
        )
        r = run_triomie("--proband", p, "--mother", m, "--father", f, "--sex", "XY",
                        "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("evaluated=4 mie=0", r.stdout)
        self.assertIn("class X evaluated=1 mie=0", r.stdout)
        self.assertIn("class Y evaluated=1 mie=0", r.stdout)
        self.assertIn("class PAR evaluated=2 mie=0", r.stdout)
        self.assertEqual(r.stdout.splitlines()[-1], "TRIOMIE PASS")

        # Male discordant cases: chrX maternal mismatch, chrY paternal mismatch, PAR missing paternal allele
        p2, m2, f2 = self._write_trio(
            "xy_bad",
            [
                rec("chrX", 50_000_000, "X_BAD", "40", "40-40", gq="65"),
                rec("chrY", 10_000_000, "Y_BAD", "19", "19-19", gq="65"),
                rec("chrX", 500_000, "PAR_BAD", "14/22", "14-14/22-22", gq="65"),
            ],
            [
                rec("chrX", 50_000_000, "X_BAD", "20/30", "20-20/30-30", gq="65"),
                rec("chrX", 500_000, "PAR_BAD", "14/22", "14-14/22-22", gq="65"),
            ],
            [
                rec("chrX", 50_000_000, "X_BAD", "40", "40-40", gq="65"),  # father has 40, but cannot transmit chrX to son!
                rec("chrY", 10_000_000, "Y_BAD", "15", "15-15", gq="65"),
                rec("chrX", 500_000, "PAR_BAD", "18/26", "18-18/26-26", gq="65"),
            ],
            sex="XY",
        )
        r2 = run_triomie("--proband", p2, "--mother", m2, "--father", f2, "--sex", "XY",
                         "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(r2.returncode, 1, r2.stdout + r2.stderr)
        self.assertIn("evaluated=3 mie=3", r2.stdout)
        self.assertIn("class X evaluated=1 mie=1", r2.stdout)
        self.assertIn("class Y evaluated=1 mie=1", r2.stdout)
        self.assertIn("class PAR evaluated=1 mie=1", r2.stdout)
        self.assertEqual(r2.stdout.splitlines()[-1], "TRIOMIE FAIL")

    def test_female_chrx_diploid_and_chry_skipped(self):
        # Female (XX) proband: chrX is diploid (1 allele from diploid mother + 1 allele from haploid father)
        p, m, f = self._write_trio(
            "xx_ok",
            [
                rec("chrX", 50_000_000, "X_DIP_OK", "20/35", "20-20/35-35", gq="65"),
                rec("chrX", 60_000_000, "X_DIP_MIE", "20/30", "20-20/30-30", gq="65"),
            ],
            [
                rec("chrX", 50_000_000, "X_DIP_OK", "20/30", "20-20/30-30", gq="65"),
                rec("chrX", 60_000_000, "X_DIP_MIE", "20/30", "20-20/30-30", gq="65"),
            ],
            [
                rec("chrX", 50_000_000, "X_DIP_OK", "35", "35-35", gq="65"),
                rec("chrX", 60_000_000, "X_DIP_MIE", "40", "40-40", gq="65"),
                rec("chrY", 10_000_000, "Y_ONLY_FATHER", "15", "15-15", gq="65"),
            ],
            sex="XX",
        )
        r = run_triomie("--proband", p, "--mother", m, "--father", f, "--sex", "XX",
                        "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("evaluated=2 mie=1", r.stdout)
        self.assertIn("class X evaluated=2 mie=1", r.stdout)
        self.assertNotIn("class Y", r.stdout)

    def test_three_platform_denovo_arbitration_and_gq_binning(self):
        # 3 loci:
        # 1. L_OK: Mendelian concordant at GQ=70
        # 2. L_DENOVO: true biological de novo at GQ=80 (proband 25/12, parents 20/20 & 12/12)
        #    confirmed by ALL 3 platforms (primary + peer1 + peer2 with overlapping proband CIs!)
        #    -> must NOT count as MIE and must NOT falsify GQ>=60!
        # 3. L_PLAT_ERR: primary-only error at GQ=25 (peers are concordant 10/12) -> stays MIE in 20-29 bin!
        # 4. L_DIFF_DN: primary sees 25/12, peers see non-overlapping 40/12 -> NOT confirmed -> stays MIE!
        # 5. L_ONE_PEER: primary + peer1 see 25/12, peer2 concordant 20/12 -> only 2/3 platforms -> stays MIE!
        p_main, m_main, f_main = self._write_trio(
            "p1",
            [
                rec("chr1", 1000, "L_OK", "10/12", "10-10/12-12", gq="70"),
                rec("chr1", 2000, "L_DENOVO", "12/25", "12-12/24-26", gq="80"),
            ],
            [
                rec("chr1", 1000, "L_OK", "10/15", "10-10/15-15", gq="70"),
                rec("chr1", 2000, "L_DENOVO", "20/20", "20-20/20-20", gq="80"),
            ],
            [
                rec("chr1", 1000, "L_OK", "12/18", "12-12/18-18", gq="70"),
                rec("chr1", 2000, "L_DENOVO", "12/18", "12-12/18-18", gq="80"),
            ],
        )
        p_hifi, m_hifi, f_hifi = self._write_trio(
            "hifi",
            [
                rec("chr1", 1000, "L_OK", "10/12", "10-10/12-12", gq="75"),
                rec("chr1", 2000, "L_DENOVO", "12/25", "12-12/25-25", gq="85"),
            ],
            [
                rec("chr1", 1000, "L_OK", "10/15", "10-10/15-15", gq="75"),
                rec("chr1", 2000, "L_DENOVO", "20/20", "20-20/20-20", gq="85"),
            ],
            [
                rec("chr1", 1000, "L_OK", "12/18", "12-12/18-18", gq="75"),
                rec("chr1", 2000, "L_DENOVO", "12/18", "12-12/18-18", gq="85"),
            ],
        )
        p_ont, m_ont, f_ont = self._write_trio(
            "ont",
            [
                rec("chr1", 1000, "L_OK", "10/12", "10-10/12-12", gq="65"),
                rec("chr1", 2000, "L_DENOVO", "12/26", "12-12/25-27", gq="70"),
            ],
            [
                rec("chr1", 1000, "L_OK", "10/15", "10-10/15-15", gq="65"),
                rec("chr1", 2000, "L_DENOVO", "20/20", "20-20/20-20", gq="70"),
            ],
            [
                rec("chr1", 1000, "L_OK", "12/18", "12-12/18-18", gq="65"),
                rec("chr1", 2000, "L_DENOVO", "12/18", "12-12/18-18", gq="70"),
            ],
        )
        # Without peer arbitration: L_DENOVO is a discordant MIE in GQ>=60 -> FAIL
        r_no_peer = run_triomie("--proband", p_main, "--mother", m_main, "--father", f_main,
                                "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(r_no_peer.returncode, 1, r_no_peer.stdout + r_no_peer.stderr)
        self.assertIn("evaluated=2 mie=1 denovo=0", r_no_peer.stdout)
        self.assertIn("gq_bin 60+ n=2 mie=1 denovo=0", r_no_peer.stdout)

        # With 3-platform arbitration (primary + HiFi + ONT): L_DENOVO is confirmed de novo -> 0 MIE -> PASS!
        r_3p = run_triomie(
            "--proband", p_main, "--mother", m_main, "--father", f_main,
            "--peer-platform", p_hifi, m_hifi, f_hifi,
            "--peer-platform", p_ont, m_ont, f_ont,
            "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log",
        )
        self.assertEqual(r_3p.returncode, 0, r_3p.stdout + r_3p.stderr)
        self.assertIn("peers=2 evaluated=2 mie=0 denovo=1", r_3p.stdout)
        self.assertIn("gq_bin 60+ n=2 mie=0 denovo=1", r_3p.stdout)
        self.assertEqual(r_3p.stdout.splitlines()[-1], "TRIOMIE PASS")

        # Non-overlapping peer allele or 2/3-only peer discordance MUST remain MIE + GQ binning uses min(P,M,F)
        p_e, m_e, f_e = self._write_trio(
            "pe",
            [
                rec("chr1", 1000, "L_ERR", "10/30", "10-10/30-30", gq="90"),     # father GQ=25 -> bin 20-29
                rec("chr1", 2000, "L_DIFF", "12/25", "12-12/25-25", gq="50"),    # bin 40-59
                rec("chr1", 3000, "L_ONLY2", "12/25", "12-12/25-25", gq="35"),   # bin 30-39
            ],
            [
                rec("chr1", 1000, "L_ERR", "10/15", "10-10/15-15", gq="90"),
                rec("chr1", 2000, "L_DIFF", "20/20", "20-20/20-20", gq="50"),
                rec("chr1", 3000, "L_ONLY2", "20/20", "20-20/20-20", gq="35"),
            ],
            [
                rec("chr1", 1000, "L_ERR", "12/18", "12-12/18-18", gq="25"),
                rec("chr1", 2000, "L_DIFF", "12/18", "12-12/18-18", gq="50"),
                rec("chr1", 3000, "L_ONLY2", "12/18", "12-12/18-18", gq="35"),
            ],
        )
        p_e1, m_e1, f_e1 = self._write_trio(
            "pe1",
            [
                rec("chr1", 1000, "L_ERR", "10/12", "10-10/12-12", gq="80"),
                rec("chr1", 2000, "L_DIFF", "12/40", "12-12/40-40", gq="80"),  # different allele!
                rec("chr1", 3000, "L_ONLY2", "12/25", "12-12/25-25", gq="80"),
            ],
            [
                rec("chr1", 1000, "L_ERR", "10/15", "10-10/15-15", gq="80"),
                rec("chr1", 2000, "L_DIFF", "20/20", "20-20/20-20", gq="80"),
                rec("chr1", 3000, "L_ONLY2", "20/20", "20-20/20-20", gq="80"),
            ],
            [
                rec("chr1", 1000, "L_ERR", "12/18", "12-12/18-18", gq="80"),
                rec("chr1", 2000, "L_DIFF", "12/18", "12-12/18-18", gq="80"),
                rec("chr1", 3000, "L_ONLY2", "12/18", "12-12/18-18", gq="80"),
            ],
        )
        p_e2, m_e2, f_e2 = self._write_trio(
            "pe2",
            [
                rec("chr1", 1000, "L_ERR", "10/12", "10-10/12-12", gq="80"),
                rec("chr1", 2000, "L_DIFF", "12/40", "12-12/40-40", gq="80"),
                rec("chr1", 3000, "L_ONLY2", "12/20", "12-12/20-20", gq="80"),  # concordant!
            ],
            [
                rec("chr1", 1000, "L_ERR", "10/15", "10-10/15-15", gq="80"),
                rec("chr1", 2000, "L_DIFF", "20/20", "20-20/20-20", gq="80"),
                rec("chr1", 3000, "L_ONLY2", "20/20", "20-20/20-20", gq="80"),
            ],
            [
                rec("chr1", 1000, "L_ERR", "12/18", "12-12/18-18", gq="80"),
                rec("chr1", 2000, "L_DIFF", "12/18", "12-12/18-18", gq="80"),
                rec("chr1", 3000, "L_ONLY2", "12/18", "12-12/18-18", gq="80"),
            ],
        )
        r_e = run_triomie(
            "--proband", p_e, "--mother", m_e, "--father", f_e,
            "--peer-platform", p_e1, m_e1, f_e1,
            "--peer-platform", p_e2, m_e2, f_e2,
            "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log",
        )
        self.assertEqual(r_e.returncode, 1, r_e.stdout + r_e.stderr)
        self.assertIn("evaluated=3 mie=3 denovo=0", r_e.stdout)
        self.assertIn("gq_bin 20-29 n=1 mie=1 denovo=0", r_e.stdout)
        self.assertIn("gq_bin 30-39 n=1 mie=1 denovo=0", r_e.stdout)
        self.assertIn("gq_bin 40-59 n=1 mie=1 denovo=0", r_e.stdout)

    def test_zero_evaluated_and_invalid_inputs(self):
        # All filtered / all no-call -> exit 1 (TRIOMIE FAIL), never PASS
        p, m, f = self._write_trio(
            "empty_eval",
            [
                rec("chr1", 1000, "L1", ".", ".", flt="NoReads", gq="."),
                rec("chr1", 2000, "L2", "10/12", "10-10/12-12", flt="LowGQ", gq="5"),
            ],
            [
                rec("chr1", 1000, "L1", ".", ".", flt="NoReads", gq="."),
                rec("chr1", 2000, "L2", "10/15", "10-10/15-15", flt="PASS", gq="65"),
            ],
            [
                rec("chr1", 1000, "L1", ".", ".", flt="NoReads", gq="."),
                rec("chr1", 2000, "L2", "12/18", "12-12/18-18", flt="PASS", gq="65"),
            ],
        )
        r = run_triomie("--proband", p, "--mother", m, "--father", f,
                        "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("evaluated=0", r.stdout)
        self.assertEqual(r.stdout.splitlines()[-1], "TRIOMIE FAIL")

        # Missing VCF -> exit 2
        rm = run_triomie("--proband", self.d / "missing.vcf", "--mother", m, "--father", f,
                         "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(rm.returncode, 2)

        # Header-only (0-record) VCF -> exit 2
        hdr = self.d / "hdr.vcf"
        hdr.write_text(vcf_head("SECRET_HDR", tag="v0.9.0-rc1"))
        rh = run_triomie("--proband", hdr, "--mother", m, "--father", f,
                         "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(rh.returncode, 2)
        self.assertNotIn("SECRET_HDR", rh.stdout + rh.stderr)

        # Invalid --max-mie-rate or --denovo-min-platforms -> exit 2
        for bad_rate in ("0", "-0.01", "1.5"):
            rr = run_triomie("--proband", p, "--mother", m, "--father", f,
                             "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--max-mie-rate", bad_rate,
                             "--audit-log", self.d / "a.log")
            self.assertEqual(rr.returncode, 2)
        rdn = run_triomie("--proband", p, "--mother", m, "--father", f,
                          "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--denovo-min-platforms", "1",
                          "--audit-log", self.d / "a.log")
        self.assertEqual(rdn.returncode, 2)

        # Fallback proband sex header without explicit --sex -> exit 2
        p_fb = self.d / "fb_p.vcf"
        p_fb.write_text(
            "##fileformat=VCFv4.2\n##source=tralala-v0.9.0-rc1\n"
            "##tralala_sex=<Value=XY,Source=fallback>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"
            + rec("chr1", 1000, "L1", "10/12", "10-10/12-12")
        )
        rfb = run_triomie("--proband", p_fb, "--mother", m, "--father", f,
                          "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
        self.assertEqual(rfb.returncode, 2)
        self.assertIn("fallback", rfb.stderr.lower())

        # Missing or unsupported ##tralala_sex= without explicit --sex -> exit 2 (no silent XY fallback!)
        for label, sex_line in (("missing", ""), ("xxy", "##tralala_sex=<Value=XXY,Source=user>\n")):
            p_ns = self.d / f"nosex_{label}.vcf"
            p_ns.write_text(
                "##fileformat=VCFv4.2\n##source=tralala-v0.9.0-rc1\n"
                + sex_line
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"
                + rec("chr1", 1000, "L1", "10/12", "10-10/12-12")
            )
            rns = run_triomie("--proband", p_ns, "--mother", m, "--father", f,
                              "--unlock-tier-c", "--tag-sha", "v0.9.0-rc1", "--audit-log", self.d / "a.log")
            self.assertEqual(rns.returncode, 2, (label, rns.stdout, rns.stderr))
            self.assertIn("--sex", rns.stderr)


if __name__ == "__main__":
    unittest.main()
