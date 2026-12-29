"""tools/gate paired gates on tiny synthetic cells: a PASS, a FAIL, a no-call record and a missing calls file each."""
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

GATE = Path(__file__).resolve().parent / "gate"


def run(tool, *args):
    return subprocess.run([sys.executable, "-I", str(GATE / tool), *map(str, args)], capture_output=True, text=True)


HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbench\n"


def v2cell(root, wrong=0, nocall=False):
    """onehet66-style cell: arm ont15, 12 het cases (10/11 units), base right; cand calls the first `wrong` hom."""
    exp = ["config\tsweep\tcase\tlocus\tperiod\tcopy1\tcopy2"]
    cfg = "hg38-L1-XX-15x-o66ont15-ohont151"
    for i in range(12):
        exp.append(f"{cfg}\t{i}\thet10\tL1\t2\t10\t11")
        for tag, cn in (("B", "10/11"), ("C", "10/10" if i < wrong else "10/11")):
            d = root / "runs" / "ont15" / cfg / f"sweep-{i:04d}" / "bench" / f"L0.native_ont.{tag}.tralala_pack"
            d.mkdir(parents=True)
            fm = "GT\t0/1" if nocall and tag == "C" and i == 0 else f"GT:REPCN\t0/1:{cn}"
            (d / "calls.vcf").write_text(HEAD + f"chr1\t100\tL1\tA\t.\t.\tPASS\t.\t{fm}\n")
    (root / "expect.tsv").write_text("\n".join(exp) + "\n")


def ldcell(root, wrong=0, drop=False):
    """ld250-style cell: 12 p2 loci of 20 bp, one HET config (+1 unit on copy 1); cand calls the first `wrong` loci hom."""
    root.mkdir(parents=True)
    loci = [f"chr1_{1000 * k}_u10" for k in range(1, 13)]
    (root / "tags.tsv").write_text("locus\tchrom\tstart0\tend\tperiod\n" + "".join(
        f"{lid}\tchr1\t{1000 * k}\t{1000 * k + 20}\t2\n" for k, lid in enumerate(loci, 1)))
    cfg = "hg38-ld250HET-XX-15x-o66ont15-ohont151"
    (root / "expect.tsv").write_text("config\tsweep\tcase\tlocus\tperiod\tdelta1\tdelta2\n" + "".join(
        f"{cfg}\t0\thet\t{lid}\t2\t1\t0\n" for lid in loci))
    for tag in ("B", "C"):
        recs = "".join(f"chr1\t{1000 * k}\t{lid}\tA\t.\t.\tPASS\t.\tGT:AL\t0/1:{'20,20' if tag == 'C' and k <= wrong else '20,22'}\n"
                       for k, lid in enumerate(loci, 1) if not (drop and tag == "C" and k == 12))
        d = root / "runs" / "ont15" / cfg / "bench" / f"L0.cat.{tag}.tralala_pack"
        d.mkdir(parents=True)
        (d / "calls.vcf").write_text(HEAD + recs)


def packcell(root, b_repcn="10/11", b_gq="30", drop_b=False):
    """Two pack-mode sweeps; tag A calls L1 10/11 GQ 30 PASS, tag B as given; truth 10/11 (truth.json, no config)."""
    for i in range(2):
        sw = root / "runs" / "ont15" / "cfg" / f"sweep-{i:04d}"
        sw.mkdir(parents=True)
        (sw / "truth.json").write_text('[{"locus": "L1", "copy": 1, "fraction": 1.0, "segments": [{"id": "body", "units": 10}]},'
                                       ' {"locus": "L1", "copy": 2, "fraction": 1.0, "segments": [{"id": "body", "units": 11}]}]')
        for tag, cn, gq in (("A", "10/11", "30"), ("B", b_repcn, b_gq)):
            if drop_b and tag == "B" and i == 1:
                continue
            d = sw / "bench" / f"L0.native_ont.{tag}.tralala_pack"
            d.mkdir(parents=True)
            (d / "calls.vcf").write_text(HEAD + f"chr1\t100\tL1\tA\t.\t.\tPASS\tTRID=L1\tGT:REPCN:GQ\t0/1:{cn}:{gq}\n")
            (d / "calls.tsv").write_text(f"locus\trepcn\tgt\nL1\t{cn}\t0/1\n")


class Gates(unittest.TestCase):
    def setUp(self):
        self.d = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_v2paired_pass_fail_nocall_missing(self):
        for wrong, verdict, code in ((0, "PASS", 0), (12, "FAIL", 1)):
            c = self.d / f"w{wrong}"
            v2cell(c, wrong)
            r = run("v2paired.py", "B", "C", c)
            self.assertEqual(r.returncode, code, r.stderr)
            self.assertTrue(r.stdout.startswith("# v2paired.py sha256:"), r.stdout)
            self.assertIn(" common:", r.stdout.splitlines()[0])
            self.assertIn(f"PAIRED_GATE {verdict}", r.stdout)
        c = self.d / "nocall"
        v2cell(c, nocall=True)
        r = run("v2paired.py", "B", "C", c)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("skipped 1 cases", r.stdout)
        (c / "runs/ont15/hg38-L1-XX-15x-o66ont15-ohont151/sweep-0003/bench/L0.native_ont.C.tralala_pack/calls.vcf").write_text("")
        r = run("v2paired.py", "B", "C", c)
        self.assertEqual(r.returncode, 2, r.stderr)
        self.assertIn("missing or empty calls", r.stderr)

    def test_ldgate_pass_fail_missing_record_missing_file(self):
        for wrong, verdict, code in ((0, "PASS", 0), (12, "FAIL", 1)):
            c = self.d / f"w{wrong}"
            ldcell(c, wrong)
            r = run("ldgate.py", "B", "C", c)
            self.assertEqual(r.returncode, code, r.stderr)
            self.assertTrue(r.stdout.startswith("# ldgate.py sha256:"), r.stdout)
            self.assertIn(" common:", r.stdout.splitlines()[0])
            self.assertIn(f"LDGATE {verdict}", r.stdout)
        c = self.d / "drop"
        ldcell(c, drop=True)
        r = run("ldgate.py", "B", "C", c)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("'drop:C': 1", r.stdout)  # a locus without a record counts as wrong
        self.assertIn("worse 1", r.stdout)
        (c / "runs/ont15/hg38-ld250HET-XX-15x-o66ont15-ohont151/bench/L0.cat.C.tralala_pack/calls.vcf").unlink()
        r = run("ldgate.py", "B", "C", c)
        self.assertEqual(r.returncode, 2, r.stderr)
        self.assertIn("missing or empty calls", r.stderr)

    def test_identity_checks_count_changes_and_stop_on_a_missing_tag_or_locus(self):
        same, moved = self.d / "same", self.d / "moved"
        packcell(same)
        packcell(moved, b_repcn="10/10", b_gq="9")
        r = run("filtdiff.py", "A", "B", same)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(r.stdout.startswith("# filtdiff.py sha256:"), r.stdout)
        self.assertIn("rows 2 GT/REPCN changed 0", r.stdout)
        self.assertIn("rows 2 GT/REPCN changed 2", run("filtdiff.py", "A", "B", moved).stdout)
        self.assertIn("GQ changed 0", run("gqdiff.py", "A", "B", same).stdout)
        r = run("chgtruth.py", "A", "B", moved)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("'further': 2", r.stdout)
        half = self.d / "half"
        packcell(half, drop_b=True)
        for tool in ("filtdiff.py", "gqdiff.py", "chgtruth.py"):
            r = run(tool, "A", "B", half)
            self.assertEqual(r.returncode, 2, (tool, r.stderr))
            self.assertIn("missing or empty", r.stderr, tool)
            r = run(tool, "A", "Z", same)  # tag Z never called: nothing to compare is an error, not "0 changed"
            self.assertEqual(r.returncode, 2, (tool, r.stderr))
        dropped = self.d / "dropped"
        packcell(dropped)
        b_vcf = dropped / "runs/ont15/cfg/sweep-0000/bench/L0.native_ont.B.tralala_pack/calls.vcf"
        b_tsv = dropped / "runs/ont15/cfg/sweep-0000/bench/L0.native_ont.B.tralala_pack/calls.tsv"
        b_vcf.write_text(HEAD)  # valid header, but locus L1 dropped from B
        b_tsv.write_text("locus\trepcn\tgt\n")
        for tool in ("filtdiff.py", "gqdiff.py", "chgtruth.py"):
            r = run(tool, "A", "B", dropped)
            self.assertEqual(r.returncode, 2, (tool, r.stdout, r.stderr))
        empty_both = self.d / "empty_both"
        packcell(empty_both)
        for sw in empty_both.glob("runs/ont15/cfg/sweep-*"):
            for tag in ("A", "B"):
                (sw / "bench" / f"L0.native_ont.{tag}.tralala_pack" / "calls.vcf").write_text(HEAD)
                (sw / "bench" / f"L0.native_ont.{tag}.tralala_pack" / "calls.tsv").write_text("locus\trepcn\tgt\n")
        for tool in ("filtdiff.py", "gqdiff.py", "chgtruth.py"):
            r = run(tool, "A", "B", empty_both)
            self.assertEqual(r.returncode, 2, (tool, r.stdout, r.stderr))

    def test_ident_hashes_common_py(self):
        copy = self.d / "gate"
        shutil.copytree(GATE, copy)
        c = self.d / "same"
        packcell(c)
        r1 = subprocess.run([sys.executable, "-I", str(copy / "filtdiff.py"), "A", "B", str(c)], capture_output=True, text=True)
        self.assertEqual(r1.returncode, 0, r1.stderr)
        (copy / "_common.py").write_text((copy / "_common.py").read_text() + "\n# provenance mutation check\n")
        r2 = subprocess.run([sys.executable, "-I", str(copy / "filtdiff.py"), "A", "B", str(c)], capture_output=True, text=True)
        self.assertEqual(r2.returncode, 0, r2.stderr)
        self.assertNotEqual(r1.stdout.splitlines()[0], r2.stdout.splitlines()[0])

    def test_wgsdiff_identical_changed_membership_and_invalid(self):
        rec = lambda trid, gt="0/1", cn="10/11", flt="PASS", gq="30": (  # noqa: E731
            f"chr1\t100\t{trid}\tA\t.\t.\t{flt}\tTRID={trid}\tGT:REPCN:GQ\t{gt}:{cn}:{gq}\n"
        )
        base = self.d / "base.vcf"
        cand = self.d / "cand.vcf"
        base.write_text(HEAD + rec("L1") + rec("L2", gt="0/0", cn="10/10"))
        cand.write_text(HEAD + rec("L1") + rec("L2", gt="0/0", cn="10/10"))
        r = run("wgsdiff.py", base, cand)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(r.stdout.startswith("# wgsdiff.py sha256:"), r.stdout)
        self.assertIn("WGSDIFF IDENTICAL", r.stdout)
        cand.write_text(HEAD + rec("L1", cn="10/12", flt="LowGQ", gq="12") + rec("L2", gt="0/0", cn="10/10"))
        r = run("wgsdiff.py", base, cand)
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("WGSDIFF CHANGED", r.stdout)
        self.assertIn("gt_repcn_changed 1", r.stdout)
        self.assertIn("filter_changed 1", r.stdout)
        self.assertIn("gq_changed 1", r.stdout)
        cand.write_text(HEAD + rec("L1") + rec("L3"))
        r = run("wgsdiff.py", base, cand)
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("only_in_BASE 1", r.stdout)
        self.assertIn("only_in_CAND 1", r.stdout)
        cand.write_text(HEAD)  # 0 records
        self.assertEqual(run("wgsdiff.py", base, cand).returncode, 2)
        self.assertEqual(run("wgsdiff.py", base, self.d / "missing.vcf").returncode, 2)

    def test_gate_sbatch_guards_and_train_split(self):
        sbatch = GATE / "gate.sbatch"
        mock = self.d / "mock_caller.sh"
        mock.write_text(
            "#!/usr/bin/env bash\n"
            "if [[ \"${1:-}\" == \"--version\" ]]; then echo 'tralala 0.7.0'; exit 0; fi\n"
            "out=''; catf=''\n"
            "while (($#)); do case \"$1\" in -o) out=$2; shift 2;; -c) catf=$2; shift 2;; *) shift;; esac; done\n"
            "printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tbench\\n' > \"$out\"\n"
            "awk -F'\\t' '!/^#/{print $1\"\\t\"$2\"\\t\"$1\"_\"$2\"\\tA\\t.\\t.\\tPASS\\tTRID=\"$1\"_\"$2\"\\tGT:REPCN:GQ\\t0/0:10/10:40\"}' \"$catf\" >> \"$out\"\n"
        )
        mock.chmod(0o755)
        ref = self.d / "hg38.fa"
        bam = self.d / "sample.bam"
        cat = self.d / "cat.bed"
        ref.write_text(">chr1\nACGT\n")
        bam.write_text("bam")
        cat.write_text("chr1\t100\t120\tID=L1;MOTIFS=AC;STRUC=(AC)n\nchr19\t100\t120\tID=L19;MOTIFS=AC;STRUC=(AC)n\n")
        env = {
            "PATH": "/usr/bin:/bin",
            "BASE_BIN": str(mock),
            "CAND_BIN": str(mock),
            "BASE_SHA": "aaa1111",
            "CAND_SHA": "aaa1111",
            "REF": str(ref),
            "BAM": str(bam),
            "CATALOG": str(cat),
            "WGSDIFF": str(GATE / "wgsdiff.py"),
            "SPLIT": "train",
        }
        # 1. Refuses existing OUT
        existing = self.d / "exists"
        existing.mkdir()
        r = subprocess.run(["bash", str(sbatch)], env={**env, "OUT": str(existing)}, capture_output=True, text=True)
        self.assertEqual(r.returncode, 2, r.stderr)
        # 2. Aborts when distinct SHAs share identical binary hash
        r = subprocess.run(["bash", str(sbatch)], env={**env, "OUT": str(self.d / "alias"), "CAND_SHA": "bbb2222"},
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 2, r.stderr)
        self.assertIn("identical binary hash", r.stderr)
        # 3. Refuses SPLIT=holdout without UNLOCK_TIER_C_RELEASE_SCORE=1
        r = subprocess.run(["bash", str(sbatch)], env={**env, "OUT": str(self.d / "ho"), "SPLIT": "holdout"},
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 2, r.stderr)
        # 4. A/A train split succeeds and excludes chr19
        out_ok = self.d / "ok_train"
        r = subprocess.run(["bash", str(sbatch)], env={**env, "OUT": str(out_ok)}, capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("WGSDIFF IDENTICAL", r.stdout)
        self.assertNotIn("chr19", (out_ok / "base" / "calls.vcf").read_text())
        self.assertIn("chr1\t100", (out_ok / "base" / "calls.vcf").read_text())
        # 5. Header-only split catalog (0 matching train loci) fails closed with exit 2 before calling caller
        hdr_only_cat = self.d / "hdr_only.bed"
        hdr_only_cat.write_text("#chrom\tstart\tend\tinfo\nchr19\t100\t120\tID=L19;MOTIFS=AC;STRUC=(AC)n\n")
        out_hdr = self.d / "hdr_empty"
        r = subprocess.run(["bash", str(sbatch)], env={**env, "OUT": str(out_hdr), "CATALOG": str(hdr_only_cat)},
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertFalse((out_hdr / "base" / "calls.vcf").exists())
        # 6. Unlocked holdout split filters to chr19, creates audit_log parent dir, and appends holdout_audit.log
        out_ho = self.d / "ok_ho"
        audit = self.d / "nested" / "logs" / "holdout_audit.log"
        r = subprocess.run(
            ["bash", str(sbatch)],
            env={**env, "OUT": str(out_ho), "SPLIT": "holdout", "UNLOCK_TIER_C_RELEASE_SCORE": "1", "AUDIT_LOG": str(audit)},
            capture_output=True,
            text=True,
        )
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("chr19\t100", (out_ho / "base" / "calls.vcf").read_text())
        self.assertNotIn("chr1\t100", (out_ho / "base" / "calls.vcf").read_text())
        self.assertTrue(audit.is_file())
        self.assertIn("split=holdout", audit.read_text())
        # 7. Failing caller exits 2
        bad = self.d / "bad_caller.sh"
        bad.write_text("#!/usr/bin/env bash\nif [[ \"${1:-}\" == \"--version\" ]]; then echo bad; exit 0; fi\nexit 1\n")
        bad.chmod(0o755)
        r = subprocess.run(["bash", str(sbatch)], env={**env, "OUT": str(self.d / "fail_call"), "CAND_BIN": str(bad),
                                                       "CAND_SHA": "bad1234"}, capture_output=True, text=True)
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
