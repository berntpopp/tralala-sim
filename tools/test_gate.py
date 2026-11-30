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
        for wrong, verdict in ((0, "PASS"), (12, "FAIL")):
            c = self.d / f"w{wrong}"
            v2cell(c, wrong)
            r = run("v2paired.py", "B", "C", c)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertTrue(r.stdout.startswith("# v2paired.py sha256:"), r.stdout)
            self.assertIn(f"PAIRED_GATE {verdict}", r.stdout)
        c = self.d / "nocall"
        v2cell(c, nocall=True)
        self.assertIn("skipped 1 cases", run("v2paired.py", "B", "C", c).stdout)
        (c / "runs/ont15/hg38-L1-XX-15x-o66ont15-ohont151/sweep-0003/bench/L0.native_ont.C.tralala_pack/calls.vcf").write_text("")
        r = run("v2paired.py", "B", "C", c)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("missing or empty calls", r.stderr)

    def test_ldgate_pass_fail_missing_record_missing_file(self):
        for wrong, verdict in ((0, "PASS"), (12, "FAIL")):
            c = self.d / f"w{wrong}"
            ldcell(c, wrong)
            r = run("ldgate.py", "B", "C", c)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertTrue(r.stdout.startswith("# ldgate.py sha256:"), r.stdout)
            self.assertIn(f"LDGATE {verdict}", r.stdout)
        c = self.d / "drop"
        ldcell(c, drop=True)
        r = run("ldgate.py", "B", "C", c)
        self.assertIn("'drop:C': 1", r.stdout)  # a locus without a record counts as wrong
        self.assertIn("worse 1", r.stdout)
        (c / "runs/ont15/hg38-ld250HET-XX-15x-o66ont15-ohont151/bench/L0.cat.C.tralala_pack/calls.vcf").unlink()
        r = run("ldgate.py", "B", "C", c)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("missing or empty calls", r.stderr)

    def test_identity_checks_count_changes_and_stop_on_a_missing_tag(self):
        same, moved = self.d / "same", self.d / "moved"
        packcell(same)
        packcell(moved, b_repcn="10/10", b_gq="9")
        r = run("filtdiff.py", "A", "B", same)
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
            self.assertNotEqual(r.returncode, 0, tool)
            self.assertIn("missing or empty", r.stderr, tool)
            r = run(tool, "A", "Z", same)  # tag Z never called: nothing to compare is an error, not "0 changed"
            self.assertNotEqual(r.returncode, 0, tool)


if __name__ == "__main__":
    unittest.main()
