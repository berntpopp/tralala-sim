"""Cross-repo contract tests against real 26-col tralala caller golden TSV/VCF fixtures.

    python3 -W error -I -m unittest discover -s tools -p test_caller_golden.py
"""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "gate"))
import _common as gate_common  # noqa: E402
import bench  # noqa: E402
import callers_long as cl  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
GOLDEN = ROOT / "fixtures" / "caller-golden"
GATE = ROOT / "tools" / "gate"


def run_gate(script, *args):
    return subprocess.run(
        [sys.executable, "-W", "error", "-I", str(GATE / script), *map(str, args)],
        capture_output=True, text=True, check=False,
    )


class CallerGoldenContract(unittest.TestCase):
    def test_fixtures_and_source_sha_present(self):
        lines = (GOLDEN / "SOURCE").read_text().splitlines()
        self.assertGreaterEqual(len(lines), 2)
        self.assertRegex(lines[1].strip(), r"^[0-9a-f]{40}$")
        for name in (
            "sr_packs.tsv", "sr_packs.vcf", "sr_packs.v45.vcf",
            "muc1_hifi.tsv", "muc1_hifi.vcf", "muc1_hifi.v45.vcf",
        ):
            p = GOLDEN / name
            self.assertTrue(p.is_file(), f"missing fixture {p}")
            if name.endswith(".tsv"):
                self.assertEqual(len(p.read_text().splitlines()[0].split("\t")), 26)

    def test_callers_long_parses_real_sr_packs_golden(self):
        tsv = (GOLDEN / "sr_packs.tsv").read_text()
        prim = {
            "HTT_TRUE_17_19": ("chr1", 3000, "CAG"),
            "HTT_TRUE_17_45": ("chr2", 3000, "CAG"),
            "C9ORF72_TRUE_2_8": ("chr3", 3000, "GGCCCC"),
            "C9ORF72_TRUE_2_300": ("chr4", 3000, "GGCCCC"),
            "FMR1_ONE_COPY_TRUE_30": ("chrX", 3000, "CGG"),
        }
        pack_calls = cl.with_filter(
            cl.tralala_rows(tsv, prim, lambda c: c == "chrX", repcn=True),
            GOLDEN / "sr_packs.vcf",
        )
        self.assertEqual(pack_calls["HTT_TRUE_17_19"][3]["REPCN"], "17/19")
        self.assertEqual(pack_calls["HTT_TRUE_17_19"][3]["FILTER"], "PASS")
        self.assertEqual(pack_calls["HTT_TRUE_17_45"][3]["FILTER"], "LowGQ;WideCI")
        self.assertEqual(pack_calls["C9ORF72_TRUE_2_300"][3]["FILTER"], "LowGQ;LowerBound;WideCI")
        self.assertEqual(pack_calls["FMR1_ONE_COPY_TRUE_30"][3]["REPCN"], "30")
        self.assertEqual(pack_calls["FMR1_ONE_COPY_TRUE_30"][3]["GQ"], "65")

        row = {"locus": "HTT_TRUE_17_19", "truth_mc": "17_7,19_7", "truth_motifs": "CAG,CCG"}
        extra = cl.extra("tralala_pack", pack_calls, row)
        self.assertEqual((extra["gq"], extra["filter"], extra["mc_exact"]), ("99", "PASS", 1))

        al_calls = cl.with_filter(
            cl.tralala_rows(tsv, prim, lambda c: c == "chrX", repcn=False),
            GOLDEN / "sr_packs.vcf",
        )
        self.assertEqual(al_calls["HTT_TRUE_17_19"][3]["REPCN"], "28/30")  # 84/3, 90/3

    def test_callers_long_parses_real_muc1_hifi_golden_without_vntrmut_clobber(self):
        tsv = (GOLDEN / "muc1_hifi.tsv").read_text()
        motif60 = tsv.splitlines()[1].split("\t")[5].split(",")[0]
        prim = {
            "MUC1_TRUE_WILD_TYPE": ("chr1", 3000, motif60),
            "MUC1_TRUE_DUPC_CARRIER": ("chr2", 3000, motif60),
            "MUC1_NO_SPANNING_READ_TRUE_DUPC": ("chr3", 3000, motif60),
        }
        calls = cl.with_filter(
            cl.tralala_rows(tsv, prim, lambda c: False, repcn=True),
            GOLDEN / "muc1_hifi.vcf",
        )
        self.assertEqual(calls["MUC1_TRUE_WILD_TYPE"][3]["REPCN"], "22/26")
        self.assertEqual(calls["MUC1_TRUE_WILD_TYPE"][3]["FILTER"], "PASS")
        self.assertEqual(calls["MUC1_TRUE_WILD_TYPE"][3]["GQ"], "30")
        self.assertEqual(calls["MUC1_TRUE_DUPC_CARRIER"][3]["FILTER"], "PASS")
        self.assertEqual(calls["MUC1_TRUE_DUPC_CARRIER"][3]["GQ"], "30")
        # Sibling :VNTRMUT record has FILTER=LowDepth; TR record must keep WideCI.
        self.assertEqual(calls["MUC1_NO_SPANNING_READ_TRUE_DUPC"][3]["FILTER"], "WideCI")
        self.assertEqual(calls["MUC1_NO_SPANNING_READ_TRUE_DUPC"][3]["GQ"], "12")
        self.assertEqual(calls["MUC1_NO_SPANNING_READ_TRUE_DUPC"][3]["MC"], ".,.")

    def test_gate_scripts_handle_real_golden_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            cell = Path(tmp) / "cell_golden"
            for idx, (stem, cfg, case, per) in enumerate((
                ("sr_packs", "p-o66sr-oh1", "het17", 3),
                ("muc1_hifi", "p-o66hifi-oh1", "het22", 60),
            ), start=1):
                arm = cfg.split("-o66")[1].split("-oh")[0]
                sw = cell / "runs" / arm / cfg / f"sweep-{idx:04d}"
                for tag in ("BASE", "CAND"):
                    d = sw / "bench" / f"L0.{tag}.tralala_pack"
                    d.mkdir(parents=True)
                    shutil.copy2(GOLDEN / f"{stem}.tsv", d / "calls.tsv")
                    shutil.copy2(GOLDEN / f"{stem}.vcf", d / "calls.vcf")
                truth = []
                for ln in (GOLDEN / f"{stem}.tsv").read_text().splitlines()[1:]:
                    f = ln.split("\t")
                    for copy, u in enumerate(f[8].split("/"), start=1):
                        truth.append({"locus": f[1], "copy": copy, "fraction": 1.0,
                                      "segments": [{"id": "rep", "units": int(u)}]})
                (sw / "truth.json").write_text(json.dumps(truth))
            (cell / "expect.tsv").write_text(
                "cfg\tsweep\tcase\tlocus\tperiod\n"
                "p-o66sr-oh1\t1\thet17\tHTT_TRUE_17_19\t3\n"
                "p-o66hifi-oh1\t2\thet22\tMUC1_TRUE_WILD_TYPE\t60\n"
            )

            r_filt = run_gate("filtdiff.py", "BASE", "CAND", cell)
            self.assertEqual(r_filt.returncode, 0, r_filt.stderr)
            self.assertIn("GT/REPCN changed 0", r_filt.stdout)

            r_chg = run_gate("chgtruth.py", "BASE", "CAND", cell)
            self.assertEqual(r_chg.returncode, 0, r_chg.stderr)
            self.assertIn("TOTAL {}", r_chg.stdout)

            r_v2 = run_gate("v2paired.py", "BASE", "CAND", cell)
            self.assertEqual(r_v2.returncode, 0, r_v2.stderr)
            self.assertIn("PAIRED_GATE PASS", r_v2.stdout)
            self.assertIn("skipped 0 cases", r_v2.stdout)

    def test_v45_goldens_and_format_to_info_fallback(self):
        for stem in ("sr_packs", "muc1_hifi"):
            v42 = bench.records(GOLDEN / f"{stem}.vcf")
            v45 = bench.records(GOLDEN / f"{stem}.v45.vcf")
            text = (GOLDEN / f"{stem}.v45.vcf").read_text()
            self.assertTrue(text.startswith("##fileformat=VCFv4.5\n"))
            self.assertEqual(set(v42), set(v45))
            for k in v42:
                _, _, i42, f42 = v42[k]
                _, _, i45, f45 = v45[k]
                for per_sample in ("CLASS", "STR_BAND", "STR_ZYG", "STR_FLAGS", "FS_VAR"):
                    self.assertNotIn(per_sample, i45, f"{stem} {k} leaked {per_sample} in INFO")
                    self.assertEqual(
                        gate_common.vcf_field(f45, i45, per_sample),
                        gate_common.vcf_field(f42, i42, per_sample),
                    )
                    self.assertEqual(
                        bench.field(f45, i45, per_sample),
                        bench.field(f42, i42, per_sample),
                    )
                self.assertEqual(f45["REPCN"], f42["REPCN"])
                self.assertEqual(f45["REPCI"], f42["REPCI"])
                self.assertEqual(f45["AL"], f42["AL"])
                self.assertEqual(f45["FILTER"], f42["FILTER"])
                self.assertEqual(gate_common.vcf_filter(f45, "PASS"), f42["FILTER"])

        self.assertTrue(gate_common.vcf_flag({"BIALLELIC_RIDGE": "1"}, {}, "BIALLELIC_RIDGE"))
        self.assertFalse(gate_common.vcf_flag({"BIALLELIC_RIDGE": "."}, {}, "BIALLELIC_RIDGE"))
        self.assertTrue(gate_common.vcf_flag({}, {"BIALLELIC_RIDGE": ""}, "BIALLELIC_RIDGE"))
        vmut_lines = [
            ln for ln in (GOLDEN / "muc1_hifi.v45.vcf").read_text().splitlines()
            if not ln.startswith("#") and ":VNTRMUT\t" in ln
        ]
        self.assertEqual(len(vmut_lines), 3)
        by_id = {ln.split("\t")[2]: ln.split("\t") for ln in vmut_lines}
        dup_cols = by_id["MUC1_TRUE_DUPC_CARRIER:VNTRMUT"]
        dup_fmt = dict(zip(dup_cols[8].split(":"), dup_cols[9].split(":")))
        self.assertEqual(dup_fmt["VMUT_STATUS"], "detected")
        self.assertEqual(dup_fmt["VMUT"], "X_59dupC")
        self.assertEqual(dup_fmt["FT"], "PASS")
        self.assertNotIn("VMUT=", dup_cols[7])


if __name__ == "__main__":
    unittest.main()
