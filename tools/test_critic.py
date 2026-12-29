"""Unit tests for tools/critic.py (stdlib-only 12-feature locus-bag realism critic).

    python3 -W error -I -m unittest discover -s tools -p test_critic.py
"""
import math
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import critic  # noqa: E402

CRITIC_SCRIPT = TOOLS / "critic.py"
HEADER = (
    "label\tlocus\tperiod\tunits\toff_units\tnonunit\tabs_off\t"
    "flank_ins\tflank_del\tflank_ins_bp\tflank_del_bp\t"
    "rep_ins\trep_del\tread_len\tclip_bp\tlocus_pos\tstrand\tflank_sub\n"
)


def write_tsv(path, rows):
    with Path(path).open("w", newline="") as fh:
        fh.write(HEADER)
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def make_synthetic_rows(chroms, loci_per_chrom, reads_per_locus, rng, label,
                        slip_p=0.05, sub_mean=0.2, flank_ins_p=0.05,
                        const_zero=False, single_strand=False):
    rows = []
    for ch in chroms:
        for idx in range(loci_per_chrom):
            loc = f"{ch}_{10000 + idx * 100}"
            period = 2 + (idx % 3)
            units = 10 + (idx % 12)
            for r_i in range(reads_per_locus):
                if const_zero:
                    off, nu, fi, fd, fib, fdb, fs, st = 0.0, 0, 0, 0, 0, 0, 0, 0
                else:
                    if rng.random() < slip_p:
                        off = rng.choice((-1.0, 1.0, -2.0))
                        nu = 0
                    else:
                        off = 0.0
                        nu = 1 if rng.random() < 0.02 else 0
                    fi = 1 if rng.random() < flank_ins_p else 0
                    fd = 1 if rng.random() < 0.04 else 0
                    fib = fi * rng.choice((1, 2))
                    fdb = fd * rng.choice((1, 2))
                    fs = sum(1 for _ in range(5) if rng.random() < sub_mean / 5.0)
                    st = 0 if single_strand else (r_i % 2)
                rows.append((
                    label, loc, period, units, f"{off:.3f}", nu, f"{abs(off):.3f}",
                    fi, fd, fib, fdb, 0, 0, 1000, 0, "0.500", st, fs,
                ))
    return rows


def run_critic(*args):
    return subprocess.run(
        [sys.executable, "-W", "error", "-I", str(CRITIC_SCRIPT), *map(str, args)],
        capture_output=True, text=True, check=False,
    )


class CriticTests(unittest.TestCase):
    def test_identical_bags_auc_near_chance(self):
        rng = random.Random(42)
        chroms = ("chr1", "chr2", "chr3", "chr4", "chr5")
        rows_a = make_synthetic_rows(chroms, 20, 12, rng, "real", slip_p=0.10, sub_mean=0.4)
        rows_b = make_synthetic_rows(chroms, 20, 12, rng, "sim", slip_p=0.10, sub_mean=0.4)
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "a.tsv", Path(tmp) / "b.tsv"
            write_tsv(pa, rows_a)
            write_tsv(pb, rows_b)
            ra = critic.load_reads(pa, critic.TRAIN_CHROMS)
            rb = critic.load_reads(pb, critic.TRAIN_CHROMS)
            bags = critic.build_bags(ra, rb, 5, random.Random(7))
            res = critic.evaluate_bags(bags, seed=7, n_splits=5, n_boot=60, n_perm=200, max_iter=40)
        self.assertGreaterEqual(res["auc"], 0.44)
        self.assertLessEqual(res["auc"], 0.56)
        self.assertEqual(res["n_loci"], 100)
        self.assertEqual(res["n_chroms"], 5)

    def test_separable_bags_auc_above_095(self):
        rng = random.Random(101)
        chroms = ("chr1", "chr2", "chr3", "chr4", "chr5")
        rows_a = make_synthetic_rows(chroms, 15, 16, rng, "real", slip_p=0.05, sub_mean=0.2)
        rows_b = make_synthetic_rows(chroms, 15, 16, rng, "sim", slip_p=0.45, sub_mean=1.4)
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "a.tsv", Path(tmp) / "b.tsv"
            write_tsv(pa, rows_a)
            write_tsv(pb, rows_b)
            ra = critic.load_reads(pa, critic.TRAIN_CHROMS)
            rb = critic.load_reads(pb, critic.TRAIN_CHROMS)
            bags = critic.build_bags(ra, rb, 5, random.Random(3))
            res = critic.evaluate_bags(bags, seed=3, n_splits=5, n_boot=60, n_perm=200, max_iter=50)
        self.assertGreater(res["auc"], 0.95)
        self.assertGreater(res["ci_lo"], 0.90)
        by_name = {f: (ma, mb, diff, p) for f, ma, mb, diff, p in res["paired"]}
        self.assertLess(by_name["slip_rate"][3], 0.01)
        self.assertLess(by_name["flank_sub"][3], 0.01)

    def test_zero_variance_and_collinear_features_safe(self):
        rng = random.Random(99)
        chroms = ("chr1", "chr2", "chr3", "chr4", "chr5")
        # All-zero constant features on both sides: must not divide by zero or fail.
        z_a = make_synthetic_rows(chroms, 8, 8, rng, "real", const_zero=True, single_strand=True)
        z_b = make_synthetic_rows(chroms, 8, 8, rng, "sim", const_zero=True, single_strand=True)
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "za.tsv", Path(tmp) / "zb.tsv"
            write_tsv(pa, z_a)
            write_tsv(pb, z_b)
            ra = critic.load_reads(pa, critic.TRAIN_CHROMS)
            rb = critic.load_reads(pb, critic.TRAIN_CHROMS)
            bags = critic.build_bags(ra, rb, 5, random.Random(1))
            res = critic.evaluate_bags(bags, seed=1, n_splits=5, n_boot=40, n_perm=100, max_iter=25)
        self.assertAlmostEqual(res["auc"], 0.5, places=6)
        self.assertTrue(all(math.isfinite(p) for p in res["preds"]))

        # Perfectly collinear flank_ins == flank_del == flank_bp/2 + all-NaN strand_asym & sub_indel_corr.
        c_a, c_b = [], []
        for ch in chroms:
            for idx in range(10):
                loc = f"{ch}_{20000 + idx * 100}"
                for _ in range(10):
                    fi_a = 1 if rng.random() < 0.05 else 0
                    fi_b = 1 if rng.random() < 0.65 else 0
                    c_a.append(("a", loc, 2, 10, "0.000", 0, "0.000", fi_a, fi_a, fi_a, fi_a, 0, 0, 150, 0, "0.5", 0, 0))
                    c_b.append(("b", loc, 2, 10, "0.000", 0, "0.000", fi_b, fi_b, fi_b, fi_b, 0, 0, 150, 0, "0.5", 0, 0))
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "ca.tsv", Path(tmp) / "cb.tsv"
            write_tsv(pa, c_a)
            write_tsv(pb, c_b)
            ra = critic.load_reads(pa, critic.TRAIN_CHROMS)
            rb = critic.load_reads(pb, critic.TRAIN_CHROMS)
            bags = critic.build_bags(ra, rb, 5, random.Random(1))
            res = critic.evaluate_bags(bags, seed=1, n_splits=5, n_boot=40, n_perm=100, max_iter=40)
        self.assertGreater(res["auc"], 0.95)
        self.assertTrue(all(math.isfinite(p) for p in res["preds"]))

    def test_zero_cross_chrom_fold_leakage(self):
        rng = random.Random(12)
        chroms = ("chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7")
        rows_a = make_synthetic_rows(chroms, 6, 8, rng, "a")
        rows_b = make_synthetic_rows(chroms, 6, 8, rng, "b")
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "a.tsv", Path(tmp) / "b.tsv"
            write_tsv(pa, rows_a)
            write_tsv(pb, rows_b)
            bags = critic.build_bags(
                critic.load_reads(pa, critic.TRAIN_CHROMS),
                critic.load_reads(pb, critic.TRAIN_CHROMS),
                5, random.Random(1),
            )
            res = critic.evaluate_bags(bags, seed=1, n_splits=5, n_boot=20, n_perm=50, max_iter=20)
        seen_te = []
        for tr, te in res["folds"]:
            tr_c = {bags[i][1] for i in tr}
            te_c = {bags[i][1] for i in te}
            self.assertEqual(tr_c & te_c, set(), "chromosome leaked across train/test fold")
            # Both y=0 and y=1 bags of each locus must land in the same fold.
            tr_l = {bags[i][0] for i in tr}
            te_l = {bags[i][0] for i in te}
            self.assertEqual(tr_l & te_l, set())
            seen_te.extend(te)
        self.assertEqual(sorted(seen_te), list(range(len(bags))))

    def test_sealed_holdout_locked_exits_2_and_unlock_works(self):
        rng = random.Random(77)
        hold_chroms = ("chr19", "chr20", "chr21", "chr22", "chrX")
        rows_a = make_synthetic_rows(hold_chroms, 6, 10, rng, "real", slip_p=0.05)
        rows_b = make_synthetic_rows(hold_chroms, 6, 10, rng, "sim", slip_p=0.40)
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "hold_a.tsv", Path(tmp) / "hold_b.tsv"
            write_tsv(pa, rows_a)
            write_tsv(pb, rows_b)

            # Without unlock -> exit 2.
            r_locked = run_critic(pa, pb, "--split", "sealed_holdout", "--trees", "20", "--boot", "20", "--perm", "50")
            self.assertEqual(r_locked.returncode, 2, r_locked.stdout + r_locked.stderr)
            self.assertIn("sealed_holdout", r_locked.stderr)
            self.assertIn("--unlock-sealed-holdout", r_locked.stderr)

            # Train split on holdout-only chroms -> 0 train loci -> exit 2 (no leakage).
            r_train = run_critic(pa, pb, "--split", "train", "--trees", "20", "--boot", "20", "--perm", "50")
            self.assertEqual(r_train.returncode, 2)

            # With explicit unlock -> exit 0 and evaluates all 30 holdout loci.
            r_open = run_critic(
                pa, pb, "--split", "sealed_holdout", "--unlock-sealed-holdout",
                "--name", "hold_test", "--trees", "25", "--boot", "30", "--perm", "50",
            )
            self.assertEqual(r_open.returncode, 0, r_open.stderr)
            self.assertIn("split:sealed_holdout", r_open.stdout)
            self.assertIn("hold_test\tbag\tAUC ", r_open.stdout)
            self.assertIn("loci 30", r_open.stdout)

    def test_cli_deterministic_output_and_invalid_inputs_exit_2(self):
        rng = random.Random(55)
        chroms = ("chr1", "chr2", "chr3", "chr4", "chr5")
        rows_a = make_synthetic_rows(chroms, 8, 10, rng, "a", slip_p=0.08)
        rows_b = make_synthetic_rows(chroms, 8, 10, rng, "b", slip_p=0.30)
        with tempfile.TemporaryDirectory() as tmp:
            pa, pb = Path(tmp) / "a.tsv", Path(tmp) / "b.tsv"
            write_tsv(pa, rows_a)
            write_tsv(pb, rows_b)
            r1 = run_critic(pa, pb, "--name", "det", "--seed", "17", "--trees", "25", "--boot", "30", "--perm", "100")
            r2 = run_critic(pa, pb, "--name", "det", "--seed", "17", "--trees", "25", "--boot", "30", "--perm", "100")
            self.assertEqual(r1.returncode, 0, r1.stderr)
            self.assertEqual(r1.stdout, r2.stdout)
            self.assertTrue(r1.stdout.startswith(f"# critic.py version:{critic.CRITIC_VERSION} "))
            self.assertEqual(len([ln for ln in r1.stdout.splitlines() if "\tpaired\t" in ln]), 12)

            # Missing column fails closed with exit 2.
            bad = Path(tmp) / "bad.tsv"
            bad.write_text("locus\tperiod\nchr1_100\t2\n")
            r_bad = run_critic(bad, pb)
            self.assertEqual(r_bad.returncode, 2)


if __name__ == "__main__":
    unittest.main()
