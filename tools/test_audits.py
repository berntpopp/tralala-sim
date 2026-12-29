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


def sweep(d):
    """One locus L: flank 300 + CAG x 200 (tract [300, 900)) + flank 300; fragments: paired, anchored, outside, plus a
    GCN pair from another locus M (both mates GCG/GCA runs)."""
    d.mkdir(parents=True)
    flank = "ACGTTGCATGCA" * 25
    hap = flank + "CAG" * 200 + flank
    m = flank + "GCGGCA" * 100 + flank
    (d / "reads").mkdir()
    (d / "haplotypes.fa").write_text(f">L.c1.1\n{hap}\n>M.c1.1\n{m}\n")
    unit = lambda a, n, w: [{"hap": [a + w * i, a + w * i + w], "symbol": "X"} for i in range(n)]  # noqa: E731
    (d / "truth.json").write_text(json.dumps([{"locus": "L", "haplotype": "L.c1.1", "map": unit(300, 200, 3)},
                                              {"locus": "M", "haplotype": "M.c1.1", "map": unit(300, 100, 6)}]))
    frags = [("p", "L.c1.1", 400, 750), ("a", "L.c1.1", 500, 1100), ("o", "L.c1.1", 0, 300), ("g", "M.c1.1", 400, 750)]
    man = ["read_id\thap\thap_start\thap_end\tstrand"] + [f"{n}\t{h}\t{s}\t{e}\t+" for n, h, s, e in frags]
    (d / "reads" / "L0.reseq2.manifest.tsv").write_text("\n".join(man) + "\n")
    seqs = {"L.c1.1": hap, "M.c1.1": m}
    comp = str.maketrans("ACGT", "TGCA")
    for mate, pick in (("R1", lambda s, e, q: q[s:s + 151]), ("R2", lambda s, e, q: q[e - 151:e].translate(comp)[::-1])):
        (d / "reads" / f"L0.reseq2.{mate}.fastq").write_text(
            "".join(f"@{n}\n{pick(s, e, seqs[h])}\n+\n{'I' * 151}\n" for n, h, s, e in frags))


class Audits(unittest.TestCase):
    def test_irrtruth_counts_paired_and_anchored(self):
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "sw")
            r = run("irrtruth.py", "L", Path(t) / "sw")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("tract_bp 600\thaplotypes 1\tpaired 1\tanchored 1", r.stdout)

    def test_irrtruth_counts_both_haplotypes_of_a_hom_expansion(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sw"
            sweep(d)
            hap = (d / "haplotypes.fa").read_text().split("\n")[1]
            (d / "haplotypes.fa").write_text((d / "haplotypes.fa").read_text() + f">L.c2.1\n{hap}\n")
            tj = json.loads((d / "truth.json").read_text())
            (d / "truth.json").write_text(json.dumps(tj + [dict(tj[0], haplotype="L.c2.1")]))
            with open(d / "reads" / "L0.reseq2.manifest.tsv", "a") as fh:
                fh.write("p2\tL.c2.1\t420\t770\t+\n")
            self.assertIn("haplotypes 2\tpaired 2\tanchored 1", run("irrtruth.py", "L", d).stdout)

    def test_irrtruth_refuses_sealed_sets(self):
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "heldout" / "sw")
            r = run("irrtruth.py", "L", Path(t) / "heldout" / "sw")
            self.assertNotEqual(r.returncode, 0)
            self.assertNotIn("tract_bp", r.stdout)

    def test_poolsrc_attributes_pairs_to_their_locus(self):
        with tempfile.TemporaryDirectory() as t:
            sweep(Path(t) / "sw")
            self.assertIn("{'L': 1}", run("poolsrc.py", Path(t) / "sw", "CAG").stdout)  # only the paired L fragment
            self.assertIn("{'L': 1, 'M': 1}", run("poolsrc.py", Path(t) / "sw", "CAG,GCG,GCA").stdout)
            alt = Path(t) / "thinned"  # --reads: the FASTQs the BAM came from (here the GCN pair was thinned away)
            alt.mkdir()
            for mate in ("R1", "R2"):
                ls = (Path(t) / "sw" / "reads" / f"L0.reseq2.{mate}.fastq").read_text().splitlines()
                keep = [ls[i:i + 4] for i in range(0, len(ls), 4) if ls[i] != "@g"]
                (alt / f"L0.reseq2.{mate}.fastq").write_text("".join("\n".join(r) + "\n" for r in keep))
            self.assertIn("{'L': 1}", run("poolsrc.py", Path(t) / "sw", "CAG,GCG,GCA", "--reads", alt).stdout)
            man = Path(t) / "sw" / "reads" / "L0.reseq2.manifest.tsv"
            man.write_text("\n".join(x for x in man.read_text().splitlines() if not x.startswith("g\t")) + "\n")
            r = run("poolsrc.py", Path(t) / "sw", "CAG,GCG,GCA")
            self.assertNotEqual(r.returncode, 0)  # a read missing from the manifest is a hard error
            self.assertIn("not in the manifest", r.stderr)

    def test_tagdiff_counts_both_sides_and_refuses_empty_cells(self):
        head = "sample\tlocus\trepcn\trepci\tstr_zyg\tstr_flags\textra\n"
        calls = {"A": {"s0": ["L1\t20/30\t20-20/30-30\tunaffected\t.", "L2\t8/16\t5-13/11-20\tinconclusive\t."],
                       "s1": ["L1\t20/40\t20-20/40-40\taffected\t."]},
                 "B": {"s0": ["L1\t20/30\t20-20/30-30\tunaffected\t.", "L2\t8/16\t5-13/11-20\tinconclusive\tCLASS_UNRESOLVED",
                              "L3\t9/9\t9-9/9-9\tunaffected\t."]}}  # L2 flag changes; L3 only in B; s1 has no B file
        for name in ("cell", "heldout"):
            with tempfile.TemporaryDirectory() as t:
                c = Path(t) / name
                for tag, sweeps in calls.items():
                    for sw, rs in sweeps.items():
                        b = c / "runs" / "native" / "x" / f"sweep-{sw}" / "bench" / f"x.{tag}.tralala_pack"
                        b.mkdir(parents=True)
                        (b / "calls.tsv").write_text(head + "".join(f"bench\t{r}\tz\n" for r in rs))
                p = run("tagdiff.py", "A", "B", c)
                self.assertEqual(p.returncode, 2, p.stderr)  # missing sweep s1 for B must fail closed
                self.assertIn(f"{name}: rows 2, changed 2, missing 1", p.stdout)
                self.assertEqual("CLASS_UNRESOLVED" in p.stdout, name == "cell")  # sealed sets print counts only
                b_s1 = c / "runs" / "native" / "x" / "sweep-s1" / "bench" / "x.B.tralala_pack"
                b_s1.mkdir(parents=True)
                (b_s1 / "calls.tsv").write_text(head + "bench\tL1\t20/40\t20-20/40-40\taffected\t.\tz\n")
                p = run("tagdiff.py", "A", "B", c)
                self.assertEqual(p.returncode, 0, p.stderr)
                self.assertIn(f"{name}: rows 3, changed 2, missing 0", p.stdout)
                p = run("tagdiff.py", "C", "B", c)  # no tag-C calls: never "0 changes"
                self.assertEqual(p.returncode, 2)
                self.assertIn(f"{name}: NO DATA for tag C", p.stdout)

    def test_somscore_prints_truth_and_each_tag(self):
        vcf = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbench\n"
               "chr1\t5\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\n"  # a flank SNP: no TRID, not scored
               "chr6\t9\tL1\tG\tGC\t.\tPASS\tTRID=L1;END=20\tGT:AL:MC:REPCN\t1|2:90,117:29_1,39_0:30/39\n")
        for name, code in (("cell", 0), ("heldout", 1)):
            with tempfile.TemporaryDirectory() as t:
                sw = Path(t) / name / "runs" / "native" / "x" / "sweep-0000"
                b = sw / "bench" / "x.A.tralala_pack"
                b.mkdir(parents=True)
                (sw / "truth.vcf").write_text(vcf)
                (b / "calls.tsv").write_text("sample\tlocus\trepcn\trepci\tstr_zyg\tstr_flags\n"
                                             "bench\tL1\t30/39\t30-30/39-39\taffected\t.\n")
                p = run("somscore.py", sw.parents[3], "A", "B")
                self.assertEqual(p.returncode, code, p.stderr)
                if code == 0:
                    self.assertEqual(p.stdout, "x/sweep-0000 L1 T=30/39 MC=29_1,39_0 | A: 30/39 30-30/39-39 affected . | B: MISSING\n")

    def test_leakbase_sorts_receivers_into_inflated_zeroed_vntr(self):
        head = "run\tlocus\tal_units\teh_repcn\ttruth_al_bp\n"
        rows = [("r", "FRDA_FXN", "10/300", "10/270", "30/900"),  # an EXPAND locus: ratio 0.9, never a receiver
                ("r", "N1", "10/12", "10/40", "30/36"),  # +28 units x 3 bp = 84 bp > max(30, 18): INFLATED
                ("r", "N2", "10/12", "10/14", "30/36"),  # +6 bp: fine
                ("r", "N3", "10/12", "0/12", "30/36"),  # ZEROED
                ("r", "V1", "10/12", "10/20", "300/360"),  # period 30 bp: VNTR, not a leak
                ("r", "N4", "10/12", ".", "30/36")]  # no-call
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "tralala-multi" / "runs" / "reseq2" / "hg38-multi-a"
            d.mkdir(parents=True)
            (d / "calls.tralala_pack.A.tsv").write_text(head + "".join("\t".join(r) + "\n" for r in rows))
            p = run("leakbase.py", "A", d.parents[2])
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("FRDA_FXN long call / truth median 0.90", p.stdout)
            self.assertIn("INFLATED normal-locus rows: 1 at 1 loci\n  N1 1: multi/a:[10, 12]->[10, 40]", p.stdout)
            self.assertIn("ZEROED normal-locus rows: 1 at 1 loci\n  N3 1:", p.stdout)
            self.assertIn("VNTR (period >= 20 bp) oversized normal-locus rows: 1 at 1 loci\n  V1 1:", p.stdout)
            self.assertIn("no-calls at normal loci: N4 1", p.stdout)

    def test_collapse_kinds_and_sealed_counts(self):
        head = "run\tbam\tlocus\tal_units\teh_repcn\ttruth_al_bp\tgq\tfilter\n"
        # L4: an interrupted allele, REPCN-hom but al_units-het, collapsed -> LOST; r1 has a second BAM with no change
        rows = {"A": [("r1", "x.bam", "L1", "20/30", "20/30", "60/90", "40", "PASS"), ("r1", "y.bam", "L1", "20/30", "20/30", "60/90", "40", "PASS"),
                      ("r2", "x.bam", "L2", "20/500", "20/480", "60/1500", "30", "PASS"),
                      ("r3", "x.bam", "L3", "25/25", "25/26", "75/75", "20", "PASS"), ("r4", "x.bam", "L4", "25/26", "25/26", "75/78", "20", "PASS")],
                "B": [("r1", "x.bam", "L1", "20/30", "20/20", "60/90", "99", "PASS"), ("r1", "y.bam", "L1", "20/30", "20/30", "60/90", "40", "PASS"),
                      ("r2", "x.bam", "L2", "20/500", "20/20", "60/1500", "20", "PASS"),
                      ("r3", "x.bam", "L3", "25/25", "25/25", "75/75", "50", "PASS"), ("r4", "x.bam", "L4", "25/26", "25/25", "75/78", "20", "PASS")]}
        for name in ("open", "heldout"):
            with tempfile.TemporaryDirectory() as t:
                s = Path(t) / name
                (s / "runs").mkdir(parents=True)
                for tag, rs in rows.items():
                    (s / "runs" / f"calls.tralala_caller.{tag}.tsv").write_text(head + "".join("\t".join(r) + "\n" for r in rs))
                out = run("collapse.py", s, "A", "B").stdout
                self.assertIn("het->hom 4: FIXED 1, LOST 2, LOST_EXP 1", out.replace("\n", " ").split("## ")[-1].split(": ", 1)[1])
                self.assertEqual("LOST_EXP\tL2" in out, name == "open")  # sealed sets print counts only


    def test_mccheck_scores_named_symbols_by_their_bases(self):
        # E: symbols B/A (as RCPS_EIF4A3) are 3-bp units in the haplotypes; B GGT, A CCT; truth (B A A A, B A A)
        hap = {"E.c1.1": "TTGGTCCTCCTCCTTT", "E.c2.1": "TTGGTCCTCCTTT"}
        unit = lambda seq: [{"hap": [0, 2]}] + [{"hap": [2 + 3 * i, 5 + 3 * i], "segment": "body", "symbol": "B" if i == 0 else "A"}  # noqa: E731
                                                for i in range((len(seq) - 4) // 3)]
        truth = [{"locus": "E", "haplotype": h, "segments": [{"chain": ["B"] + ["A"] * ((len(s) - 7) // 3)}], "map": unit(s)}
                 for h, s in hap.items()]
        with tempfile.TemporaryDirectory() as t:
            sw = Path(t) / "open" / "runs" / "reseq2" / "cfg" / "sweep-0000"
            sw.mkdir(parents=True)
            (sw / "truth.json").write_text(json.dumps(truth))
            (sw / "haplotypes.fa").write_text("".join(f">{h} x\n{s}\n" for h, s in hap.items()))
            for tag, mc in (("A", "1_3,1_2"), ("B", "1_3,1_3")):
                d = sw / "bench" / f"L0.reseq2.{tag}.tralala_pack"
                d.mkdir(parents=True)
                (d / "calls.tsv").write_text(f"sample\tlocus\tmotifs\tmc\ns\tE\tGGT,CCT\t{mc}\n")
            r = run("mccheck.py", "A", "B", sw.parents[3])
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("A: compound rows 1 alleles exact 2/2", r.stdout)
            self.assertIn("B: compound rows 1 alleles exact 1/2", r.stdout)

    def test_mccheck_scores_mc_against_truth_chains(self):
        head = "sample\tlocus\tmotifs\tmc\n"
        # L: B fixes the second allele (allele order reversed); M: the right allele sorts after a wrong one (12_3 < 17_7);
        # N: a half no-call in A; S: a simple locus B drops (not compound: not counted); D: a compound locus B drops
        calls = {"A": ["s\tL\tCAG,CAA\t9_1,9_1", "s\tV\tX,Y\t1_1,1_1", "s\tM\tCAG,CAA\t12_3,17_7", "s\tN\tCAG,CAA\t8_2,.",
                       "s\tS\tCAG\t7,7", "s\tD\tCAG,CAA\t9_1,8_2"],
                 "B": ["s\tL\tCAG,CAA\t9_1,8_2", "s\tV\tX,Y\t1_1,2_1", "s\tM\tCAG,CAA\t12_3,17_7", "s\tN\tCAG,CAA\t8_2,9_1"]}
        chain = lambda n, m: ["CAG"] * n + ["CAA"] * m  # noqa: E731
        truth = [{"locus": "L", "haplotype": "L.c1.1", "segments": [{"chain": chain(8, 2)}]},
                 {"locus": "L", "haplotype": "L.c2.1", "segments": [{"chain": chain(9, 1)}]},
                 {"locus": "L", "haplotype": "L.c2.1.stutter_minus", "segments": [{"chain": chain(7, 1)}]},
                 {"locus": "V", "haplotype": "V.c1.1", "segments": [{"chain": ["seg"]}]},
                 {"locus": "M", "haplotype": "M.c1.1", "segments": [{"chain": chain(17, 7)}]},
                 {"locus": "M", "haplotype": "M.c2.1", "segments": [{"chain": chain(40, 1)}]},
                 {"locus": "S", "haplotype": "S.c1.1", "segments": [{"chain": ["CAG"] * 7}]}]
        truth += [dict(x, locus=loc, haplotype=x["haplotype"].replace("L.", loc + ".")) for loc in "ND" for x in truth[:2]]
        for name in ("open", "heldout"):
            with tempfile.TemporaryDirectory() as t:
                sw = Path(t) / name / "runs" / "reseq2" / "cfg" / "sweep-0000"
                sw.mkdir(parents=True)
                (sw / "truth.json").write_text(json.dumps(truth))
                for tag, rows in calls.items():
                    d = sw / "bench" / f"L0.reseq2.{tag}.tralala_pack"
                    d.mkdir(parents=True)
                    (d / "calls.tsv").write_text(head + "\n".join(rows) + "\n")
                r = run("mccheck.py", "A", "B", Path(t) / name)
                self.assertEqual(r.returncode, 0, r.stderr)
                # V skipped (truth symbols are not motifs); M 1/2 each; N: A 1/2, B 2/2; D missing in B only
                self.assertIn("A: compound rows 3 alleles exact 3/6 missing rows 0", r.stdout)  # D unscored: no B row to pair
                self.assertIn("B: compound rows 3 alleles exact 5/6 missing rows 1", r.stdout)
                self.assertEqual("truth 8_2,9_1\tA 9_1,9_1 (1/2)\tB 9_1,8_2 (2/2)" in r.stdout, name == "open")
                skipped = sw.parent.parent / "cfg2" / "sweep-0000"  # a catalogue-skipped sweep: no calls under either tag
                skipped.mkdir(parents=True)
                (skipped / "truth.json").write_text(json.dumps(truth))
                self.assertIn("not catalogue-skipped", run("mccheck.py", "A", "B", Path(t) / name).stderr)  # crash looks alike
                (skipped / "catalogs").mkdir()
                (skipped / "catalogs" / "skipped.tsv").write_text("id\treason\n" + "".join(f"{x}\tpatched_build\n" for x in "LVMSND"))
                self.assertEqual(run("mccheck.py", "A", "B", Path(t) / name).stdout, r.stdout)
                one = skipped / "bench" / "L0.reseq2.A.tralala_pack"
                one.mkdir(parents=True)
                (one / "calls.tsv").write_text(head)
                self.assertIn("found 0", run("mccheck.py", "A", "B", Path(t) / name).stderr)  # one tag only: hard error
                shutil.rmtree(skipped.parent)
                bad = sw / "bench" / "L0.reseq2.B.tralala_pack" / "calls.tsv"
                for junk in ("s\tL\tCAG,CAA\t9_x,8_2", "s\tL\tCAG,CAA\t9,8_2", "s\tL\tCAA,CAG\t1_9,2_8"):
                    bad.write_text(head + junk + "\n")
                    r = run("mccheck.py", "A", "B", Path(t) / name)
                    self.assertNotEqual(r.returncode, 0, junk)  # bad token, wrong field count, motif order changed
                    self.assertIn("mccheck:", r.stderr)




class RepciGateInside(unittest.TestCase):
    def test_inside_pairs_sorted_and_open_upper(self):
        sys.path.insert(0, str(Path(__file__).parent))
        from repcigate import inside
        self.assertEqual(inside("13-13/22-.", "13/120"), 2)    # open upper end holds a large truth
        self.assertEqual(inside("13-13/22-60", "13/120"), 1)   # closed HPD now must hold it
        self.assertEqual(inside("22-60/13-13", "120,13"), 1)   # order and separator do not matter
        self.assertEqual(inside(".", "13/120"), 0)

    def test_runs_isolated(self):
        r = subprocess.run([sys.executable, "-I", str(Path(__file__).parent / "repcigate.py")],
                           capture_output=True, text=True)
        self.assertIn("repcigate:", r.stdout + r.stderr)  # usage text, not an import error
        self.assertNotIn("ModuleNotFoundError", r.stderr)

    def test_fail_closed_exit_codes(self):
        with tempfile.TemporaryDirectory() as tmp:
            row = lambda rc, ci: {"locus": "L1", "gt": "0/1", "repcn": rc, "repci": ci, "str_band": "normal", "str_zyg": "unaffected"}
            _cell(tmp, "A", [({"L1": "10/11"}, [row("10/11", "10-10/11-11")], {"L1": "PASS"})])
            _cell(tmp, "B", [({"L1": "10/11"}, [row("10/11", "10-10/11-12")], {"L1": "PASS"})])
            _cell(tmp, "H", [({"L1": "10/11"}, [row("10/12", "10-10/12-12")], {"L1": "PASS"})])
            self.assertEqual(run("repcigate.py", "A", "B", tmp).returncode, 0)
            r = run("repcigate.py", "A", "H", tmp)
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertIn("HARD change 1", r.stdout)
            self.assertEqual(run("repcigate.py", "A", "MISSING", tmp).returncode, 2)
            ho = Path(tmp) / "heldout"
            _cell(ho, "A", [({"L1": "10/11"}, [row("10/11", "10-10/11-11")], {"L1": "PASS"})])
            _cell(ho, "B", [({"L1": "10/11"}, [row("10/11", "10-10/11-11")], {"L1": "PASS"})])
            self.assertEqual(run("repcigate.py", "A", "B", ho).returncode, 2)


def _cell(root, tag, sweeps):
    """A synthetic cell: sweeps = [(truth_repcn, calls_rows, vcf_rows)]; calls_rows are dicts of calls.tsv columns."""
    for i, (truth, rows, vcf) in enumerate(sweeps):
        sw = Path(root) / "runs" / "native" / "cfg" / f"sweep-{i:04d}"
        bench = sw / "bench" / f"L0.reseq2.{tag}.tralala_pack"
        bench.mkdir(parents=True)
        (sw / "truth.vcf").write_text("".join(
            f"chr1\t1\t{loc}\tA\t.\t.\tPASS\tTRID={loc}\tREPCN\t{rc}\n" for loc, rc in truth.items()))
        cols = sorted({k for r in rows for k in r})
        (bench / "calls.tsv").write_text("\t".join(cols) + "\n" + "".join("\t".join(r.get(c, ".") for c in cols) + "\n" for r in rows))
        (bench / "calls.vcf").write_text("".join(f"chr1\t1\t{loc}\tA\t.\t.\t{flt}\tTRID={loc}\n" for loc, flt in vcf.items()))


class RefscoreAndCapstep(unittest.TestCase):
    def setUp(self):
        sys.path.insert(0, str(Path(__file__).parent))
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_refscore_counts_off_reference_calls_and_stray_irr(self):
        from refscore import score
        row = lambda al, gt, a="0": {"locus": "RW_neg_x", "chrom": "chr1", "pos": "100", "end": "120", "motifs": "AC",
                                    "al_bp": al, "gt": gt, "anchored_irr": a, "paired_irr": "0"}
        _cell(self.tmp, "T", [({}, [row("20,20", "0/0")], {"RW_neg_x": "PASS"}),
                              ({}, [row("0,20", "1/0", "3")], {"RW_neg_x": "PASS"}),
                              ({}, [row("20,140", "0/1")], {"RW_neg_x": "LowGQ"})])
        c, big = score(self.tmp, "T")
        self.assertEqual((c["rows"], c["off>=1u"], c["off>=1u PASS"], c["long+100bp"], c["long+100bp PASS"]), (3, 2, 1, 1, 0))
        self.assertEqual((c["stray IRR"], c["loci with stray IRR"]), (3, 1))
        self.assertEqual(dict(big), {2: 1})
        self.assertEqual(run("refscore.py", self.tmp, "T").returncode, 0)
        self.assertEqual(run("refscore.py", self.tmp, "MISSING").returncode, 2)

    def test_capstep_flags_a_step_larger_than_the_noise(self):
        from capstep import main
        def ladder(jump):
            sw = []
            for n in (100, 120, 140):
                for e in (-4, -2, 0, 2, 4):
                    call = n + e + (jump if n == 140 else 0)
                    sw.append(({"L": f"20/{n}"}, [{"locus": "L", "repcn": f"20/{call}", "repci": ".", "str_zyg": ".", "str_flags": "."}], {}))
            return sw
        _cell(self.tmp + "/smooth", "T", ladder(0)); _cell(self.tmp + "/step", "T", ladder(40))
        self.assertTrue(main(self.tmp + "/smooth", ["T"])[("L", "T")])
        self.assertFalse(main(self.tmp + "/step", ["T"])[("L", "T")])


class PclassStrip(unittest.TestCase):
    def test_strip_removes_only_the_advisory_token(self):
        sys.path.insert(0, str(Path(__file__).parent))
        from pclass import strip
        row = "chr1\t1\tX\tA\t.\t.\tPASS\tTRID=X\tGT:STR_FLAGS\t0/1:"
        self.assertEqual(strip(row + "CLASS_UNRESOLVED,PARTIAL_CLASS_pure"), row + "CLASS_UNRESOLVED")
        self.assertEqual(strip(row + "PARTIAL_CLASS_zero_AGG"), row + ".")
        self.assertEqual(strip(row + "MOSAIC"), row + "MOSAIC")
        info = "chr1\t1\tX\tA\t.\t.\tPASS\tTRID=X;STR_FLAGS=PARTIAL_CLASS_PURE\tGT\t0/1"
        self.assertEqual(strip(info), "chr1\t1\tX\tA\t.\t.\tPASS\tTRID=X\tGT\t0/1")

    def test_pclass_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            sw = Path(tmp) / "runs/native/cfg/sweep-0000"
            sw.mkdir(parents=True)
            (sw / "truth.json").write_text(json.dumps([{"locus": "X", "haplotype": "X.c1.1", "class": "pure"}]))
            for tag, flags in (("A", "."), ("B", "PARTIAL_CLASS_PURE"), ("BAD", "MOSAIC")):
                b = sw / "bench" / f"L0.reseq2.{tag}.tralala_pack"
                b.mkdir(parents=True)
                (b / "calls.vcf").write_text(f"##fileformat=VCFv4.2\n#CHROM\nchr1\t1\tX\tA\t.\t.\tPASS\tTRID=X\tGT:STR_FLAGS\t0/1:{flags}\n")
            self.assertEqual(run("pclass.py", "A", "B", tmp).returncode, 0)
            self.assertEqual(run("pclass.py", "A", "BAD", tmp).returncode, 1)
            self.assertEqual(run("pclass.py", "A", "MISSING", tmp).returncode, 2)
            ho = Path(tmp) / "mos_ho"
            ho.mkdir()
            self.assertEqual(run("pclass.py", "A", "B", ho).returncode, 2)


class Ghostaff(unittest.TestCase):
    def test_counts_only_affected_calls_at_unsimulated_loci(self):
        sys.path.insert(0, str(Path(__file__).parent))
        from ghostaff import count
        with tempfile.TemporaryDirectory() as tmp:
            sw = Path(tmp) / "runs/native/cfg/sweep-0000"
            (sw / "bench/L0.T.tralala_pack").mkdir(parents=True)
            (sw / "truth.json").write_text(json.dumps([{"locus": "L", "haplotype": "L.c1.1"}]))
            rec = "chr1\t1\t.\tA\t<STR9>\t.\t{}\tTRID={};STR_BAND={};STR_ZYG={}\tGT\t0/1\n"
            (sw / "bench/L0.T.tralala_pack/calls.vcf").write_text("##x\n" + rec.format("PASS", "L", "pathogenic", "affected")
                + rec.format("LowGQ", "G", "normal,pathogenic", "affected") + rec.format("PASS", "H", "normal", "unaffected"))
            n, hit = count(tmp, ["T"])
        self.assertEqual(n["T"], 2)
        self.assertEqual(dict(hit), {("T", "G", "filtered"): 1})


class Cellguard(unittest.TestCase):
    def test_flags_incomplete_runs_missing_reads_and_calls(self):
        sys.path.insert(0, str(Path(__file__).parent))
        from cellguard import gaps
        with tempfile.TemporaryDirectory() as tmp:
            ok, empty = Path(tmp) / "runs/a/c/sweep-0000", Path(tmp) / "runs/a/c/sweep-0001"
            for sw in (ok, empty):
                (sw / "reads").mkdir(parents=True)
                (sw / "truth.json").write_text("[]")
            (ok / "provenance.json").write_text("{}")
            (ok / "reads/L0.bam").write_text("x")
            (ok / "bench/L0.T.tralala_pack").mkdir(parents=True)
            (ok / "bench/L0.T.tralala_pack/calls.vcf").write_text("##x\n")
            n, bad = gaps(tmp, ["T"])
        self.assertEqual(n, 2)
        self.assertEqual(dict(bad), {"incomplete run (no provenance.json)": 1, "no reads": 1, "no calls.vcf for T": 1})


if __name__ == "__main__":
    unittest.main()
