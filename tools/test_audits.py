import json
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


if __name__ == "__main__":
    unittest.main()
