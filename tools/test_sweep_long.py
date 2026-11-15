"""Unit tests for tools/sweep_long.py (strata rules, TOML writer, the shipped spec), no tools needed.

    python3 -I -m unittest discover -s tools
"""
import json
import tempfile
import tomllib
import unittest
from pathlib import Path

import sweep_long

RULES = {"very_long_bp": 3000, "very_long_min_bp": 300, "very_long_packs": [], "skip": []}


def pack(bands, unit="CAG", pid="P"):
    seg = {"id": "body", "kind": "repeat", "length": {"kind": "uniform", "min": 1, "max": 50},
           "chain": {"start": {"U": 1.0}, "transitions": {"U": {"U": 1.0}}, "end_states": ["U"]}}
    return {"id": pid, "segments": [seg], "units": {"U": unit},
            "ranges": {"bands": [dict(zip(("label", "min", "max"), b)) for b in bands]}}


class Strata(unittest.TestCase):
    def test_sca7_like(self):
        p = pack([("normal", 4, 27), ("intermediate", 28, 33), ("reduced_penetrance", 34, 36), ("pathogenic", 37, None)])
        # 1.5 x 37 = 56 CAG = 168 bp, under very_long_min_bp: no very_long
        self.assertEqual(sweep_long.strata(p, RULES), {"normal": 27, "intermediate": 30, "expanded": 56})

    def test_very_long_and_no_pathogenic_band(self):
        p = pack([("normal", 5, 44), ("premutation", 55, 200), ("pathogenic", 201, None)], unit="CGG")
        self.assertEqual(sweep_long.strata(p, RULES)["very_long"], 1000)  # 3000 bp / 3
        q = pack([("normal", 5, 8), ("uncertain", 9, None)])  # last band stands in for pathogenic
        self.assertEqual(sweep_long.strata(q, RULES), {"normal": 8, "expanded": 14})
        self.assertIn("very_long", sweep_long.strata(q, {**RULES, "very_long_packs": ["P"]}))

    def test_no_bands(self):
        self.assertEqual(sweep_long.strata(pack([]), RULES), {})


class Writer(unittest.TestCase):
    def test_inline_round_trips(self):
        v = {"copy": 2, "class": "x", "lengths": {"body": 10}, "fraction": 0.5, "on": True, "l": ["a", 1]}
        self.assertEqual(tomllib.loads(f"v = {sweep_long.inline(v)}")["v"], v)

    def test_seed_is_per_name(self):
        self.assertEqual(sweep_long.case_seed(1, "a"), sweep_long.case_seed(1, "a"))
        self.assertNotEqual(sweep_long.case_seed(1, "a"), sweep_long.case_seed(1, "b"))
        self.assertLess(sweep_long.case_seed(1, "a"), 2 ** 31)

    def test_shipped_spec_writes_valid_toml(self):
        spec = Path(__file__).resolve().parent / "sweeps" / "lr-diverse.toml"
        with tempfile.TemporaryDirectory() as d:
            args = type("A", (), {"spec": spec, "fasta": "/x/hg38.fa", "out": d, "packs": f"{sweep_long.ROOT / 'packs'}:{sweep_long.ROOT / 'packs-region'}"})
            sweep_long.write(args)
            rows = (Path(d) / "cases.tsv").read_text().splitlines()[1:]
            kinds = {r.split("\t")[1] for r in rows}
            self.assertEqual(kinds, {"wgs", "cas9", "amplicon"})
            for r in rows:
                cfg = tomllib.loads((Path(d) / r.split("\t")[0] / "run.toml").read_text())
                self.assertEqual(cfg["reference"]["hg38"]["align"], "genome")
                for loc in cfg["locus"]:
                    p = json.loads(Path(loc["pack"]).read_text())
                    if p["chrom_class"] == "X" and cfg["sample"]["sex"] == "XY":
                        self.assertTrue(all(h["copy"] == 1 for h in loc.get("haplotype", [])), r)


class Scales(unittest.TestCase):
    def test_scaled_keeps_band_and_factor_nearest_one(self):
        # 0.5 and 0.51 both round to 5: 0.51 is nearer 1.0; 0.0 clamps to 1, inside an open [1, ...)
        self.assertEqual(sweep_long.scaled([0.5, 0.51, 1.0, 0.0], 10, 1, None), {0.51: 5, 1.0: 10, 0.0: 1})
        self.assertEqual(sweep_long.scaled([0.96, 1.04, 1.0], 10, 1, None), {1.0: 10})
        self.assertEqual(sweep_long.scaled([2.0, 1.0], 10, 1, 15), {1.0: 10})

    def test_narrow_closed_pathogenic_band(self):
        p = pack([("normal", 5, 30), ("intermediate", 31, 44), ("pathogenic", 45, 60)])
        n, lo, hi = sweep_long.strata_bands(p, RULES)["expanded"]
        self.assertEqual((n, lo, hi), (52, 45, 60))
        kept = sweep_long.scaled([0.5, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5], n, lo, hi)
        self.assertEqual(kept, {0.9: 47, 1.0: 52, 1.1: 57})
        self.assertTrue(all(lo <= m <= hi for m in kept.values()))
        vl = sweep_long.strata_bands(p, {**RULES, "very_long_packs": ["P"]})["very_long"]
        self.assertEqual(vl, (1000, 53, None))  # above the expanded length, open
        self.assertEqual(sweep_long.scaled([0.01, 0.05, 1.0], *vl), {1.0: 1000})

    def test_native_extra_counts(self):
        spec = Path(__file__).resolve().parent / "sweeps" / "lr-native-extra.toml"
        with tempfile.TemporaryDirectory() as d:
            args = type("A", (), {"spec": spec, "fasta": "/x/hg38.fa", "out": d, "packs": f"{sweep_long.ROOT / 'packs'}:{sweep_long.ROOT / 'packs-region'}"})
            sweep_long.write(args)
            rows = [r.split("\t") for r in (Path(d) / "cases.tsv").read_text().splitlines()[1:]]
            geno, loci = {}, {}
            for r in rows:
                geno[(r[1], r[3])] = geno.get((r[1], r[3]), 0) + len(r[2].split(","))
                loci.setdefault((r[1], r[3]), set()).update(r[2].split(","))
                lib = tomllib.loads((Path(d) / r[0] / "run.toml").read_text())["library"][0]
                self.assertEqual(lib["adapters"], ["native_hifi"])
                self.assertEqual(lib["stutter"], {"per_unit": 0.002, "expand_fraction": 0.65})
            self.assertEqual(set(geno), {("amplicon", "very_long"), ("cas9", "normal"), ("cas9", "expanded"),
                                         ("cas9", "very_long")})
            self.assertGreaterEqual(geno[("amplicon", "very_long")], 50)
            self.assertGreaterEqual(len(loci[("amplicon", "very_long")]), 8)
            for st in ("normal", "expanded", "very_long"):
                self.assertGreaterEqual(geno[("cas9", st)], 30, st)


class FlankDeletion(unittest.TestCase):
    def test_flank_indel_cases(self):
        spec = Path(__file__).resolve().parent / "sweeps" / "lr-flank-indel.toml"
        with tempfile.TemporaryDirectory() as d:
            args = type("A", (), {"spec": spec, "fasta": "/x/hg38.fa", "out": d, "packs": f"{sweep_long.ROOT / 'packs'}"})
            sweep_long.write(args)
            rows = [r.split("\t") for r in (Path(d) / "cases.tsv").read_text().splitlines()[1:]]
            self.assertEqual(len(rows), 64)
            self.assertEqual(len({r[2] for r in rows}), 8)
            seen = set()
            for r in rows:
                self.assertIn(r[3], ("expanded", "very_long"))
                cfg = tomllib.loads((Path(d) / r[0] / "run.toml").read_text())
                (h,) = cfg["locus"][0]["haplotype"]
                fd, lib = h["flank_deletion"], cfg["library"][0]
                self.assertEqual(fd["distance"], 30)
                seen.add((fd["side"], fd["length"], lib["adapters"][0], lib["stutter"]["expand_fraction"]))
            self.assertEqual(len(seen), 8)
            self.assertIn(("right", 50, "native_ont", 0.6), seen)


if __name__ == "__main__":
    unittest.main()
