"""Unit and CLI tests for tools/validate_pack.py.

    python3 -W error -I -m unittest tools/test_validate_pack.py
"""
import copy
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import validate_pack as vp

ROOT = Path(__file__).resolve().parent.parent
SCHEMA = ROOT / "schemas" / "locus-pack.schema.json"
TOY_PACK = ROOT / "fixtures" / "toy" / "toy.pack.json"


def load_toy():
    return json.loads(TOY_PACK.read_text())


class ValidatePackUnitTests(unittest.TestCase):
    def test_toy_pack_passes_semantic_check(self):
        err, warn = vp.check(load_toy())
        self.assertEqual(err, [])
        self.assertEqual(warn, [])

    def test_duplicate_segment_ids_rejected(self):
        pack = load_toy()
        pack["segments"].append(copy.deepcopy(pack["segments"][0]))
        err, _ = vp.check(pack)
        self.assertTrue(any("duplicate segment ids" in e for e in err), err)

    def test_invalid_build_interval_rejected(self):
        pack = load_toy()
        b = next(iter(pack["builds"]))
        pack["builds"][b]["start0"] = pack["builds"][b]["end"]
        err, _ = vp.check(pack)
        self.assertTrue(any("start0 >= end" in e for e in err), err)

    def test_unknown_unit_in_chain_rejected(self):
        pack = load_toy()
        rep = next(s for s in pack["segments"] if s["kind"] == "repeat")
        rep["chain"]["start"]["MISSING_UNIT"] = 0.5
        err, _ = vp.check(pack)
        self.assertTrue(any("MISSING_UNIT" in e and "no unit sequence" in e for e in err), err)

    def test_unreachable_end_state_rejected(self):
        pack = load_toy()
        rep = next(s for s in pack["segments"] if s["kind"] == "repeat")
        first = next(iter(rep["chain"]["start"]))
        pack["units"]["END_ONLY"] = "TTT"
        rep["chain"]["end_states"] = ["END_ONLY"]
        rep["chain"]["transitions"] = {first: {first: 1.0}}
        err, _ = vp.check(pack)
        self.assertTrue(any("no chain of allowed length reaches an end state" in e for e in err), err)

    def test_unreachable_unit_emits_warning_only(self):
        pack = load_toy()
        pack["units"]["EXTRA_UNUSED"] = "GGG"
        err, warn = vp.check(pack)
        self.assertEqual(err, [])
        self.assertTrue(any("EXTRA_UNUSED" in w for w in warn), warn)

    def test_dangling_provenance_key_rejected(self):
        pack = load_toy()
        pack["provenance"]["/does/not/exist"] = {"source": "test"}
        err, _ = vp.check(pack)
        self.assertTrue(any("points at nothing" in e for e in err), err)

    def test_cli_validates_toy_packs_and_rejects_broken_pack(self):
        toy_files = sorted((ROOT / "fixtures" / "toy").glob("*.pack.json"))
        self.assertGreater(len(toy_files), 0)
        ok = subprocess.run(
            [sys.executable, "-W", "error", "-I", str(ROOT / "tools" / "validate_pack.py"),
             str(SCHEMA), *map(str, toy_files)],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(ok.returncode, 0, ok.stdout + ok.stderr)

        broken = load_toy()
        broken["segments"].append(copy.deepcopy(broken["segments"][0]))
        with tempfile.TemporaryDirectory() as td:
            bad_path = Path(td) / "bad.pack.json"
            bad_path.write_text(json.dumps(broken))
            bad = subprocess.run(
                [sys.executable, "-W", "error", "-I", str(ROOT / "tools" / "validate_pack.py"),
                 str(SCHEMA), str(bad_path)],
                capture_output=True, text=True, check=False,
            )
        self.assertEqual(bad.returncode, 1, bad.stdout + bad.stderr)
        self.assertIn("duplicate segment ids", bad.stdout)


if __name__ == "__main__":
    unittest.main()
