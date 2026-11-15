import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import gate4

HEAD = "run\tbam\tlocus\ttruth_repcn\tal_units\ttruth_al_bp\teh_repcn\n"


class Gate4Test(unittest.TestCase):
    def test_write_and_score(self):
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            (t / "packs" / "A").mkdir(parents=True)
            (t / "packs" / "A" / "pack.json").write_text(json.dumps({"id": "A"}))
            (t / "ad").mkdir()
            (t / "hg38.fa").write_text(">x\nA\n")
            work = t / "w"
            gate4.write(SimpleNamespace(work=work, packs=t / "packs", fasta=t / "hg38.fa", adapters=t / "ad", seed=1))
            self.assertEqual(len((work / "jobs.txt").read_text().splitlines()), 2)
            self.assertIn('error_rate = "0"', (work / "adapters" / "native_perfect_hifi.toml").read_text())
            sr, hifi = work / "runs" / "sr" / "hg38-A-XX-30x", work / "runs" / "hifi" / "hg38-A-XX-20x"
            for d in (sr, hifi):
                d.mkdir(parents=True)
            (sr / "calls.tralala_pack.tsv").write_text(HEAD + "r\tb\tA\t10/30\t.\t30/300\t10/30\n")  # 300 bp: excluded
            (hifi / "calls.tralala_pack.tsv").write_text(HEAD + "r\tb\tA\t10/30\t.\t30/90\t30/11\n")
            passed, failed, excluded = gate4.verdicts(work, "tralala_pack")
            self.assertEqual((len(passed), len(excluded)), (0, 1))
            self.assertEqual(failed, [("hifi", "A", "10/30", "30/11")])
            x = work / "runs" / "sr" / "hg38-DBQD2_XYLT1-XX-30x"  # repeat absent from hg38: excluded, not failed
            x.mkdir()
            (x / "calls.tralala_pack.tsv").write_text(HEAD + "r\tb\tDBQD2_XYLT1\t13/11\t.\t39/33\t.\n")
            passed, failed, excluded = gate4.verdicts(work, "tralala_pack")
            self.assertEqual((len(failed), len(excluded)), (1, 2))


if __name__ == "__main__":
    unittest.main()
