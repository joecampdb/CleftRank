"""Black-box acceptance checks for an installed CleftRank command."""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sysconfig
import tempfile
import unittest


DATA = Path(__file__).resolve().parent / "data"


class CleftRankCLITest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scripts = Path(sysconfig.get_path("scripts"))
        cls.cli = scripts / ("cleftrank.exe" if os.name == "nt" else "cleftrank")
        if not cls.cli.is_file():
            raise RuntimeError("Install CleftRank into the test interpreter's environment first.")

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.work = Path(directory.name)

    def run_cli(self, *args):
        return subprocess.run(
            [str(self.cli), "predict", *(str(arg) for arg in args)],
            cwd=self.work, capture_output=True, text=True, encoding="utf-8",
            timeout=180, check=False,
        )

    def test_frozen_multichain_result_from_coordinates(self):
        structure = self.work / "anonymous.cif"
        shutil.copyfile(DATA / "1ZM0.cif", structure)
        result = self.run_cli(structure)
        self.assertEqual(result.returncode, 0, result.stderr)
        actual = json.loads(result.stdout)["pockets"]
        expected = json.loads((DATA / "1ZM0.expected.json").read_text(encoding="utf-8"))
        self.assertEqual(len(actual), len(expected))
        for pocket, reference in zip(actual, expected, strict=True):
            for field in ("rank", "source", "sourceRank"):
                self.assertEqual(pocket[field], reference[field])
            self.assertCountEqual(pocket["residues"], reference["residues"])
            self.assertAlmostEqual(pocket["score"], reference["score"], delta=1e-5)
            self.assertEqual(len(pocket["center"]), 3)
            for value, ref in zip(pocket["center"], reference["center"], strict=True):
                self.assertAlmostEqual(value, ref, delta=1e-3)

    def test_previously_unseen_apo_structure_to_file(self):
        structure = self.work / "own-protein.cif"
        shutil.copyfile(DATA / "1R2D.cif", structure)
        output = self.work / "predictions.json"
        result = self.run_cli(structure, "--output", output)
        self.assertEqual(result.returncode, 0, result.stderr)
        pockets = json.loads(output.read_text(encoding="utf-8"))["pockets"]
        self.assertEqual([p["rank"] for p in pockets], [1, 2, 3])
        boundaries = set()
        for pocket in pockets:
            self.assertIn(pocket["source"], ("lacuna", "geometry"))
            self.assertGreaterEqual(pocket["sourceRank"], 1)
            self.assertTrue(math.isfinite(pocket["score"]))
            self.assertEqual(len(pocket["center"]), 3)
            self.assertTrue(all(math.isfinite(x) for x in pocket["center"]))
            self.assertTrue(pocket["residues"])
            for residue in pocket["residues"]:
                self.assertRegex(residue, r"^A_-?\d+$")
            boundaries.add(frozenset(pocket["residues"]))
        self.assertEqual(len(boundaries), 3)

    def test_valid_structure_with_no_candidates(self):
        result = self.run_cli(DATA / "1BK2.cif")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["pockets"], [])

    def test_invalid_inputs_leave_previous_output_intact(self):
        destination = self.work / "predictions.json"
        previous = b'{"previous": true}\n'
        destination.write_bytes(previous)
        for contents in ("", "this is not a CIF\n", "data_empty\n_entry.id empty\n"):
            with self.subTest(contents=contents):
                structure = self.work / "invalid.cif"
                structure.write_text(contents, encoding="utf-8")
                result = self.run_cli(structure, "-o", destination)
                self.assertNotEqual(result.returncode, 0)
                self.assertTrue(result.stderr.strip())
                self.assertEqual(destination.read_bytes(), previous)


if __name__ == "__main__":
    unittest.main()
