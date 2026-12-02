"""Regression tests for the geometric interaction profiler.

These tests need a real MDAnalysis install, because they exercise the actual
trajectory scan rather than a stub: a synthetic protein-ligand-zinc system is
written as ``.gro`` + multi-frame ``.xtc`` and profiled for real. When
MDAnalysis is unavailable the tests are skipped with a clear reason instead of
pretending the profiler works.
"""

from __future__ import annotations

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import interaction_analysis  # noqa: E402
import synthetic_md  # noqa: E402
from pipeline_utils import PipelineError  # noqa: E402


def _mdanalysis_available() -> bool:
    try:
        import MDAnalysis  # noqa: F401
        import numpy  # noqa: F401
    except Exception:
        return False
    return True


@unittest.skipUnless(_mdanalysis_available(), "MDAnalysis is not installed")
class InteractionProfilingTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.paths = synthetic_md.build(self.root, frames=5)
        self.output = self.root / "07_Analysis" / "Interaction_Profiling"

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _config(self, **overrides) -> interaction_analysis.ProfileConfig:
        values = dict(
            structure=self.paths["structure"],
            trajectory=self.paths["trajectory"],
            ligand="LIG",
            output=self.output,
            metals=["ZN"],
            ligand_itp=self.paths["itp"],
            stride=1,
            plot=True,
        )
        values.update(overrides)
        return interaction_analysis.ProfileConfig(**values)

    def _rows(self, name: str) -> list[dict]:
        with (self.output / name).open(newline="", encoding="utf-8") as handle:
            return list(csv.DictReader(handle))

    def test_every_interaction_type_is_detected(self) -> None:
        report = interaction_analysis.profile(self._config())

        self.assertEqual(report["frames_analysed"], 5)

        # The summary table keeps the original notebook layout exactly.
        summary = self._rows("interactions_summary.csv")
        self.assertTrue(summary)
        with (self.output / "interactions_summary.csv").open(newline="", encoding="utf-8") as handle:
            header = next(csv.reader(handle))
        self.assertEqual(header, ["Interaction_Signature", "Frames_Occurred", "Percentage"])

        # The detailed table carries the interaction type as its own column.
        rows = self._rows("interaction_pairs.csv")
        types = {row["Interaction_type"] for row in rows}
        self.assertEqual(
            types,
            {"hydrogen_bond", "hydrophobic_interaction", "salt_bridge", "pi_stack",
             "metal_complex"},
        )
        self.assertGreater(report["n_interacting_pairs"], 0)

        for row in rows:
            percentage = float(row["Percentage"])
            self.assertGreater(percentage, 0.0)
            self.assertLessEqual(percentage, 100.0)
            self.assertEqual(int(row["Total_Frames"]), 5)
            self.assertTrue(row["Interaction_Signature"])

        by_type = {row["Interaction_type"]: row for row in rows}
        self.assertIn("SER", by_type["hydrogen_bond"]["Partner_residue"])
        self.assertEqual(by_type["hydrogen_bond"]["Ligand_atom"], "O1")
        self.assertIn("PHE", by_type["hydrophobic_interaction"]["Partner_residue"])
        self.assertIn("LYS", by_type["salt_bridge"]["Partner_residue"])
        self.assertIn("PHE", by_type["pi_stack"]["Partner_residue"])
        self.assertIn("ZN", by_type["metal_complex"]["Interaction_Signature"])

        # The per-ligand table and the occupancy table keep the legacy layout.
        self.assertTrue((self.output / "LIG_md_interactions.csv").is_file())
        occupancy = self._rows("interaction_occupancy.csv")
        self.assertTrue(occupancy)
        self.assertEqual(
            {row["Interaction_type"] for row in occupancy}, types,
        )

        frame_rows = self._rows("frame_interactions.csv")
        self.assertEqual(len(frame_rows), 5)
        self.assertIn("time_ps", frame_rows[0])

        per_atom = self._rows("interaction_pairs.csv")
        self.assertTrue(per_atom)
        self.assertIn("Mean_distance_nm", per_atom[0])
        self.assertTrue(any(row["Ligand_atom"] == "O1" for row in per_atom))

        # Reports are honest about what this is and what it is not.
        self.assertIn("Geometric interaction profiling", report["caveat"])
        self.assertIn("not binding free energies", report["caveat"])
        text = (self.output / "interaction_report.txt").read_text()
        self.assertIn("Interaction profiling", text)
        self.assertNotIn("DELTA TOTAL", text)
        self.assertTrue((self.output / "interaction_report.json").is_file())
        self.assertTrue((self.output / "interaction_occupancy.png").is_file())

    def test_missing_ligand_is_an_actionable_error(self) -> None:
        with self.assertRaises(PipelineError) as context:
            interaction_analysis.profile(self._config(ligand="XYZ"))
        self.assertIn("XYZ", str(context.exception))

    def test_missing_trajectory_is_reported_by_the_cli(self) -> None:
        missing = self.root / "nope" / "md_fit.xtc"
        code = interaction_analysis.main(
            [
                "--dir", str(self.root),
                "--structure", str(self.paths["structure"]),
                "--xtc", str(missing),
                "--ligand", "LIG",
                "--output", str(self.output),
            ]
        )
        self.assertEqual(code, 3)

    def test_stride_and_frame_limit_are_honoured(self) -> None:
        report = interaction_analysis.profile(
            self._config(stride=2, max_frames=2, plot=False)
        )
        self.assertEqual(report["frames_analysed"], 2)
        self.assertEqual(report["stride"], 2)


if __name__ == "__main__":
    unittest.main()
