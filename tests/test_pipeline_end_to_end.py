"""End-to-end orchestration test on a synthetic complex.

GROMACS, Open Babel, ACPYPE and gmx_MMPBSA are replaced by ``stub_tools``,
which derive every artifact from the real input structure. The test therefore
proves the wiring - discovery, preprocessing, topology assembly, the stage
sequence with validated restarts, analysis, MM/GBSA plumbing, interaction
profiling, cleanup validation and the summaries - without claiming real
simulation or free-energy numbers.

The interaction profiler is *not* stubbed: it reads the real XTC written by
the stubbed ``mdrun`` with MDAnalysis, so its output is an actual geometric
profile of the synthetic coordinates.
"""

from __future__ import annotations

import csv
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_multi_complex  # noqa: E402
import stub_tools  # noqa: E402
import synthetic_md  # noqa: E402


def _mdanalysis_available() -> bool:
    try:
        import MDAnalysis  # noqa: F401
    except Exception:
        return False
    return True


@unittest.skipUnless(_mdanalysis_available(), "MDAnalysis is not installed")
class EndToEndPipelineTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.input = self.root / "input"
        self.input.mkdir()
        synthetic_md.write_pdb(self.input / "complex1.pdb")
        self.output = self.root / "out"
        self.bin = stub_tools.install(self.root / "bin")
        self.log = self.root / "stub_calls.jsonl"

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _environment(self) -> dict[str, str]:
        env = dict(os.environ)
        env["PATH"] = f"{self.bin}{os.pathsep}{env.get('PATH', '')}"
        env["STUB_LOG"] = str(self.log)
        return env

    def _run(self, *extra: str) -> tuple[int, str]:
        buffer = StringIO()
        with mock.patch.dict(os.environ, {"PATH": self._environment()["PATH"],
                                          "STUB_LOG": str(self.log)}, clear=False):
            with redirect_stdout(buffer):
                code = run_multi_complex.main(
                    ["--input", str(self.input), "--output", str(self.output), *extra]
                )
        return code, buffer.getvalue()

    def test_full_pipeline_completes_with_validated_artifacts(self) -> None:
        code, output = self._run()
        self.assertEqual(code, 0, output)

        complex_dir = self.output / "complex1"
        self.assertTrue((complex_dir / "pipeline_state.json").is_file())
        state = json.loads((complex_dir / "pipeline_state.json").read_text())
        for stage, entry in state["stages"].items():
            self.assertEqual(entry["status"], "completed", f"{stage}: {entry}")

        summary_path = self.output / "Summary" / "All_Complexes_Summary.csv"
        with summary_path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 1)
        role = rows[0]
        self.assertEqual(role["Status"], "completed")
        self.assertEqual(role["Ligand"], "LIG")
        self.assertIn("ZN", role["Metals"])
        self.assertEqual(int(role["Atoms"]), 45)
        self.assertGreaterEqual(int(role["Clusters"]), 1)
        self.assertNotEqual(role["MMGBSA_DELTA_TOTAL"], "")
        self.assertGreater(int(role["Interaction_pairs"]), 0)
        self.assertEqual(role["Failed_stage"], "")

        # Topology and preprocessing evidence.
        report = json.loads((complex_dir / "01_Preprocessing" / "structure_report.json").read_text())
        self.assertEqual(report["ligand"]["heavy_atoms"], 7)
        processed = (complex_dir / "01_Preprocessing" / "processed_complex.pdb").read_text()
        self.assertIn(" LIG ", processed)
        topology = json.loads((complex_dir / "02_Topology" / "topology_report.json").read_text())
        self.assertEqual(topology["atom_counts"]["complex"], 45)
        self.assertEqual(topology["atom_counts"]["ligand"], 7)

        # Index groups are semantic and non-overlapping.
        index_manifest = json.loads((complex_dir / "index_groups.json").read_text())
        self.assertTrue(index_manifest["metal_present"])
        self.assertEqual(index_manifest["complex_group"], "Protein_Ligand_Metal")
        self.assertEqual(index_manifest["groups"]["Ligand"]["count"], 7)
        self.assertEqual(index_manifest["groups"]["Metal"]["count"], 1)

        # Production artifacts survive cleanup; equilibration intermediates do not.
        self.assertTrue((complex_dir / "md.gro").is_file())
        self.assertTrue((complex_dir / "md_fit.xtc").is_file())
        self.assertEqual((complex_dir / "final.gro").read_bytes(),
                         (complex_dir / "md.gro").read_bytes())
        self.assertFalse((complex_dir / "npt.gro").exists())
        self.assertFalse((complex_dir / "em.gro").exists())

        # Clustering representatives are complete complexes from real frames.
        reps_manifest = json.loads(
            (complex_dir / "07_Analysis" / "Clustering" / "representatives.json").read_text()
        )
        self.assertTrue(reps_manifest["metal_included"])
        self.assertTrue(reps_manifest["clusters"])
        for entry in reps_manifest["clusters"]:
            self.assertEqual(entry["atoms"], 45)
            self.assertNotIn("warning", entry)
            self.assertIn("actual trajectory frame", entry["source"])

        # The interaction profile is real geometric output, all types present.
        with (complex_dir / "07_Analysis" / "Interaction_Profiling"
              / "interaction_pairs.csv").open(newline="", encoding="utf-8") as handle:
            interactions = list(csv.DictReader(handle))
        types = {row["Interaction_type"] for row in interactions}
        self.assertEqual(
            types,
            {"hydrogen_bond", "hydrophobic_interaction", "salt_bridge", "pi_stack",
             "metal_complex"},
        )
        self.assertTrue(any("ZN" in row["Interaction_Signature"] for row in interactions))

        # MM/GBSA wiring is exercised and its stub result is labelled as a stub.
        dat = complex_dir / "07_Analysis" / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat"
        self.assertIn("DELTA TOTAL", dat.read_text())
        self.assertIn("not a physics result", dat.read_text())

        # Cleanup validates before deleting and reports what it removed.
        cleanup = json.loads((complex_dir / "cleanup_report.json").read_text())
        self.assertEqual(cleanup["validated"]["production_tpr"], "ok")
        self.assertEqual(cleanup["validated"]["final_is_production"], "ok")
        self.assertGreater(cleanup["removed_count"], 0)
        self.assertTrue((self.output / "Summary" / "reproducibility" /
                         "dependency_versions.json").is_file())

    def test_restart_skips_completed_production(self) -> None:
        code, output = self._run()
        self.assertEqual(code, 0, output)
        md_gro = (self.output / "complex1" / "md.gro").read_bytes()

        code, output = self._run("--dry-run")
        self.assertEqual(code, 0, output)
        self.assertRegex(output, r"production\s+skip \(completed, artifacts valid\)")
        self.assertRegex(output, r"analysis_rmsd\s+skip \(completed, artifacts valid\)")
        self.assertRegex(output, r"analysis_clustering\s+skip \(completed, artifacts valid\)")
        self.assertEqual((self.output / "complex1" / "md.gro").read_bytes(), md_gro)


if __name__ == "__main__":
    unittest.main()
