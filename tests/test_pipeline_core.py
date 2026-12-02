"""Topology, state, analysis parsing, execution validation and cleanup tests."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import analysis_pipeline  # noqa: E402
import cleanup_pipeline  # noqa: E402
import md_execution  # noqa: E402
import topology_manager  # noqa: E402
from helpers import build_ligand_itp, build_protein_topology  # noqa: E402
from pipeline_utils import (  # noqa: E402
    PipelineError,
    PipelineState,
    parse_ndx,
    write_ndx,
    xvg_data,
)


class TopologyTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_ligand_itp_rewrite_renames_molecule_and_residue(self) -> None:
        path = build_ligand_itp(self.root / "MOL_GMX.itp", resname="MOL", atoms=5)
        text = topology_manager.rewrite_ligand_itp(path, "LIG")
        self.assertIn("LIG   3", text)          # moleculetype name
        rewritten = Path(self.root / "ligand.itp")
        rewritten.write_text(text)
        atoms = self.parse_atoms(rewritten)
        self.assertTrue(all(atom.resname == "LIG" for atom in atoms))
        self.assertIn("#ifdef POSRES_LIG", text)
        self.assertNotIn("\nMOL   3", text)
        atoms = topology_manager.parse_itp_atoms(path)
        self.assertEqual(len(atoms), 5)
        self.assertAlmostEqual(sum(atom.charge for atom in atoms), -1.0)

    @staticmethod
    def parse_atoms(path: Path):
        return topology_manager.parse_itp_atoms(path)

    def test_topology_integration_is_idempotent_and_validated(self) -> None:
        top_path = build_protein_topology(self.root / "topol.top", protein_atoms=15)
        topology = topology_manager.parse_topology(top_path)
        self.assertEqual(topology.moleculetypes["Protein_chain_A"], 15)
        self.assertEqual(topology.molecules, [("Protein_chain_A", 1)])

        topology.moleculetypes["LIG"] = 5
        topology.moleculetypes["ZN"] = 1
        text, warnings = topology_manager.integrate_topology(
            topology, "LIG", "ligand.itp", {"ZN": 1}, expected_atoms=21
        )
        self.assertIn('#include "ligand.itp"', text)
        self.assertEqual(warnings, [])
        self.assertEqual(text.count("#include \"ligand.itp\""), 1)

        # Re-parsing and re-integrating must not duplicate molecules.
        again = self.root / "topol2.top"
        again.write_text(text)
        parsed = topology_manager.parse_topology(again)
        self.assertEqual(parsed.molecules, [("Protein_chain_A", 1), ("LIG", 1), ("ZN", 1)])
        second, _ = topology_manager.integrate_topology(parsed, "LIG", "ligand.itp", {"ZN": 1})
        self.assertEqual(second.count("#include \"ligand.itp\""), 1)
        self.assertEqual(second.count("\nLIG"), 1)

    def test_atom_count_mismatch_is_rejected(self) -> None:
        top_path = build_protein_topology(self.root / "topol.top", protein_atoms=15)
        topology = topology_manager.parse_topology(top_path)
        topology.moleculetypes["LIG"] = 5
        with self.assertRaises(PipelineError):
            topology_manager.integrate_topology(
                topology, "LIG", "ligand.itp", {}, expected_atoms=999
            )


class StateTests(unittest.TestCase):
    def test_state_roundtrip_and_downstream_reset(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pipeline_state.json"
            state = PipelineState(path, "Complex_01")
            state.record("preprocessing", "completed")
            state.record("production", "completed")
            self.assertTrue(state.is_complete("preprocessing"))

            reloaded = PipelineState(path)
            self.assertEqual(reloaded.complex_name, "Complex_01")
            self.assertTrue(reloaded.is_complete("production"))

            cleared = reloaded.reset_from("production")
            self.assertIn("production", cleared)
            self.assertFalse(reloaded.is_complete("production"))
            self.assertTrue(reloaded.is_complete("preprocessing"))

    def test_failed_stage_records_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            state = PipelineState(Path(tmp) / "s.json", "c")
            state.record("mmgbsa", "failed", "gmx_MMPBSA missing")
            self.assertEqual(state.status("mmgbsa"), "failed")
            self.assertIn("gmx_MMPBSA", state.entry("mmgbsa")["error"])


class XvgAndAnalysisTests(unittest.TestCase):
    def test_xvg_parsing_plain_and_multicolumn(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            plain = Path(tmp) / "plain.xvg"
            plain.write_text("0.0 0.12\n1.0 0.15\n2.0 0.11\n")
            data = xvg_data(plain)
            self.assertEqual(data.n_rows, 3)
            self.assertEqual(data.columns[0], [0.0, 1.0, 2.0])
            self.assertAlmostEqual(data.columns[1][1], 0.15)

            decorated = Path(tmp) / "decorated.xvg"
            decorated.write_text(
                "# comment\n@ title \"test\"\n@    xaxis  label \"Time (ns)\"\n"
                "@    yaxis  label \"RMSD (nm)\"\n&\n0.0 0.10\n1.0 0.20\n"
            )
            data = xvg_data(decorated)
            self.assertEqual(data.title, "test")
            self.assertEqual(data.xlabel, "Time (ns)")
            self.assertEqual(len(data.paired()), 2)

    def test_cluster_populations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            sizes = Path(tmp) / "cluster_sizes.xvg"
            sizes.write_text("70 1\n30 2\n")
            clid = Path(tmp) / "cluster_ids.xvg"
            clid.write_text("0.0 1\n1.0 1\n2.0 2\n")
            populations = analysis_pipeline._cluster_populations(sizes, clid)
            self.assertAlmostEqual(populations[1], 0.70)
            self.assertAlmostEqual(populations[2], 0.30)

    def test_index_writer_and_reader_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "index.ndx"
            write_ndx(path, {"Protein": list(range(1, 13)), "Ligand": [13, 14, 15]})
            groups = dict(parse_ndx(path))
            self.assertEqual(len(groups["Protein"]), 12)
            self.assertEqual(groups["Ligand"], [13, 14, 15])


class ExecutionTests(unittest.TestCase):
    def test_solvent_box_matches_water_model(self) -> None:
        self.assertEqual(md_execution.resolve_solvent_box("tip3p"), "spc216.gro")
        self.assertEqual(md_execution.resolve_solvent_box("spce"), "spc216.gro")
        with self.assertRaises(PipelineError):
            md_execution.resolve_solvent_box("tip4p")
        with self.assertRaises(PipelineError):
            md_execution.resolve_solvent_box("unobtainium")

    def test_stage_validation_requires_completed_run_and_production_structure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("md.tpr", "md.xtc", "md.gro", "final.gro", "md.cpt"):
                (root / name).write_text("dummy data that is long enough to be non-empty")
            (root / "md.log").write_text("Fatal error:\nstep 10: water molecule moved too far\n")
            ok, problems = md_execution.validate_stage("production", root)
            self.assertFalse(ok)
            self.assertTrue(any("mdrun" in problem for problem in problems))

            (root / "md.log").write_text("Finished mdrun on rank 0\n")
            ok, problems = md_execution.validate_stage("production", root)
            self.assertTrue(ok, problems)

            (root / "final.gro").write_text("different structure content")
            ok, problems = md_execution.validate_stage("production", root)
            self.assertFalse(ok)
            self.assertTrue(any("final.gro" in problem for problem in problems))

    def test_missing_artifacts_are_reported(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            missing = md_execution.missing_artifacts("npt", Path(tmp))
            self.assertIn("npt.gro", missing)


class CleanupTests(unittest.TestCase):
    def _populate(self, root: Path, complete: bool = True) -> Path:
        complex_dir = root / "Complex_01"
        analysis = complex_dir / "07_Analysis"
        for folder in ("RMSD", "RMSF", "Ligand_RMSD", "Clustering/representatives",
                       "MMGBSA", "Interaction_Profiling"):
            (analysis / folder).mkdir(parents=True, exist_ok=True)
        for name, content in (
            ("md.tpr", "tpr"), ("md.xtc", "xtc"), ("md_fit.xtc", "fit"),
            ("md.gro", "production structure"), ("final.gro", "production structure"),
            ("topol.top", "[ molecules ]\n"), ("index.ndx", "[ Protein ]\n1 2 3\n"),
        ):
            (complex_dir / name).write_text(content)
        (complex_dir / "em.gro").write_text("equilibration output")
        (complex_dir / "nvt.tpr").write_text("nvt tpr")
        (complex_dir / "nvt.cpt").write_text("nvt checkpoint")
        (complex_dir / "complex_solv.gro").write_text("solvated")
        (complex_dir / "backup.bak").write_text("backup")

        stages = {}
        if complete:
            for stage in cleanup_pipeline.REQUIRED_STAGES:
                stages[stage] = {"status": "completed"}
            for name in ("protein_backbone_rmsd.csv", "protein_ca_rmsd.csv"):
                (analysis / "RMSD" / name).write_text("time_ns,rmsd_nm\n0.0,0.1\n1.0,0.2\n")
            (analysis / "RMSF" / "protein_ca_rmsf.csv").write_text("residue,rmsf_nm\n1,0.1\n2,0.2\n")
            for name in ("ligand_protein_aligned_rmsd.csv", "ligand_internal_rmsd.csv"):
                (analysis / "Ligand_RMSD" / name).write_text("time_ns,rmsd_nm\n0.0,0.1\n1.0,0.2\n")
            (analysis / "Clustering" / "representatives.json").write_text(json.dumps({"clusters": [1]}))
            pdb = analysis / "Clustering" / "representatives" / "cluster_01.pdb"
            pdb.write_text("ATOM      1  CA  ALA A   1       1.000   1.000   1.000  1.00  0.00           C\n" * 5)
            (analysis / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat").write_text(
                "GENERALIZED BORN:\nDELTA TOTAL = -42.31\n"
            )
            (analysis / "Interaction_Profiling" / "interactions_summary.csv").write_text(
                "Interaction_Signature,Frames_Occurred,Percentage\n"
                "hydrogen_bond:ASP134A->LIG1A,50,50.0\n"
            )
            (analysis / "Interaction_Profiling" / "interaction_pairs.csv").write_text(
                "Interaction_Signature\nhydrogen_bond:ASP134A->LIG1A\n"
            )
            (analysis / "analysis_manifest.json").write_text(json.dumps({"files": {}}))
        else:
            for stage in cleanup_pipeline.REQUIRED_STAGES:
                stages[stage] = {"status": "completed"}
            (analysis / "analysis_manifest.json").write_text("{}")
            # RMSD directories exist but are empty: the classic false positive.
            (analysis / "Clustering" / "representatives.json").write_text("{}")
            (analysis / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat").write_text("no results")
            (analysis / "Interaction_Profiling" / "interactions_summary.csv").write_text("sig,frames\n")

        (complex_dir / "pipeline_state.json").write_text(json.dumps({
            "complex": "Complex_01", "stages": stages, "metadata": {},
        }))
        return complex_dir

    def test_empty_analysis_directories_do_not_validate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            complex_dir = self._populate(Path(tmp), complete=False)
            result = cleanup_pipeline.validate_results(complex_dir)
            self.assertFalse(result.ok)
            joined = " | ".join(result.problems)
            self.assertIn("rmsd_backbone has no data rows", joined)
            self.assertIn("no representative complex PDB", joined)
            with self.assertRaises(PipelineError):
                cleanup_pipeline.cleanup(complex_dir)

    def test_cleanup_removes_intermediates_and_keeps_results(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            complex_dir = self._populate(Path(tmp), complete=True)
            summary = cleanup_pipeline.cleanup(complex_dir)
            self.assertGreater(summary["removed_count"], 0)

            for kept in ("md.tpr", "md.xtc", "md_fit.xtc", "md.gro", "final.gro",
                         "topol.top", "index.ndx", "pipeline_state.json"):
                self.assertTrue((complex_dir / kept).is_file(), f"{kept} must be preserved")
            for removed in ("em.gro", "nvt.tpr", "nvt.cpt", "complex_solv.gro", "backup.bak"):
                self.assertFalse((complex_dir / removed).exists(), f"{removed} should be deleted")
            self.assertTrue(
                (complex_dir / "07_Analysis" / "Clustering" / "representatives" / "cluster_01.pdb").is_file()
            )
            self.assertTrue((complex_dir / "07_Analysis" / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat").is_file())
            self.assertTrue((complex_dir / "cleanup_report.json").is_file())

    def test_dry_run_deletes_nothing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            complex_dir = self._populate(Path(tmp), complete=True)
            summary = cleanup_pipeline.cleanup(complex_dir, dry_run=True)
            self.assertGreater(summary["removed_count"], 0)
            self.assertTrue((complex_dir / "em.gro").is_file())


if __name__ == "__main__":
    unittest.main()
