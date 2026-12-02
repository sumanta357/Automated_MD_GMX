"""Analysis wiring tests driven by a stub ``gmx`` executable.

GROMACS is not installed in the test environment, so a stub records every
invocation (including the interactive selection piped on stdin) and writes the
files ``analysis_pipeline`` expects. This proves the explicit group selections,
the clustering group choice and the representative extraction/naming without
claiming anything about real MD results.
"""

from __future__ import annotations

import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import analysis_pipeline  # noqa: E402
from pipeline_utils import PipelineError, write_ndx  # noqa: E402

STUB = r'''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path

command = sys.argv[1]
args = sys.argv[2:]

def option(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default

stdin_text = sys.stdin.read().strip()
with open(os.environ["STUB_LOG"], "a") as handle:
    handle.write(json.dumps({"command": command, "args": args, "stdin": stdin_text}) + "\n")

if command == "rms":
    Path(option("-o")).write_text("0.0 0.100\n1.0 0.200\n2.0 0.150\n")
    mol = option("-mol")
    if mol:
        Path(mol).write_text("0.0 0.10 0.20 0.30 0.40 0.50\n1.0 0.11 0.21 0.31 0.41 0.51\n")
elif command == "rmsf":
    Path(option("-o")).write_text("1 0.08\n2 0.12\n3 0.21\n")
elif command == "cluster":
    Path(option("-cl")).write_text("stub trajectory\n")
    Path(option("-clid")).write_text("0.0 1\n1.0 1\n2.0 2\n")
    Path(option("-sz")).write_text("2 1\n1 2\n")
    Path(option("-dist")).write_text("0.05 10\n0.10 4\n")
    Path(option("-g")).write_text("Cluster 1: 2 frames\nCluster 2: 1 frame\n")
elif command == "trjconv":
    target = Path(option("-o"))
    for index in range(2):
        frame = target.with_name(f"{target.stem}{index}{target.suffix}")
        frame.write_text(
            "ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00  0.00           N\n"
            "ATOM      2  CA  ALA A   1       2.000   2.000   2.000  1.00  0.00           C\n"
            "ATOM      3  C1  LIG A 900       3.000   3.000   3.000  1.00  0.00           C\n"
            "ATOM      4  ZN  ZN  A 901       4.000   4.000   4.000  1.00  0.00          ZN\n"
            "END\n"
        )
sys.exit(0)
'''


class AnalysisWiringTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.log = self.root / "stub_calls.jsonl"
        self.gmx = self.root / "gmx_stub"
        self.gmx.write_text(STUB)
        self.gmx.chmod(self.gmx.stat().st_mode | stat.S_IEXEC)

        for name in ("md.tpr", "md_fit.xtc"):
            (self.root / name).write_bytes(b"stub data")
        write_ndx(self.root / "index.ndx", {
            "System": list(range(1, 11)),
            "Protein": [1, 2, 3, 4],
            "Protein-H": [1, 2, 3, 4],
            "Backbone": [1, 2],
            "Protein-CA": [2],
            "Ligand": [5, 6],
            "Ligand-H": [5, 6],
            "Protein_Ligand": [1, 2, 3, 4, 5, 6],
            "Metal": [7],
            "Protein_Ligand_Metal": [1, 2, 3, 4, 5, 6, 7],
        })
        (self.root / "01_Preprocessing").mkdir()
        (self.root / "01_Preprocessing" / "ligand.pdb").write_text(
            "ATOM      1  C1  LIG A 900       1.000   1.000   1.000  1.00  0.00           C\n"
            "ATOM      2  O1  LIG A 900       2.000   2.000   2.000  1.00  0.00           O\n"
        )

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _inputs(self, cluster_group: str = "Protein_Ligand_Metal") -> analysis_pipeline.AnalysisInputs:
        return analysis_pipeline.AnalysisInputs(
            gmx=str(self.gmx),
            tpr=self.root / "md.tpr",
            xtc=self.root / "md_fit.xtc",
            ndx=self.root / "index.ndx",
            ligand="LIG",
            cluster_group=cluster_group,
            complex_group=cluster_group,
            metal_present=cluster_group.endswith("_Metal"),
            make_plots=False,
        )

    def _calls(self) -> list[dict]:
        if not self.log.is_file():
            return []
        return [json.loads(line) for line in self.log.read_text().splitlines()]

    def test_explicit_selections_and_representatives(self) -> None:
        os.environ["STUB_LOG"] = str(self.log)
        manifest = analysis_pipeline.analyse(self._inputs(), self.root / "07_Analysis")

        calls = self._calls()
        rms_selections = [call["stdin"] for call in calls if call["command"] == "rms"]
        self.assertIn("Backbone Backbone", rms_selections)
        self.assertIn("Backbone Protein-CA", rms_selections)
        self.assertIn("Backbone Ligand", rms_selections)
        self.assertIn("Ligand Ligand", rms_selections)
        self.assertTrue(all(selection.strip() for selection in rms_selections),
                        "no GROMACS call may rely on an empty/interactive selection")

        rmsf = [call for call in calls if call["command"] == "rmsf"]
        self.assertEqual(len(rmsf), 1)
        self.assertEqual(rmsf[0]["stdin"], "Protein-CA")

        cluster = [call for call in calls if call["command"] == "cluster"][0]
        self.assertEqual(cluster["stdin"], "Protein_Ligand_Metal")
        self.assertIn("-clid", cluster["args"])

        trjconv = [call for call in calls if call["command"] == "trjconv"][0]
        self.assertEqual(trjconv["stdin"], "Protein_Ligand_Metal", "metals must be part of the pose")
        self.assertIn("-sep", trjconv["args"])

        representatives = sorted((self.root / "07_Analysis" / "Clustering" / "representatives")
                                 .glob("cluster_*.pdb"))
        self.assertEqual([path.name for path in representatives],
                         ["cluster_01.pdb", "cluster_02.pdb"])
        manifest_json = json.loads(
            (self.root / "07_Analysis" / "Clustering" / "representatives.json").read_text()
        )
        self.assertTrue(manifest_json["metal_included"])
        self.assertEqual(len(manifest_json["clusters"]), 2)
        self.assertAlmostEqual(manifest_json["clusters"][0]["population_fraction"], 2 / 3, places=3)
        for entry in manifest_json["clusters"]:
            self.assertIn("actual trajectory frame", entry["source"])
            self.assertEqual(entry["atoms"], 4)

        # CSV tables and the analysis manifest really exist with data rows.
        for relative in (
            "RMSD/protein_backbone_rmsd.csv",
            "RMSD/protein_ca_rmsd.csv",
            "RMSF/protein_ca_rmsf.csv",
            "Ligand_RMSD/ligand_protein_aligned_rmsd.csv",
            "Ligand_RMSD/ligand_internal_rmsd.csv",
        ):
            rows = (self.root / "07_Analysis" / relative).read_text().strip().splitlines()
            self.assertGreaterEqual(len(rows), 3, relative)
        self.assertTrue((self.root / "07_Analysis" / "analysis_manifest.json").is_file())
        self.assertIn("rmsd", manifest.summary)

        per_atom = (self.root / "07_Analysis" / "Ligand_RMSD" / "ligand_per_atom_rmsd.csv").read_text()
        self.assertIn("C1", per_atom)
        self.assertEqual(len(per_atom.strip().splitlines()), 6)  # header + 5 atom columns

    def test_missing_group_fails_with_actionable_message(self) -> None:
        os.environ["STUB_LOG"] = str(self.log)
        write_ndx(self.root / "index.ndx", {
            "System": [1, 2, 3],
            "Protein": [1, 2],
            "Ligand": [3],
        })
        with self.assertRaises(PipelineError) as context:
            analysis_pipeline.analyse(self._inputs("Protein_Ligand"), self.root / "out")
        self.assertIn("Re-run index_manager.py", str(context.exception))
        self.assertEqual(self._calls(), [], "analysis must not start with missing groups")

    def test_clustering_without_metal_uses_plain_complex_group(self) -> None:
        os.environ["STUB_LOG"] = str(self.log)
        analysis_pipeline.analyse(self._inputs("Protein_Ligand"), self.root / "07_Analysis",
                                  only="clustering")
        cluster = [call for call in self._calls() if call["command"] == "cluster"][0]
        self.assertEqual(cluster["stdin"], "Protein_Ligand")
        manifest = json.loads(
            (self.root / "07_Analysis" / "Clustering" / "representatives.json").read_text()
        )
        self.assertFalse(manifest["metal_included"])


if __name__ == "__main__":
    unittest.main()
