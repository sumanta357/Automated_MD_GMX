"""Preprocessing and dynamic index generation tests."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import index_manager  # noqa: E402
from helpers import build_pdb, build_solvated_gro  # noqa: E402
from pipeline_utils import PipelineError, parse_gro, parse_ndx  # noqa: E402

REPO = Path(__file__).resolve().parents[1]


def run_preprocess(pdb: Path, out: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(REPO / "preprocess_complex.py"),
         "--input", str(pdb), "--output", str(out), *extra],
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )


class PreprocessingTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.pdb = build_pdb(self.root / "complex.pdb")
        self.out = self.root / "prep"

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_ligand_is_present_in_processed_complex(self) -> None:
        """Regression: the original code dropped ligand atoms from this file."""
        result = run_preprocess(self.pdb, self.out)
        self.assertEqual(result.returncode, 0, result.stdout)

        processed = (self.out / "processed_complex.pdb").read_text()
        records = [line for line in processed.splitlines() if line.startswith(("ATOM  ", "HETATM"))]
        ligand_records = [line for line in records if line[17:20].strip() == "LIG"]
        self.assertEqual(len(ligand_records), 5)
        self.assertIn("CONECT", processed, "ligand connectivity must be carried into the complex")
        self.assertIn("ZN", {line[17:20].strip() for line in records}, "metals stay in the complex")
        self.assertNotIn("HOH", {line[17:20].strip() for line in records}, "waters are removed")

        receptor = (self.out / "receptor.pdb").read_text()
        receptor_resnames = {line[17:20].strip() for line in receptor.splitlines()
                             if line.startswith(("ATOM  ", "HETATM"))}
        self.assertEqual(receptor_resnames, {"ALA", "GLY", "SER"})
        self.assertNotIn("ZN", receptor_resnames, "metals must not be fed to pdb2gmx")

        ligand = (self.out / "ligand.pdb").read_text()
        self.assertEqual(
            sum(1 for line in ligand.splitlines() if line.startswith(("ATOM  ", "HETATM"))), 5
        )
        self.assertIn("CONECT", ligand)

        report = json.loads((self.out / "structure_report.json").read_text())
        self.assertEqual(report["ligand"]["heavy_atoms"], 5)
        self.assertEqual(report["ligand"]["connectivity_source"], "pdb_conect")
        self.assertEqual([metal["resname"] for metal in report["metals"]], ["ZN"])
        self.assertIn("SO4", [item["resname"] for item in report["additives"]])
        self.assertEqual(report["waters_removed"], 1)

        atom_map = (self.out / "ligand_atom_map.csv").read_text().strip().splitlines()
        self.assertEqual(len(atom_map), 6)  # header + 5 atoms

    def test_counter_ions_are_kept_out_of_the_simulated_complex(self) -> None:
        """Regression: counter ions were written into metals.pdb/processed_complex.pdb.

        That made the assembled complex one atom larger than the topology
        described, and grompp then rejected it. Legends are re-added by genion,
        so the preprocessing outputs must contain metals only.
        """
        import synthetic_md

        source = synthetic_md.write_pdb(self.root / "counter.pdb")
        out = self.root / "prep_counter"
        result = run_preprocess(source, out, "--ligand-name", "LIG")
        self.assertEqual(result.returncode, 0, result.stdout)

        def resnames(name: str) -> list[str]:
            return [line[17:20].strip() for line in (out / name).read_text().splitlines()
                    if line.startswith(("ATOM  ", "HETATM"))]

        self.assertEqual(resnames("metals.pdb"), ["ZN"])
        self.assertEqual(resnames("counter_ions.pdb"), ["NA"])
        self.assertNotIn("NA", resnames("processed_complex.pdb"))
        self.assertNotIn("NA", resnames("receptor.pdb"))
        self.assertEqual(len(resnames("processed_complex.pdb")), 45)
        report = json.loads((out / "structure_report.json").read_text())
        self.assertEqual(report["counter_ions"], ["NA"])
        self.assertEqual([metal["resname"] for metal in report["metals"]], ["ZN"])

    def test_ambiguous_ligand_requires_explicit_choice(self) -> None:
        ambiguous = build_pdb(self.root / "ambiguous.pdb", second_ligand=True)
        result = run_preprocess(ambiguous, self.root / "prep2")
        self.assertEqual(result.returncode, 2)
        self.assertIn("Ambiguous ligand", result.stdout)
        self.assertIn("ABC", result.stdout)

    def test_explicit_ligand_spec_resolves_ambiguity(self) -> None:
        ambiguous = build_pdb(self.root / "ambiguous.pdb", second_ligand=True)
        result = run_preprocess(ambiguous, self.root / "prep3", "--ligand-residue", "UNL")
        self.assertEqual(result.returncode, 0, result.stdout)
        report = json.loads((self.root / "prep3" / "structure_report.json").read_text())
        self.assertEqual(report["ligand"]["residues"][0]["resname"], "UNL")

    def test_wrong_ligand_spec_fails_loudly(self) -> None:
        result = run_preprocess(self.pdb, self.root / "prep4", "--ligand-residue", "XYZ")
        self.assertEqual(result.returncode, 2)
        self.assertIn("matched no residue", result.stdout)

    def test_altlocs_keep_one_conformer(self) -> None:
        altloc_pdb = build_pdb(self.root / "altloc.pdb", altloc=True)
        result = run_preprocess(altloc_pdb, self.root / "prep5")
        self.assertEqual(result.returncode, 0, result.stdout)
        receptor = (self.root / "prep5" / "receptor.pdb").read_text().splitlines()
        alanine_cb = [line for line in receptor
                      if line.startswith("ATOM") and line[17:20].strip() == "ALA" and line[12:16].strip() == "CB"]
        self.assertEqual(len(alanine_cb), 1, "only one alternate conformation may survive")
        self.assertEqual(alanine_cb[0][16], "A", "the highest-occupancy alternate wins")
        report = json.loads((self.root / "prep5" / "structure_report.json").read_text())
        self.assertEqual(len(report["alternate_locations"]), 1)


class IndexManagerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.gro = build_solvated_gro(self.root / "solvated.gro")

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_groups_are_semantic_and_complete(self) -> None:
        build = index_manager.build_index(
            self.gro, ["LIG"], self.root / "index.ndx",
            metal_sites=[{"resname": "ZN", "resseq": None, "chain": "A"}],
            expected_ligand_heavy=5,
        )
        groups = build.groups
        n_atoms = len(parse_gro(self.gro).atoms)
        self.assertEqual(len(groups["System"]), n_atoms)
        self.assertEqual(len(groups["Ligand"]), 5)
        self.assertEqual(len(groups["Ligand-H"]), 5)
        self.assertEqual(len(groups["Metal"]), 1)
        self.assertEqual(build.complex_group, index_manager.COMPLEX_GROUP_METAL)
        self.assertEqual(
            set(groups["Protein_Ligand_Metal"]),
            set(groups["Protein"]) | set(groups["Ligand"]) | set(groups["Metal"]),
        )
        self.assertEqual(len(groups["Backbone"]), 3 * 4)  # N, CA, C, O per residue
        self.assertEqual(len(groups["Protein-CA"]), 3)
        self.assertNotIn(1, groups["Ligand"])
        # sodium is a counter ion, not a coordinating metal
        self.assertIn("Ions", groups)
        self.assertEqual(len(groups["Ions"]), 1)

        written = dict(parse_ndx(self.root / "index.ndx"))
        self.assertEqual(written["Ligand"], groups["Ligand"])
        manifest = build.manifest(self.gro)
        self.assertTrue(manifest["metal_present"])
        self.assertEqual(manifest["complex_group"], "Protein_Ligand_Metal")

    def test_without_metal_uses_plain_complex_group(self) -> None:
        build = index_manager.build_index(
            self.gro, ["LIG"], self.root / "index2.ndx", expected_ligand_heavy=5
        )
        self.assertFalse(build.metal_present)
        self.assertEqual(build.complex_group, "Protein_Ligand")
        self.assertNotIn("Protein_Ligand_Metal", build.groups)
        self.assertNotIn("Metal", build.groups)

    def test_ligand_atom_mismatch_fails(self) -> None:
        with self.assertRaises(PipelineError):
            index_manager.build_index(
                self.gro, ["LIG"], self.root / "index3.ndx", expected_ligand_heavy=99
            )

    def test_missing_ligand_fails(self) -> None:
        with self.assertRaises(PipelineError):
            index_manager.build_index(self.gro, ["XYZ"], self.root / "index4.ndx")

    def test_group_numbers_for_mmgbsa(self) -> None:
        index_manager.build_index(self.gro, ["LIG"], self.root / "index5.ndx")
        numbers = index_manager.resolve_group_numbers(self.root / "index5.ndx")
        self.assertEqual(numbers["Protein"], 2)
        self.assertEqual(numbers["Ligand"], numbers["Protein"] + 4)


if __name__ == "__main__":
    unittest.main()
