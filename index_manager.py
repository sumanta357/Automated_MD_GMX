#!/usr/bin/env python3
"""Central dynamic index generation and validation.

Every downstream consumer (EM/NVT/NPT, production MD, RMSD, RMSF, ligand RMSD,
clustering and MM/GBSA) reads the *same* index file produced here. Group names
are semantic and are built from real GROMACS atom indices in the final solvated
coordinate file, never from PDB serial numbers or hardcoded ``1 | 13`` masks.

Groups produced
--------------
System, Protein, Protein-H, Backbone, Protein-CA, Ligand, Ligand-H,
Protein_Ligand, Solvent, Ions, and - only when metals are present -
Metal and Protein_Ligand_Metal.

Validation
----------
* every index is inside ``1..n_atoms``;
* protein and ligand groups are non-empty and the ligand heavy-atom count
  matches the preprocessing report when one is available;
* optionally, group sizes are cross-checked against ``gmx make_ndx`` on the
  same structure, so a residue-classification mistake fails loudly instead of
  silently skewing every analysis.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from preprocess_complex import AMINO_ACIDS, COUNTER_IONS, NUCLEIC_ACIDS, WATER_RESIDUES  # noqa: E402
from pipeline_utils import (  # noqa: E402
    PipelineError,
    append_log,
    nonempty_file,
    parse_gro,
    parse_ndx,
    require,
    run,
    utc_now,
    write_json,
    write_ndx,
)

PROTEIN_GROUP = "Protein"
LIGAND_GROUP = "Ligand"
BACKBONE_GROUP = "Backbone"
CA_GROUP = "Protein-CA"
COMPLEX_GROUP_PLAIN = "Protein_Ligand"
COMPLEX_GROUP_METAL = "Protein_Ligand_Metal"
METAL_GROUP = "Metal"

BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}


@dataclass
class MetalSite:
    resname: str
    resseq: int | None = None
    chain: str = ""

    def matches(self, atom) -> bool:
        if atom.resname.upper() != self.resname.upper():
            return False
        if self.resseq is None:
            return True
        return atom.resnum == self.resseq


@dataclass
class IndexBuild:
    groups: dict[str, list[int]] = field(default_factory=dict)
    order: list[str] = field(default_factory=list)
    n_atoms: int = 0
    metal_present: bool = False
    complex_group: str = COMPLEX_GROUP_PLAIN
    metal_sites: list[dict] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    verification: dict = field(default_factory=dict)

    def add(self, name: str, atoms: list[int]) -> None:
        if not atoms:
            return
        if name not in self.groups:
            self.order.append(name)
        self.groups[name] = atoms

    def manifest(self, structure: Path | str) -> dict:
        return {
            "generated": utc_now(),
            "structure": str(structure),
            "n_atoms": self.n_atoms,
            "complex_group": self.complex_group,
            "metal_present": self.metal_present,
            "metal_sites": self.metal_sites,
            "groups": {
                name: {
                    "count": len(self.groups[name]),
                    "first": self.groups[name][0] if self.groups[name] else None,
                    "last": self.groups[name][-1] if self.groups[name] else None,
                }
                for name in self.order
            },
            "warnings": self.warnings,
            "verification": self.verification,
        }


def _is_protein(resname: str) -> bool:
    return resname.upper() in AMINO_ACIDS or resname.upper() in NUCLEIC_ACIDS


def build_groups(
    atoms,
    *,
    ligand_resnames: set[str],
    metal_sites: list[MetalSite] | None = None,
    solvent_resnames: set[str] | None = None,
    expected_ligand_heavy: int | None = None,
) -> IndexBuild:
    """Classify coordinate atoms and build the semantic index groups."""
    ligand_resnames = {name.upper() for name in ligand_resnames}
    solvent_resnames = {name.upper() for name in (solvent_resnames or WATER_RESIDUES)}
    metal_sites = list(metal_sites or [])
    build = IndexBuild(n_atoms=len(atoms))

    protein: list[int] = []
    protein_heavy: list[int] = []
    backbone: list[int] = []
    ca: list[int] = []
    ligand: list[int] = []
    ligand_heavy: list[int] = []
    metal: list[int] = []
    solvent: list[int] = []
    ions: list[int] = []
    unclassified: set[str] = set()

    for atom in atoms:
        resname = atom.resname.upper()
        index = atom.index
        is_heavy = not atom.atomname.upper().startswith("H")
        if resname in ligand_resnames:
            ligand.append(index)
            if is_heavy:
                ligand_heavy.append(index)
            continue
        if _is_protein(resname):
            protein.append(index)
            if is_heavy:
                protein_heavy.append(index)
            if atom.atomname.upper() in BACKBONE_ATOMS:
                backbone.append(index)
            if atom.atomname.upper() == "CA":
                ca.append(index)
            continue
        if any(site.matches(atom) for site in metal_sites):
            metal.append(index)
            continue
        if resname in solvent_resnames:
            solvent.append(index)
            continue
        if resname in COUNTER_IONS:
            ions.append(index)
            continue
        unclassified.add(resname)

    require(bool(protein), "no protein atoms were identified in the coordinate file")
    require(bool(ligand), f"no ligand atoms found for residue name(s) {sorted(ligand_resnames)}")

    if expected_ligand_heavy is not None and len(ligand_heavy) != expected_ligand_heavy:
        raise PipelineError(
            "ligand heavy-atom count mismatch between preprocessing and coordinates: "
            f"expected {expected_ligand_heavy}, found {len(ligand_heavy)}. "
            "The ligand may have lost atoms during topology generation."
        )

    if unclassified:
        build.warnings.append(
            "atoms not assigned to a semantic group (left out of analysis selections): "
            + ", ".join(sorted(unclassified))
        )

    build.add("System", [atom.index for atom in atoms])
    build.add(PROTEIN_GROUP, protein)
    build.add("Protein-H", protein_heavy)
    build.add(BACKBONE_GROUP, backbone)
    build.add(CA_GROUP, ca)
    build.add(LIGAND_GROUP, ligand)
    build.add("Ligand-H", ligand_heavy)
    build.add(COMPLEX_GROUP_PLAIN, sorted(protein + ligand))
    build.add("Solvent", solvent)
    build.add("Ions", ions)
    if metal:
        build.add(METAL_GROUP, metal)
        build.add(COMPLEX_GROUP_METAL, sorted(protein + ligand + metal))
        build.metal_present = True
        build.complex_group = COMPLEX_GROUP_METAL
        build.metal_sites = [
            {"resname": site.resname, "resseq": site.resseq, "chain": site.chain}
            for site in metal_sites
        ]
    if not build.metal_sites:
        build.metal_sites = []
    return build


def validate_build(build: IndexBuild) -> None:
    seen: set[int] = set()
    for name in build.order:
        atoms = build.groups[name]
        require(bool(atoms), f"index group {name!r} is empty")
        require(min(atoms) >= 1, f"index group {name!r} contains an index below 1")
        require(max(atoms) <= build.n_atoms, f"index group {name!r} exceeds {build.n_atoms} atoms")
        require(len(atoms) == len(set(atoms)), f"index group {name!r} contains duplicate indices")
        seen.update(atoms)
    require(COMPLEX_GROUP_PLAIN in build.groups, "Protein_Ligand group was not produced")
    require(not (set(build.groups[PROTEIN_GROUP]) & set(build.groups[LIGAND_GROUP])),
            "protein and ligand groups overlap")


def verify_with_gmx(build: IndexBuild, structure: Path, gmx: str, log: Path | None) -> dict:
    """Compare Protein / Protein-H sizes with ``gmx make_ndx`` on the same file."""
    reference = structure.with_name("make_ndx_reference.ndx")
    result = {"checked": False, "mismatches": []}
    try:
        run([gmx, "make_ndx", "-f", str(structure), "-o", str(reference)],
            cwd=structure.parent, log=log, stdin="q\n")
        groups = dict(parse_ndx(reference))
    except PipelineError as error:
        append_log(log, f"make_ndx verification skipped: {error}")
        result["checked"] = False
        result["error"] = str(error)
        return result
    finally:
        if reference.exists():
            reference.unlink()

    for ours, theirs in ((PROTEIN_GROUP, "Protein"), ("Protein-H", "Protein-H")):
        if theirs not in groups:
            result["mismatches"].append(f"{theirs} missing from make_ndx output")
            continue
        if len(groups[theirs]) != len(build.groups.get(ours, [])):
            result["mismatches"].append(
                f"{ours}: ours {len(build.groups.get(ours, []))} vs make_ndx {len(groups[theirs])}"
            )
    result["checked"] = True
    return result


def resolve_group_numbers(index_path: Path | str) -> dict[str, int]:
    """Map index group names to the 1-based numbers MM/GBSA needs (``-cg``)."""
    groups = parse_ndx(index_path)
    return {name: number for number, (name, _) in enumerate(groups, start=1)}


def complex_group_name(manifest: dict | None, metal_present: bool | None = None) -> str:
    if manifest and manifest.get("complex_group"):
        return str(manifest["complex_group"])
    if metal_present:
        return COMPLEX_GROUP_METAL
    return COMPLEX_GROUP_PLAIN


def build_index(
    structure: Path | str,
    ligand_names: list[str],
    output: Path | str,
    *,
    metal_sites: list[dict] | None = None,
    expected_ligand_heavy: int | None = None,
    gmx: str | None = None,
    log: Path | None = None,
    strict: bool = False,
) -> IndexBuild:
    """Build, validate and write ``index.ndx`` plus its JSON manifest."""
    structure = Path(structure)
    require(nonempty_file(structure), f"structure for index generation is missing: {structure}")
    gro = parse_gro(structure)
    build = build_groups(
        gro.atoms,
        ligand_resnames=set(ligand_names),
        metal_sites=[MetalSite(**site) for site in (metal_sites or [])],
        expected_ligand_heavy=expected_ligand_heavy,
    )
    validate_build(build)

    if gmx:
        build.verification = verify_with_gmx(build, structure, gmx, log)
        if build.verification.get("mismatches"):
            message = "index groups disagree with gmx make_ndx: " + "; ".join(build.verification["mismatches"])
            if strict:
                raise PipelineError(message)
            build.warnings.append(message)

    write_ndx(output, [(name, build.groups[name]) for name in build.order])
    return build


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate and validate GROMACS index groups")
    parser.add_argument("--structure", required=True, help="solvated .gro used by the simulation")
    parser.add_argument("--ligand", required=True, help="ligand residue name(s), comma separated")
    parser.add_argument("--output", required=True, help="index.ndx to write")
    parser.add_argument("--report", default="", help="JSON manifest path (default: next to the index)")
    parser.add_argument("--metal", action="append", default=[],
                        help="metal site as RESNAME:RESSEQ (repeatable); RESNAME alone also accepted")
    parser.add_argument("--expected-ligand-heavy", type=int, default=None)
    parser.add_argument("--gmx", default="gmx", help="gmx executable used for cross-validation")
    parser.add_argument("--skip-gmx-verify", action="store_true")
    parser.add_argument("--strict", action="store_true", help="fail when the gmx cross-check disagrees")
    args = parser.parse_args(argv)

    metal_sites = []
    for token in args.metal:
        parts = token.split(":")
        resname = parts[0].strip().upper()
        resseq = int(parts[1]) if len(parts) > 1 and parts[1].strip() else None
        chain = parts[2] if len(parts) > 2 else ""
        metal_sites.append({"resname": resname, "resseq": resseq, "chain": chain})

    output = Path(args.output).resolve()
    report_path = Path(args.report).resolve() if args.report else output.with_name("index_groups.json")
    log = output.with_name("index_generation.log")

    build = build_index(
        Path(args.structure).resolve(),
        [name for name in args.ligand.split(",") if name.strip()],
        output,
        metal_sites=metal_sites,
        expected_ligand_heavy=args.expected_ligand_heavy,
        gmx=None if args.skip_gmx_verify else args.gmx,
        log=log,
        strict=args.strict,
    )
    write_json(report_path, build.manifest(Path(args.structure).resolve()))
    print(f"wrote {output} with {len(build.order)} groups ({build.n_atoms} atoms)")
    print(f"complex group: {build.complex_group}   metals: {'yes' if build.metal_present else 'no'}")
    for warning in build.warnings:
        print(f"warning: {warning}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2)
