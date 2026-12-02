#!/usr/bin/env python3
"""Ligand parameterisation, topology integration and validation.

Responsibilities
----------------
1. Build the protein topology with ``gmx pdb2gmx`` (methodology preserved from
   ``MD_Setup_Protein-Ligand_SK_MOD.sh``; only the settings are parameterised).
2. Parameterise the ligand with Open Babel + ACPYPE/GAFF2 from a validated
   SDF/MOL2 reference when one is supplied, otherwise from the deposited
   ``CONECT`` records - and say clearly which one was used.
3. Assemble the protein + ligand + metal complex and integrate the ligand and
   ion molecules into ``topol.top`` by parsing it, not by blind string
   replacement.
4. Validate: ligand atom count against the topology, ligand net charge,
   molecule/atom totals against the coordinate file, and a real ``gmx grompp``
   pass without warning suppression.

Nothing here guesses chemistry. Missing metal parameters, a charge mismatch or
an unparameterisable ligand are reported as failures with an actionable
message rather than being papered over.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_utils import (  # noqa: E402
    PipelineError,
    append_log,
    nonempty_file,
    parse_gro,
    read_json,
    require,
    run,
    tail,
    utc_now,
    write_json,
)

LIGAND_ITP = "ligand.itp"
LIGAND_GRO = "ligand.gro"
LIGAND_POSRE = "posre_ligand.itp"


# --------------------------------------------------------------------------
# Minimal GROMACS topology model
# --------------------------------------------------------------------------

@dataclass
class ItpAtom:
    nr: int
    atom_type: str
    resnr: int
    resname: str
    atom: str
    cgnr: int
    charge: float
    mass: float


@dataclass
class Topology:
    """Parsed view of the parts of ``topol.top`` the pipeline needs."""

    path: Path
    lines: list[str] = field(default_factory=list)
    moleculetypes: dict[str, int] = field(default_factory=dict)   # name -> atom count
    molecules: list[tuple[str, int]] = field(default_factory=list)
    includes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


_INCLUDE_RE = re.compile(r'^\s*#include\s+"([^"]+)"')
_MOLECULETYPE_RE = re.compile(r"^\s*\[\s*moleculetype\s*\]", re.IGNORECASE)
_MOLECULES_RE = re.compile(r"^\s*\[\s*molecules\s*\]", re.IGNORECASE)
_SECTION_RE = re.compile(r"^\s*\[")
_ATOMS_RE = re.compile(r"^\s*\[\s*atoms\s*\]", re.IGNORECASE)


def _is_comment_or_blank(line: str) -> bool:
    stripped = line.strip()
    return not stripped or stripped.startswith(";")


def parse_itp_atoms(path: Path) -> list[ItpAtom]:
    """Read the ``[ atoms ]`` block of an .itp/.top file."""
    atoms: list[ItpAtom] = []
    inside = False
    for line in Path(path).read_text(errors="replace").splitlines():
        if _is_comment_or_blank(line):
            continue
        if _SECTION_RE.match(line):
            inside = bool(_ATOMS_RE.match(line))
            continue
        if not inside:
            continue
        parts = line.split()
        if len(parts) < 7:
            continue
        try:
            atoms.append(
                ItpAtom(
                    nr=int(parts[0]),
                    atom_type=parts[1],
                    resnr=int(parts[2]),
                    resname=parts[3],
                    atom=parts[4],
                    cgnr=int(parts[5]),
                    charge=float(parts[6]),
                    mass=float(parts[7]) if len(parts) > 7 else 0.0,
                )
            )
        except ValueError:
            continue
    return atoms


def parse_topology(path: Path, seen: set[Path] | None = None) -> Topology:
    """Parse moleculetypes (including ``#include``d files) and ``[ molecules ]``."""
    path = Path(path)
    top = Topology(path=path)
    top.lines = path.read_text(errors="replace").splitlines()
    seen = seen or set()

    def walk(current: Path) -> None:
        resolved = current.resolve()
        if resolved in seen or not resolved.is_file():
            return
        seen.add(resolved)
        lines = resolved.read_text(errors="replace").splitlines()
        section = ""
        pending_moleculetype = None
        for line in lines:
            if _is_comment_or_blank(line):
                continue
            include = _INCLUDE_RE.match(line)
            if include:
                target = (resolved.parent / include.group(1)).resolve()
                top.includes.append(include.group(1))
                if target.is_file():
                    walk(target)
                continue
            if _SECTION_RE.match(line):
                section = line.strip().strip("[]").strip().lower()
                continue
            if section == "moleculetype" and current == path.resolve():
                parts = line.split()
                if parts:
                    pending_moleculetype = parts[0]
            elif section == "atoms" and pending_moleculetype and current == path.resolve():
                parts = line.split()
                if parts:
                    top.moleculetypes[pending_moleculetype] = top.moleculetypes.get(pending_moleculetype, 0) + 1
        # Included files also contribute moleculetypes (ion parameters etc.)
        if current != path.resolve():
            section = ""
            pending_moleculetype = None
            for line in lines:
                if _is_comment_or_blank(line):
                    continue
                if _INCLUDE_RE.match(line):
                    continue
                if _SECTION_RE.match(line):
                    section = line.strip().strip("[]").strip().lower()
                    continue
                if section == "moleculetype":
                    parts = line.split()
                    if parts:
                        pending_moleculetype = parts[0]
                elif section == "atoms" and pending_moleculetype:
                    parts = line.split()
                    if parts:
                        top.moleculetypes[pending_moleculetype] = (
                            top.moleculetypes.get(pending_moleculetype, 0) + 1
                        )

    walk(path)

    # [ molecules ] from the authoritative file only
    section = ""
    for line in top.lines:
        if _is_comment_or_blank(line):
            continue
        if _SECTION_RE.match(line):
            section = line.strip().strip("[]").strip().lower()
            continue
        if section != "molecules":
            continue
        if _INCLUDE_RE.match(line):
            continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                top.molecules.append((parts[0], int(parts[1])))
            except ValueError:
                continue
    return top


# --------------------------------------------------------------------------
# Ligand parameterisation
# --------------------------------------------------------------------------

@dataclass
class LigandParameters:
    itp: Path
    gro: Path
    posre: Path | None
    pdb: Path
    atom_count: int = 0
    total_charge: float = 0.0
    source: str = ""
    connectivity_source: str = ""


def _obabel_convert(obabel: str, source: Path, target: Path, log: Path) -> None:
    input_format = source.suffix.lstrip(".").lower()
    run([obabel, f"-i{input_format}", str(source), "-omol", "-O", str(target)], log=log)
    require(nonempty_file(target, 50), f"Open Babel did not produce {target}")


def parameterize_ligand(
    prep_dir: Path,
    out_dir: Path,
    ligand_name: str,
    *,
    reference: Path | None = None,
    charge: int | None = None,
    obabel: str = "obabel",
    acpype: str = "acpype",
    gaff: str = "gaff2",
    log: Path,
    keep_intermediates: bool = True,
) -> LigandParameters:
    """Create ``ligand.itp``/``ligand.gro`` with ACPYPE, then validate charges."""
    out_dir.mkdir(parents=True, exist_ok=True)
    prep_dir = Path(prep_dir)
    ligand_pdb = prep_dir / "ligand.pdb"
    require(nonempty_file(ligand_pdb), f"ligand PDB missing: {ligand_pdb}")

    if reference is not None:
        reference = Path(reference)
        require(reference.is_file(), f"ligand reference not found: {reference}")
        if reference.suffix.lower() not in {".sdf", ".mol2", ".mol", ".mol", ".pdb"}:
            raise PipelineError(
                f"unsupported ligand reference format {reference.suffix!r}; use SDF, MOL2, MOL or PDB"
            )
        source_structure = out_dir / ("ligand_reference" + reference.suffix.lower())
        shutil.copy2(reference, source_structure)
        connectivity_source = f"reference:{reference.name}"
    else:
        source_structure = ligand_pdb
        connectivity_source = "pdb_conect"

    mol = out_dir / "ligand.mol"
    _obabel_convert(obabel, source_structure, mol, log)

    acpype_cmd = [acpype, "-i", str(mol), "-a", gaff, "-b", ligand_name]
    if charge is not None:
        acpype_cmd += ["-n", str(charge)]
    run(acpype_cmd, cwd=out_dir, log=log)

    candidates = [p for p in out_dir.rglob("*.acpype") if p.is_dir()]
    require(bool(candidates), "ACPYPE produced no .acpype directory; inspect the log")
    acpype_dir = sorted(candidates)[0]

    itp = _first_matching(acpype_dir, [f"{ligand_name}_GMX.itp", "*_GMX.itp"])
    gro = _first_matching(acpype_dir, [f"{ligand_name}_GMX.gro", "*_GMX.gro"])
    pdb = _first_matching(acpype_dir, [f"{ligand_name}_NEW.pdb", "*_NEW.pdb"])
    posre = _first_matching(acpype_dir, [f"posre_{ligand_name}.itp", "posre_*.itp"], required=False)
    for path, what in ((itp, "ligand itp"), (gro, "ligand gro"), (pdb, "ligand pdb")):
        require(nonempty_file(path), f"ACPYPE output missing ({what}) in {acpype_dir}")

    posre_target = None
    if posre and posre.is_file():
        posre_target = out_dir / LIGAND_POSRE
        posre_target.write_text(posre.read_text())

    # Rename the molecule and residue to the pipeline's ligand name so that the
    # index, analysis and MM/GBSA all agree, without string-replacing content.
    # The POSRES include is only added when the restraint file really exists.
    rewritten = rewrite_ligand_itp(itp, ligand_name, include_posre=posre_target is not None)
    target_itp = out_dir / LIGAND_ITP
    target_itp.write_text(rewritten)
    target_gro = out_dir / LIGAND_GRO
    target_gro.write_text(rewrite_gro_resnames(gro, ligand_name))
    target_pdb = out_dir / "ligand_parameterised.pdb"
    target_pdb.write_text(rewrite_pdb_resnames(pdb, ligand_name))

    atoms = parse_itp_atoms(target_itp)
    require(bool(atoms), f"{target_itp}: no atoms found in the ligand topology")
    total_charge = sum(atom.charge for atom in atoms)
    if charge is not None and abs(total_charge - charge) > 0.02:
        raise PipelineError(
            f"ligand topology charge {total_charge:+.3f} does not match the requested {charge:+d}. "
            "Check the protonation state or supply a validated reference structure."
        )

    ligand_gro_atoms = parse_gro(target_gro).atoms
    require(
        len(ligand_gro_atoms) == len(atoms),
        f"ligand atom count mismatch: topology {len(atoms)} vs coordinates {len(ligand_gro_atoms)}",
    )

    if not keep_intermediates and acpype_dir.is_dir():
        shutil.rmtree(acpype_dir, ignore_errors=True)

    return LigandParameters(
        itp=target_itp,
        gro=target_gro,
        posre=posre_target,
        pdb=target_pdb,
        atom_count=len(atoms),
        total_charge=total_charge,
        source=str(mol),
        connectivity_source=connectivity_source,
    )


def _first_matching(directory: Path, patterns: list[str], required: bool = True) -> Path | None:
    for pattern in patterns:
        matches = sorted(directory.glob(pattern))
        if matches:
            return matches[0]
    if required:
        raise PipelineError(f"none of {patterns} found in {directory}")
    return None


def rewrite_ligand_itp(path: Path, ligand_name: str, include_posre: bool = True) -> str:
    """Rename the moleculetype and the residue column of the ``[ atoms ]`` block."""
    lines = Path(path).read_text(errors="replace").splitlines()
    output: list[str] = []
    section = ""
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("["):
            section = stripped.strip("[]").strip().lower()
            output.append(line)
            continue
        if not stripped or stripped.startswith(";"):
            output.append(line)
            continue
        parts = stripped.split()
        if section == "moleculetype" and len(parts) >= 2:
            parts[0] = ligand_name
            output.append("   ".join(parts))
        elif section == "atoms" and len(parts) >= 7:
            parts[3] = ligand_name
            output.append(" ".join(parts))
        else:
            output.append(line)

    text = "\n".join(output).rstrip() + "\n"
    if include_posre and "#ifdef POSRES_LIG" not in text:
        text += (
            "\n; Ligand position restraints (included only when POSRES_LIG is defined)\n"
            "#ifdef POSRES_LIG\n"
            f'#include "{LIGAND_POSRE}"\n'
            "#endif\n"
        )
    return text


def rewrite_gro_resnames(path: Path, ligand_name: str) -> str:
    gro = parse_gro(path)
    lines = [gro.title, str(len(gro.atoms))]
    for atom in gro.atoms:
        line = atom.raw
        line = f"{line[:5]}{ligand_name:>5}{line[10:]}"
        lines.append(line)
    lines.append(gro.box or "   0.00000   0.00000   0.00000")
    return "\n".join(lines) + "\n"


def rewrite_pdb_resnames(path: Path, ligand_name: str) -> str:
    output: list[str] = []
    for line in Path(path).read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            output.append(f"{line[:17]}{ligand_name:>3}{line[20:]}")
        elif line.startswith("END"):
            continue
        else:
            output.append(line)
    output.append("END")
    return "\n".join(output) + "\n"


# --------------------------------------------------------------------------
# Protein topology and complex assembly
# --------------------------------------------------------------------------

def run_pdb2gmx(
    receptor_pdb: Path,
    out_dir: Path,
    *,
    gmx: str,
    forcefield: str,
    water: str,
    log: Path,
    stdin: str = "1\n",
) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    output_pdb = out_dir / "receptor_GMX.pdb"
    topology = out_dir / "topol.top"
    run(
        [gmx, "pdb2gmx", "-f", str(receptor_pdb), "-o", str(output_pdb),
         "-p", str(topology), "-water", water, "-ff", forcefield,
         "-ignh", "-ss", "-merge", "all"],
        cwd=out_dir,
        log=log,
        stdin=stdin,
    )
    require(nonempty_file(output_pdb), "pdb2gmx produced no receptor structure")
    require(nonempty_file(topology), "pdb2gmx produced no topology")
    return output_pdb, topology


def assemble_complex(
    receptor_gmx: Path,
    ligand_pdb: Path,
    metal_pdb: Path | None,
    output_dir: Path,
    gmx: str,
    log: Path,
) -> tuple[Path, Path]:
    """Concatenate protein + ligand (+ metals) into complex.pdb and complex.gro."""
    output_dir.mkdir(parents=True, exist_ok=True)
    records: list[str] = [
        line for line in receptor_gmx.read_text(errors="replace").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    require(bool(records), f"{receptor_gmx}: no protein atoms")
    ligand_records = [
        line for line in ligand_pdb.read_text(errors="replace").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    require(bool(ligand_records), f"{ligand_pdb}: no ligand atoms")
    records += ligand_records
    if metal_pdb is not None and metal_pdb.is_file():
        metal_records = [
            line for line in metal_pdb.read_text(errors="replace").splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
        records += metal_records

    complex_pdb = output_dir / "complex.pdb"
    complex_pdb.write_text("\n".join(records) + "\nEND\n")
    complex_gro = output_dir / "complex.gro"
    run([gmx, "editconf", "-f", str(complex_pdb), "-o", str(complex_gro)],
        cwd=output_dir, log=log)
    require(nonempty_file(complex_gro), "editconf produced no complex.gro")
    return complex_pdb, complex_gro


def integrate_topology(
    topology: Topology,
    ligand_name: str,
    ligand_itp_name: str,
    metal_counts: dict[str, int],
    expected_atoms: int | None = None,
) -> tuple[str, list[str]]:
    """Insert the ligand include and molecule counts into ``topol.top``."""
    lines = list(topology.lines)
    warnings: list[str] = []
    include_line = f'#include "{ligand_itp_name}"'

    if include_line not in "\n".join(lines):
        # Insert before [ system ] (and therefore after every conditional block)
        # so the ligand topology can never end up inside an #ifdef POSRES guard.
        insert_at = None
        for index, line in enumerate(lines):
            if re.match(r"^\s*\[\s*system\s*\]", line, re.IGNORECASE):
                insert_at = index
                break
        if insert_at is None:
            for index, line in enumerate(lines):
                if line.strip().startswith("#include"):
                    insert_at = index + 1
            insert_at = insert_at if insert_at is not None else 0
        lines.insert(insert_at, include_line)
        lines.insert(insert_at + 1, "")

    # Rebuild the [ molecules ] section from the parsed molecules so repeated
    # runs are idempotent.
    molecules = [(name, count) for name, count in topology.molecules if name not in (ligand_name, *metal_counts)]
    molecules.append((ligand_name, 1))
    for name, count in metal_counts.items():
        if count:
            molecules.append((name, count))

    start = None
    end = None
    for index, line in enumerate(lines):
        if _MOLECULES_RE.match(line):
            start = index
            continue
        if start is not None and _SECTION_RE.match(line):
            end = index
            break
    if start is None:
        raise PipelineError("topol.top has no [ molecules ] section")

    block_end = end if end is not None else len(lines)
    while block_end > start + 1 and _is_comment_or_blank(lines[block_end - 1]):
        block_end -= 1
    header = [lines[start]]
    body = [f"{name:<20} {count}" for name, count in molecules]
    new_lines = lines[:start] + header + body + lines[block_end:]

    if expected_atoms is not None:
        total = 0
        for name, count in molecules:
            if name not in topology.moleculetypes:
                warnings.append(f"moleculetype {name!r} is not defined in the parsed topology include graph")
                continue
            total += topology.moleculetypes[name] * count
        known = all(name in topology.moleculetypes for name, _ in molecules)
        if known and total != expected_atoms:
            raise PipelineError(
                f"topology/coordinate mismatch: topol.top describes {total} atoms but complex.gro has "
                f"{expected_atoms}. Molecules: {molecules}"
            )
        if not known:
            warnings.append("atom-total cross-check skipped because some moleculetypes were not resolvable")

    return "\n".join(new_lines) + "\n", warnings


def validate_with_grompp(
    complex_gro: Path,
    topology: Path,
    mdp: Path,
    output_tpr: Path,
    gmx: str,
    log: Path,
    maxwarn: int = 0,
) -> None:
    """grompp is the authoritative topology/coordinate consistency check."""
    require(mdp.is_file(), f"MDP for validation missing: {mdp}")
    proc = run(
        [gmx, "grompp", "-f", str(mdp), "-c", str(complex_gro), "-p", str(topology),
         "-o", str(output_tpr), "-maxwarn", str(maxwarn)],
        cwd=complex_gro.parent,
        log=log,
        check=False,
    )
    if proc.returncode != 0:
        raise PipelineError(
            "grompp rejected the assembled topology (no warnings were suppressed):\n"
            + tail(proc.stdout, 40)
        )
    if "NOTE" in proc.stdout or "WARNING" in proc.stdout:
        append_log(log, "grompp emitted notes/warnings; review the log above")


# --------------------------------------------------------------------------
# Orchestration entry point
# --------------------------------------------------------------------------

@dataclass
class TopologyResult:
    complex_pdb: Path
    complex_gro: Path
    topology: Path
    ligand_itp: Path
    ligand_gro: Path
    atom_counts: dict
    molecules: list[tuple[str, int]]
    ligand_charge: float
    connectivity_source: str
    warnings: list[str] = field(default_factory=list)


def prepare_system(
    complex_dir: Path,
    *,
    gmx: str,
    forcefield: str,
    water: str,
    mdp_dir: Path,
    ligand_name: str,
    ligand_reference: Path | None = None,
    ligand_charge: int | None = None,
    maxwarn: int = 0,
    log: Path | None = None,
) -> TopologyResult:
    """Run preprocessing outputs through pdb2gmx, ACPYPE and topology assembly."""
    complex_dir = Path(complex_dir)
    prep = complex_dir / "01_Preprocessing"
    top_dir = complex_dir / "02_Topology"
    log = log or (complex_dir / "pipeline.log")
    report = read_json(prep / "structure_report.json", default={}) or {}
    require(report, f"preprocessing report missing in {prep}")

    receptor_pdb, topology_path = run_pdb2gmx(
        prep / "receptor.pdb", top_dir, gmx=gmx, forcefield=forcefield, water=water, log=log
    )

    ligand = parameterize_ligand(
        prep,
        top_dir,
        ligand_name,
        reference=ligand_reference or (Path(report["ligand"]["reference"]) if report.get("ligand", {}).get("reference") else None),
        charge=ligand_charge if ligand_charge is not None else report.get("ligand", {}).get("expected_charge"),
        log=log,
    )

    metal_counts: dict[str, int] = {}
    for metal in report.get("metals", []):
        metal_counts[metal["resname"].upper()] = metal_counts.get(metal["resname"].upper(), 0) + 1
    metal_pdb = prep / "metals.pdb" if metal_counts else None

    complex_pdb, complex_gro = assemble_complex(
        receptor_pdb, ligand.pdb, metal_pdb, complex_dir, gmx, log
    )

    topology = parse_topology(topology_path)
    topology.moleculetypes[ligand_name] = ligand.atom_count
    for ion in metal_counts:
        topology.moleculetypes.setdefault(ion, 1)
    expected_atoms = len(parse_gro(complex_gro).atoms)
    text, warnings = integrate_topology(
        topology, ligand_name, LIGAND_ITP, metal_counts, expected_atoms=expected_atoms
    )
    (top_dir / "topol.top").write_text(text)
    # A copy at the complex root keeps every downstream command's paths short.
    root_topology = complex_dir / "topol.top"
    root_topology.write_text(text)
    copy_ligand_files(top_dir, complex_dir)

    validate_with_grompp(
        complex_gro,
        top_dir / "topol.top",
        Path(mdp_dir) / "ions.mdp",
        top_dir / "topology_check.tpr",
        gmx,
        log,
        maxwarn=maxwarn,
    )

    if metal_counts and not any("ions.itp" in include for include in topology.includes):
        warnings.append(
            "topology does not include ions.itp; metal parameters must be supplied explicitly"
        )

    result = TopologyResult(
        complex_pdb=complex_pdb,
        complex_gro=complex_gro,
        topology=root_topology,
        ligand_itp=complex_dir / LIGAND_ITP,
        ligand_gro=complex_dir / LIGAND_GRO,
        atom_counts={
            "protein": len([l for l in receptor_pdb.read_text(errors="replace").splitlines()
                            if l.startswith(("ATOM  ", "HETATM"))]),
            "ligand": ligand.atom_count,
            "metals": sum(metal_counts.values()),
            "complex": expected_atoms,
        },
        molecules=list(topology.molecules),
        ligand_charge=ligand.total_charge,
        connectivity_source=ligand.connectivity_source,
        warnings=warnings,
    )
    write_json(top_dir / "topology_report.json", {
        "generated": utc_now(),
        "forcefield": forcefield,
        "water": water,
        "ligand": {
            "name": ligand_name,
            "atoms": ligand.atom_count,
            "charge": ligand.total_charge,
            "connectivity_source": ligand.connectivity_source,
        },
        "metals": metal_counts,
        "atom_counts": result.atom_counts,
        "molecules": [{"name": n, "count": c} for n, c in result.molecules],
        "warnings": warnings,
    })
    return result


def copy_ligand_files(source_dir: Path, target_dir: Path) -> None:
    for name in (LIGAND_ITP, LIGAND_GRO, LIGAND_POSRE):
        source = Path(source_dir) / name
        if source.is_file():
            shutil.copy2(source, Path(target_dir) / name)


def write_charge_report(path: Path, ligand: LigandParameters) -> None:
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["property", "value"])
        writer.writerow(["atom_count", ligand.atom_count])
        writer.writerow(["total_charge", ligand.total_charge])
        writer.writerow(["connectivity_source", ligand.connectivity_source])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Prepare and validate the complex topology")
    parser.add_argument("--complex", required=True, help="complex working directory")
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--forcefield", default="amber99sb-ildn")
    parser.add_argument("--water", default="tip3p")
    parser.add_argument("--mdp-dir", required=True)
    parser.add_argument("--ligand", default="LIG")
    parser.add_argument("--ligand-reference", default="")
    parser.add_argument("--ligand-charge", type=int, default=None)
    parser.add_argument("--maxwarn", type=int, default=0)
    args = parser.parse_args(argv)

    try:
        result = prepare_system(
            Path(args.complex).resolve(),
            gmx=args.gmx,
            forcefield=args.forcefield,
            water=args.water,
            mdp_dir=Path(args.mdp_dir).resolve(),
            ligand_name=args.ligand.upper(),
            ligand_reference=Path(args.ligand_reference).resolve() if args.ligand_reference else None,
            ligand_charge=args.ligand_charge,
            maxwarn=args.maxwarn,
        )
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(f"topology ready: {result.topology} ({result.atom_counts['complex']} atoms)")
    for warning in result.warnings:
        print(f"warning: {warning}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
