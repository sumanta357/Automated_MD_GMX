"""Minimal stand-ins for the external tools the pipeline drives.

GROMACS, Open Babel, ACPYPE and gmx_MMPBSA are not available in the test
environment, so these stubs answer each command with structurally valid
artifacts derived from the inputs they were given. They are deliberately kept
honest:

* every file the next stage depends on is produced from the real input
  structure, preserving atoms, residue names and coordinates;
* ``gmx mdrun`` writes a real short XTC built from that structure, so the
  interaction profiler scans actual coordinates rather than a fixture;
* nothing pretends to be a physics result - the MM/GBSA stub is obviously a
  stub and only exercises the orchestration and file checks.

Usage in a test::

    import stub_tools
    stub_tools.install(bin_dir)
    env = {"PATH": f"{bin_dir}:{os.environ['PATH']}"}
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline_utils import parse_gro  # noqa: E402

PROTEIN_RESIDUES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID", "HIE",
    "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR",
    "VAL", "HSD", "HSE", "HSP", "CYX",
}
SOLVENT_RESIDUES = {"SOL", "HOH", "WAT", "TIP3", "SPC", "SPCE"}
ION_RESIDUES = {"NA", "CL", "K", "MG", "CA", "ZN"}
#: Added by solvate/genion during the setup stages, so not part of the complex.
#: Coordinating metals such as ZN are deliberately kept.
COMPLEX_EXCLUDE = SOLVENT_RESIDUES | {"NA", "CL"}

BOX = "   6.00000   6.00000   6.00000"


def install(bin_dir: Path) -> Path:
    """Write executable wrappers that call :func:`main` with the tool name."""
    bin_dir = Path(bin_dir)
    bin_dir.mkdir(parents=True, exist_ok=True)
    tests_dir = Path(__file__).resolve().parent
    for tool in ("gmx", "gmx_MMPBSA", "obabel", "acpype"):
        script = bin_dir / tool
        script.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            f"sys.path.insert(0, {str(tests_dir)!r})\n"
            "from stub_tools import main\n"
            f"raise SystemExit(main({tool!r}, sys.argv[1:]))\n"
        )
        script.chmod(0o755)
    return bin_dir


# --------------------------------------------------------------------------
# Small format helpers
# --------------------------------------------------------------------------

def _option(args: list[str], flag: str, default: str | None = None) -> str | None:
    return args[args.index(flag) + 1] if flag in args else default


def _log(command: str, args: list[str], stdin: str) -> None:
    target = os.environ.get("STUB_LOG")
    if not target:
        return
    with open(target, "a", encoding="utf-8") as handle:
        handle.write(json.dumps({"tool": "stub", "command": command,
                                 "args": args, "stdin": stdin}) + "\n")


def _read_structure(path: Path) -> list[dict]:
    path = Path(path)
    if path.suffix.lower() == ".gro":
        gro = parse_gro(path)
        return [
            {"atomname": atom.atomname, "resname": atom.resname, "resseq": atom.resnum,
             "x": atom.x, "y": atom.y, "z": atom.z}
            for atom in gro.atoms
        ]
    atoms: list[dict] = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atoms.append(
            {
                "atomname": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "resseq": int(line[22:26]) if line[22:26].strip() else len(atoms) + 1,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    return atoms


def _write_gro(path: Path, atoms: list[dict]) -> Path:
    lines = ["stub structure", str(len(atoms))]
    residue_numbers: dict[int, int] = {}
    for index, atom in enumerate(atoms, start=1):
        key = atom["resseq"]
        if key not in residue_numbers:
            residue_numbers[key] = len(residue_numbers) + 1
        lines.append(
            f"{residue_numbers[key]:>5}{atom['resname']:<5}{atom['atomname']:>5}{index:>5}"
            f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}"
        )
    lines.append(BOX)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def _write_pdb(path: Path, atoms: list[dict]) -> Path:
    lines = []
    for index, atom in enumerate(atoms, start=1):
        record = "ATOM" if atom["resname"] in PROTEIN_RESIDUES else "HETATM"
        element = "".join(ch for ch in atom["atomname"] if ch.isalpha())[:1] or "C"
        lines.append(
            f"{record:<6}{index:>5} {atom['atomname']:^4} {atom['resname']:>3} A"
            f"{atom['resseq']:>4}    "
            f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}{1.0:6.2f}{0.0:6.2f}          "
            f"{element:>2}"
        )
    lines.append("END")
    path = Path(path)
    path.write_text("\n".join(lines) + "\n")
    return path


def _update_molecules(topology: Path, name: str, count: int) -> None:
    """Add or update one ``[ molecules ]`` entry in a topology file."""
    topology = Path(topology)
    if not topology.is_file():
        return
    lines = topology.read_text(errors="replace").splitlines()
    start = None
    for index, line in enumerate(lines):
        if re.match(r"^\s*\[\s*molecules\s*\]", line, re.IGNORECASE):
            start = index
            break
    if start is None:
        lines += ["", "[ molecules ]", f"{name:<20} {count}"]
    else:
        end = len(lines)
        for index in range(start + 1, len(lines)):
            if lines[index].strip().startswith("["):
                end = index
                break
        for index in range(start + 1, end):
            parts = lines[index].split()
            if len(parts) >= 2 and parts[0] == name:
                lines[index] = f"{name:<20} {int(parts[1]) + count}"
                break
        else:
            lines.insert(end, f"{name:<20} {count}")
    topology.write_text("\n".join(lines) + "\n")


def _complex_atoms(atoms: list[dict]) -> list[dict]:
    return [atom for atom in atoms if atom["resname"] not in COMPLEX_EXCLUDE]


def _write_trajectory(structure: Path, target: Path, frames: int = 5,
                      jitter: float = 0.002) -> None:
    """Build a real multi-frame XTC that preserves the input contacts."""
    try:
        import MDAnalysis as mda
        from MDAnalysis.coordinates.XTC import XTCWriter
    except Exception as error:  # pragma: no cover - environment dependent
        raise SystemExit(f"stub gmx: MDAnalysis is required for mdrun: {error}")

    universe = mda.Universe(str(structure))
    original = universe.atoms.positions.copy()
    with XTCWriter(str(target), universe.atoms.n_atoms) as writer:
        for frame in range(frames):
            # Angstrom -> nanometre: the XTC writer performs no conversion.
            universe.atoms.positions = (original + jitter * frame) * 0.1
            universe.trajectory.ts.time = float(frame)
            writer.write(universe.atoms)


# --------------------------------------------------------------------------
# GROMACS
# --------------------------------------------------------------------------

def gmx(argv: list[str]) -> int:
    if not argv or argv[0] in ("-h", "--help", "--version", "-version"):
        print("stub gmx 2024")
        return 0
    command, args = argv[0], argv[1:]
    stdin = sys.stdin.read() if not sys.stdin.isatty() else ""
    _log(command, args, stdin.strip())

    if command == "pdb2gmx":
        source = Path(_option(args, "-f"))
        output = Path(_option(args, "-o"))
        topology = Path(_option(args, "-p"))
        atoms = [atom for atom in _read_structure(source)
                 if atom["resname"] in PROTEIN_RESIDUES]
        _write_pdb(output, atoms)
        lines = [
            '; stub topology generated from the receptor structure',
            '#include "amber99sb-ildn.ff/forcefield.itp"',
            '#include "ions.itp"',
            "",
            "[ moleculetype ]",
            "; name  nrexcl",
            "Protein_chain_A   3",
            "",
            "[ atoms ]",
            "; nr  type  resnr  residue  atom  cgnr  charge  mass",
        ]
        for index, atom in enumerate(atoms, start=1):
            lines.append(
                f"{index}  CT  1  {atom['resname']}  {atom['atomname']}  {index}  -0.1  12.01"
            )
        lines += ["", "[ system ]", "stub protein", "", "[ molecules ]",
                  "; name  count", "Protein_chain_A   1", ""]
        topology.parent.mkdir(parents=True, exist_ok=True)
        topology.write_text("\n".join(lines))
        (topology.parent / "ions.itp").write_text(
            "\n".join(
                ["[ moleculetype ]", "; name nrexcl"]
                + [f"{ion}   3" for ion in ("ZN", "NA", "CL")]
                + ["", "[ atoms ]", "; nr type resnr residue atom cgnr charge mass"]
                + [f"1  {ion}  1  {ion}  {ion}  1  1.0  {mass}"
                   for ion, mass in (("ZN", 65.38), ("NA", 22.99), ("CL", 35.45))]
            )
            + "\n"
        )
        return 0

    if command == "editconf":
        source = Path(_option(args, "-f"))
        output = Path(_option(args, "-o"))
        atoms = _read_structure(source)
        _write_gro(output, atoms)
        return 0

    if command == "solvate":
        source = Path(_option(args, "-cp"))
        output = Path(_option(args, "-o"))
        topology = _option(args, "-p")
        atoms = _read_structure(source)
        last = max((atom["resseq"] for atom in atoms), default=0)
        waters = 4
        for index in range(waters):
            atoms.append({"atomname": "OW", "resname": "SOL", "resseq": last + index + 1,
                          "x": 30.0 + 3.0 * index, "y": 30.0, "z": 30.0})
        _write_gro(output, atoms)
        if topology:
            _update_molecules(Path(topology), "SOL", waters)
        return 0

    if command == "grompp":
        output = Path(_option(args, "-o")).resolve()
        # Absolute, because later stages run from other directories.
        structure = Path(_option(args, "-c")).resolve()
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text("stub tpr\n")
        (output.with_name(output.name + ".src")).write_text(
            json.dumps({"structure": str(structure)})
        )
        return 0

    if command == "genion":
        topology = _option(args, "-p")
        source = Path(_option(args, "-s")).with_name(Path(_option(args, "-s")).name + ".src")
        output = Path(_option(args, "-o"))
        structure = json.loads(source.read_text())["structure"]
        atoms = _read_structure(Path(structure))
        last = max((atom["resseq"] for atom in atoms), default=0)
        ion = _option(args, "-pname", "NA")
        negative = _option(args, "-nname", "CL")
        chosen = negative if "CL" in stdin.split() and ion in stdin.split() else ion
        atoms.append({"atomname": chosen, "resname": chosen, "resseq": last + 1,
                      "x": 42.0, "y": 30.0, "z": 30.0})
        _write_gro(output, atoms)
        if topology:
            _update_molecules(Path(topology), chosen, 1)
        return 0

    if command == "mdrun":
        stem = _option(args, "-deffnm", "md")
        tpr = Path(f"{stem}.tpr")
        sidecar = tpr.with_name(tpr.name + ".src")
        if not sidecar.is_file():
            raise SystemExit(f"stub gmx: no recorded structure for {tpr}")
        structure = Path(json.loads(sidecar.read_text())["structure"])
        atoms = _read_structure(structure)
        _write_gro(Path(f"{stem}.gro"), atoms)
        Path(f"{stem}.cpt").write_text("stub checkpoint\n")
        Path(f"{stem}.log").write_text(
            f"stub mdrun {stem}\nFinished mdrun on rank 0\nWriting final coordinates.\n"
        )
        _write_trajectory(structure, Path(f"{stem}.xtc"))
        return 0

    if command == "trjconv":
        output = Path(_option(args, "-o"))
        trajectory = _option(args, "-f")
        tpr = Path(_option(args, "-s", "md.tpr"))
        sidecar = tpr.with_name(tpr.name + ".src")
        structure = Path(json.loads(sidecar.read_text())["structure"]) if sidecar.is_file() else None
        if "-sep" in args:
            atoms = _complex_atoms(_read_structure(structure)) if structure else []
            for index in range(2):
                _write_pdb(output.with_name(f"{output.stem}{index}{output.suffix}"), atoms)
        elif output.suffix.lower() == ".xtc" and structure is not None:
            _write_trajectory(structure, output)
        elif output.suffix.lower() == ".pdb" and structure is not None:
            _write_pdb(output, _complex_atoms(_read_structure(structure)))
        else:
            output.write_text("stub trajectory\n")
        return 0

    if command == "cluster":
        Path(_option(args, "-cl", "cluster.xtc")).write_text("stub central structures\n")
        Path(_option(args, "-clid", "cluster_ids.xvg")).write_text(
            "# stub cluster membership\n0.0 1\n1.0 1\n2.0 2\n"
        )
        Path(_option(args, "-sz", "cluster_sizes.xvg")).write_text(
            "# stub cluster sizes\n2 1\n1 2\n"
        )
        Path(_option(args, "-dist", "dist.xvg")).write_text("0.05 10\n0.10 4\n")
        Path(_option(args, "-g", "cluster.log")).write_text(
            "Cluster 1: 2 frames\nCluster 2: 1 frame\n"
        )
        return 0

    if command == "rms":
        output = Path(_option(args, "-o"))
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text("# stub RMSD\n0.0 0.100\n1.0 0.200\n2.0 0.150\n")
        per_atom = _option(args, "-mol")
        if per_atom:
            ligand = Path("01_Preprocessing/ligand.pdb")
            count = 5
            if ligand.is_file():
                count = len(_read_structure(ligand))
            rows = []
            for frame in range(2):
                values = " ".join(f"{0.10 + 0.01 * frame + 0.02 * i:8.4f}" for i in range(count))
                rows.append(f"{float(frame):8.3f}{values}")
            Path(per_atom).write_text("# stub per-atom ligand RMSD\n" + "\n".join(rows) + "\n")
        return 0

    if command == "rmsf":
        output = Path(_option(args, "-o"))
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text("# stub RMSF\n1 0.08\n2 0.12\n3 0.21\n")
        return 0

    if command == "make_ndx":
        structure = Path(_option(args, "-f"))
        output = Path(_option(args, "-o"))
        from pipeline_utils import write_ndx

        atoms = _read_structure(structure)
        protein = [index for index, atom in enumerate(atoms, start=1)
                   if atom["resname"] in PROTEIN_RESIDUES]
        heavy = [index for index in protein
                 if not atoms[index - 1]["atomname"].upper().startswith("H")]
        write_ndx(output, {
            "System": list(range(1, len(atoms) + 1)),
            "Protein": protein,
            "Protein-H": heavy,
        })
        return 0

    print(f"stub gmx: unsupported command {command}", file=sys.stderr)
    return 2


# --------------------------------------------------------------------------
# Open Babel, ACPYPE, gmx_MMPBSA
# --------------------------------------------------------------------------

def obabel(argv: list[str]) -> int:
    _log("obabel", argv, "")
    output = Path(_option(argv, "-O"))
    sources = [Path(arg) for arg in argv if arg.endswith((".pdb", ".sdf", ".mol2", ".mol"))
               and not arg.startswith("-")]
    if not sources or not output:
        print("stub obabel: expected an input and -O output", file=sys.stderr)
        return 2
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(sources[0].read_bytes())
    return 0


def acpype(argv: list[str]) -> int:
    _log("acpype", argv, "")
    source = Path(_option(argv, "-i"))
    ligand = (_option(argv, "-b") or "LIG").upper()
    atoms = _read_structure(source)
    if not atoms:
        print("stub acpype: no atoms in input", file=sys.stderr)
        return 2
    directory = Path(f"{ligand}.acpype")
    directory.mkdir(parents=True, exist_ok=True)
    lines = ["[ moleculetype ]", f"{ligand}   3", "", "[ atoms ]",
             "; nr type resnr residue atom cgnr charge mass"]
    for index, atom in enumerate(atoms, start=1):
        charge = -0.6 if atom["atomname"].upper().startswith("O") else 0.0
        lines.append(f"{index}  c3  1  {ligand}  {atom['atomname']}  {index}  {charge}  12.01")
    (directory / f"{ligand}_GMX.itp").write_text("\n".join(lines) + "\n")
    (directory / f"posre_{ligand}.itp").write_text(
        f"[ position_restraints ]\n; stub\n1  1  1000  1000  1000\n"
    )
    _write_gro(directory / f"{ligand}_GMX.gro",
               [dict(atom, resname=ligand) for atom in atoms])
    _write_pdb(directory / f"{ligand}_NEW.pdb",
               [dict(atom, resname=ligand) for atom in atoms])
    return 0


def gmx_mmpbsa(argv: list[str]) -> int:
    _log("gmx_MMPBSA", argv, "")
    output = Path(_option(argv, "-o", "FINAL_RESULTS_MMGBSA.dat"))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        "stub gmx_MMPBSA results (not a physics result)\n"
        "\n"
        "GENERALIZED BORN:\n"
        "\n"
        "DELTA TOTAL = -12.34\n"
    )
    for flag, header in (("-eo", "frame,delta_total"), ("-deo", "residue,contribution")):
        path = _option(argv, flag)
        if path:
            Path(path).write_text(header + "\n")
    return 0


def main(tool: str, argv: list[str]) -> int:
    if tool == "gmx":
        return gmx(argv)
    if tool == "obabel":
        return obabel(argv)
    if tool == "acpype":
        return acpype(argv)
    if tool == "gmx_MMPBSA":
        return gmx_mmpbsa(argv)
    print(f"stub: unknown tool {tool}", file=sys.stderr)
    return 2
