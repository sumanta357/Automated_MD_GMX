"""A small, fully synthetic protein-ligand-metal system for interaction tests.

The coordinates are hand-placed so that every interaction type the geometric
profiler implements is represented exactly once over a real trajectory:

* a serine O-H...O=C hydrogen bond to the ligand acceptor;
* an apolar carbon contact between a glutamate C-beta and the ligand ring;
* a salt bridge between the lysine N-zeta and the ligand carboxylate;
* a pi-stack between a phenylalanine ring and the ligand ring;
* zinc coordination to both a protein oxygen and the ligand oxygen.

It is deliberately tiny (50 atoms) so tests run in milliseconds, and it is
written as a real GROMACS ``.gro`` plus a multi-frame ``.xtc`` through
MDAnalysis, never as a pre-baked expectation file.
"""

from __future__ import annotations

from pathlib import Path

#: Protein residues in the synthetic system: (resname, [(atom, x, y, z), ...]).
PROTEIN_RESIDUES: list[tuple[str, list[tuple[str, float, float, float]]]] = [
    (
        "ALA",
        [
            ("N", 0.0, 0.0, 0.0),
            ("CA", 1.46, 0.0, 0.0),
            ("C", 2.0, 1.4, 0.0),
            ("O", 3.2, 1.5, 0.0),
            ("CB", 1.5, -1.4, 0.0),
        ],
    ),
    (
        "SER",
        [
            ("N", 23.6, -9.4, 0.0),
            ("CA", 22.2, -8.8, 0.0),
            ("C", 21.0, -8.0, 0.0),
            ("O", 20.0, -7.6, 0.0),
            ("CB", 21.0, -9.9, 0.0),
            # Donor is collinear with the ligand acceptor at 180 degrees.
            ("OG", 22.0, -6.7, 0.0),
            ("HG", 22.0, -5.9, 0.0),
        ],
    ),
    (
        "LYS",
        [
            ("N", 25.0, -0.5, 0.0),
            ("CA", 24.6, -1.9, 0.0),
            ("C", 25.3, -3.0, 0.0),
            ("O", 26.5, -2.9, 0.0),
            ("CB", 23.2, -1.9, 0.0),
            ("NZ", 23.6, -3.0, 0.0),
        ],
    ),
    (
        "GLU",
        [
            ("N", 18.6, -1.6, 0.0),
            ("CA", 17.5, -1.0, 0.0),
            ("C", 17.2, -2.2, 0.0),
            ("O", 17.2, -3.5, 0.0),
            ("CB", 16.5, -1.4, 0.0),
            ("CD", 16.5, -2.9, 0.0),
            ("OE1", 15.4, -3.4, 0.0),
            ("OE2", 17.6, -3.4, 0.0),
        ],
    ),
    (
        "PHE",
        [
            ("N", 22.0, 0.5, 0.0),
            ("CA", 21.62, -0.9, 0.0),
            ("C", 22.3, -2.0, 0.0),
            ("O", 23.5, -1.9, 0.0),
            ("CB", 20.2, -1.3, 0.0),
            ("CG", 21.5, -2.9, 0.0),
            ("CD1", 20.1, -3.9, 0.0),
            ("CD2", 22.9, -3.9, 0.0),
            ("CE1", 20.1, -5.3, 0.0),
            ("CE2", 22.9, -5.3, 0.0),
            ("CZ", 21.5, -6.3, 0.0),
        ],
    ),
]

#: Ligand heavy atoms, a six-membered ring plus a carboxylate oxygen.
LIGAND_ATOMS: list[tuple[str, float, float, float]] = [
    ("C1", 17.9, -5.0, 0.0),
    ("C2", 18.85, -6.13, 0.0),
    ("C3", 20.15, -6.13, 0.0),
    ("C4", 20.8, -5.0, 0.0),
    ("C5", 20.15, -3.87, 0.0),
    ("C6", 18.85, -3.87, 0.0),
    ("O1", 22.0, -5.1, 0.0),
]

METAL_ATOMS: list[tuple[str, str, float, float, float]] = [
    ("ZN", "ZN", 23.9, -6.4, 0.0),
]

WATER_ATOMS: list[tuple[str, float, float, float]] = [
    ("OW", 30.0 + 3.0 * index, 30.0, 30.0) for index in range(4)
]

ION_ATOMS: list[tuple[str, float, float, float]] = [("NA", 42.0, 30.0, 30.0)]

BOX = "   6.00000   6.00000   6.00000"

#: Charges used for the ligand topology: the carboxylate is anionic.
LIGAND_CHARGES = {"O1": -0.6}


def atoms():
    """Yield ``(resname, atomname, x, y, z)`` in file order."""
    for resname, atoms_ in PROTEIN_RESIDUES:
        for name, x, y, z in atoms_:
            yield resname, name, x, y, z
    for name, x, y, z in LIGAND_ATOMS:
        yield "LIG", name, x, y, z
    for resname, name, x, y, z in METAL_ATOMS:
        yield resname, name, x, y, z
    for name, x, y, z in WATER_ATOMS:
        yield "SOL", name, x, y, z
    for name, x, y, z in ION_ATOMS:
        yield name, name, x, y, z


def write_gro(path: Path) -> Path:
    lines = ["synthetic protein-ligand-metal complex"]
    records = list(atoms())
    lines.append(str(len(records)))
    residue_number = 0
    current = None
    for residue_index, (resname, atomname, x, y, z) in enumerate(records, start=1):
        if resname != current:
            current = resname
            residue_number += 1
        lines.append(
            f"{residue_number:>5}{resname:<5}{atomname:>5}{residue_index:>5}"
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    lines.append(BOX)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def write_ligand_itp(path: Path, ligand_name: str = "LIG") -> Path:
    lines = [
        "[ moleculetype ]",
        f"{ligand_name}   3",
        "",
        "[ atoms ]",
        "; nr type resnr residue atom cgnr charge mass",
    ]
    for index, (name, _x, _y, _z) in enumerate(LIGAND_ATOMS, start=1):
        charge = LIGAND_CHARGES.get(name, 0.0)
        lines.append(f"{index}  c3  1  {ligand_name}  {name}  {index}  {charge}  12.01")
    path = Path(path)
    path.write_text("\n".join(lines) + "\n")
    return path


def write_trajectory(structure: Path, trajectory: Path, frames: int = 5,
                     jitter: float = 0.01) -> Path:
    """Write a real multi-frame XTC from the structure, with tiny displacements."""
    try:
        import MDAnalysis as mda
        from MDAnalysis.coordinates.XTC import XTCWriter
    except Exception as error:  # pragma: no cover - environment dependent
        raise RuntimeError(f"MDAnalysis is required to build the synthetic trajectory: {error}")

    universe = mda.Universe(str(structure))
    trajectory = Path(trajectory)
    # MDAnalysis positions are Angstrom; XTC stores nanometres and the writer
    # applies no conversion, so the Å values must be scaled to nm explicitly.
    original = universe.atoms.positions.copy()
    with XTCWriter(str(trajectory), universe.atoms.n_atoms) as writer:
        for frame in range(frames):
            universe.atoms.positions = (original + jitter * frame) * 0.1
            universe.trajectory.ts.time = float(frame)
            writer.write(universe.atoms)
    return trajectory


def build(directory: Path, ligand_name: str = "LIG", frames: int = 5) -> dict[str, Path]:
    """Write ``synthetic.gro``, ``synthetic.pdb``, ``ligand.itp`` and ``synthetic.xtc``."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    structure = write_gro(directory / "synthetic.gro")
    itp = write_ligand_itp(directory / "ligand.itp", ligand_name)
    pdb = write_pdb(directory / "synthetic.pdb", ligand_name)
    trajectory = write_trajectory(structure, directory / "synthetic.xtc", frames=frames)
    return {"structure": structure, "trajectory": trajectory, "itp": itp, "pdb": pdb}


def write_pdb(path: Path, ligand_name: str = "LIG") -> Path:
    """PDB form of the same system, for preprocessing tests."""
    from helpers import pdb_atom

    lines = ["HEADER    SYNTHETIC COMPLEX"]
    residue_number = 0
    current = None
    for index, (resname, name, x, y, z) in enumerate(atoms(), start=1):
        if resname != current:
            current = resname
            residue_number += 1
        record = "ATOM" if resname in {"ALA", "SER", "LYS", "GLU", "PHE"} else "HETATM"
        element = "".join(ch for ch in name if ch.isalpha())[:1]
        lines.append(pdb_atom(record, index, name, resname, "A", residue_number,
                              x, y, z, element))
    lines += ligand_conect()
    lines.append("END")
    path = Path(path)
    path.write_text("\n".join(lines) + "\n")
    return path


def ligand_conect() -> list[str]:
    """CONECT records for the ligand ring and its carboxylate oxygen."""
    offset = sum(len(atoms_) for _resname, atoms_ in PROTEIN_RESIDUES)
    serial = {name: offset + index + 1 for index, (name, _x, _y, _z) in enumerate(LIGAND_ATOMS)}
    ring = ["C1", "C2", "C3", "C4", "C5", "C6"]
    lines = []
    for position, name in enumerate(ring):
        neighbours = [ring[position - 1], ring[(position + 1) % len(ring)]]
        lines.append(f"CONECT{serial[name]:>5}" + "".join(f"{serial[n]:>5}" for n in neighbours))
    lines.append(f"CONECT{serial['C4']:>5}{serial['O1']:>5}")
    lines.append(f"CONECT{serial['O1']:>5}{serial['C4']:>5}")
    return lines
