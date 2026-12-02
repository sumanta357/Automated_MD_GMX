"""Test fixtures: small synthetic PDB/GRO/topology files (standard library only)."""

from __future__ import annotations

from pathlib import Path

PROTEIN_RESIDUES = [
    ("ALA", [("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C")]),
    ("GLY", [("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")]),
    ("SER", [("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C"), ("OG", "O")]),
]

LIGAND_ATOMS = [("C1", "C"), ("C2", "C"), ("C3", "C"), ("O1", "O"), ("O2", "O")]


def pdb_atom(record: str, serial: int, name: str, resname: str, chain: str, resseq: int,
             x: float, y: float, z: float, element: str, altloc: str = " ",
             occupancy: float = 1.0, icode: str = " ") -> str:
    return (
        f"{record:<6}{serial:>5} {name:^4}{altloc}{resname:>3} {chain}{resseq:>4}{icode}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{0.0:6.2f}          {element:>2}"
    )


def build_pdb(path: Path, *, second_ligand: bool = False, altloc: bool = False,
              with_conect: bool = True) -> Path:
    lines: list[str] = ["HEADER    TEST STRUCTURE"]
    serial = 1
    for residue_index, (resname, atoms) in enumerate(PROTEIN_RESIDUES, start=1):
        for atom_index, (name, element) in enumerate(atoms):
            if altloc and resname == "ALA" and name == "CB":
                lines.append(pdb_atom("ATOM", serial, name, resname, "A", residue_index,
                                      20.0, 10.0, 10.0, element, altloc="A", occupancy=0.6))
                serial += 1
                lines.append(pdb_atom("ATOM", serial, name, resname, "A", residue_index,
                                      20.5, 10.5, 10.5, element, altloc="B", occupancy=0.4))
                serial += 1
                continue
            lines.append(pdb_atom("ATOM", serial, name, resname, "A", residue_index,
                                  10.0 + atom_index, 5.0 + residue_index, 7.0, element))
            serial += 1

    ligand_serial_start = serial
    for atom_index, (name, element) in enumerate(LIGAND_ATOMS):
        lines.append(pdb_atom("HETATM", serial, name, "UNL", "A", 900,
                              30.0 + atom_index, 20.0, 15.0, element))
        serial += 1
    if with_conect:
        a = ligand_serial_start
        lines.append(f"CONECT{a:>5}{a + 1:>5}")
        lines.append(f"CONECT{a + 1:>5}{a:>5}{a + 2:>5}")
        lines.append(f"CONECT{a + 2:>5}{a + 1:>5}{a + 3:>5}{a + 4:>5}")
        lines.append(f"CONECT{a + 3:>5}{a + 2:>5}")
        lines.append(f"CONECT{a + 4:>5}{a + 2:>5}")

    lines.append(pdb_atom("HETATM", serial, "ZN", "ZN", "A", 901, 35.0, 25.0, 18.0, "ZN"))
    serial += 1
    lines.append(pdb_atom("HETATM", serial, "S", "SO4", "A", 902, 40.0, 30.0, 20.0, "S"))
    serial += 1
    lines.append(pdb_atom("HETATM", serial, "O1", "SO4", "A", 902, 41.0, 30.0, 20.0, "O"))
    serial += 1
    lines.append(pdb_atom("HETATM", serial, "O", "HOH", "A", 903, 45.0, 35.0, 25.0, "O"))
    serial += 1

    if second_ligand:
        for atom_index, (name, element) in enumerate(LIGAND_ATOMS[:4]):
            lines.append(pdb_atom("HETATM", serial, f"{name[:-1]}4", "ABC", "A", 910,
                                  50.0 + atom_index, 40.0, 30.0, element))
            serial += 1
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")
    return path


def gro_line(resnum: int, resname: str, atomname: str, atomnum: int,
             x: float, y: float, z: float) -> str:
    return f"{resnum:>5}{resname:<5}{atomname:>5}{atomnum:>5}{x:8.3f}{y:8.3f}{z:8.3f}"


def build_solvated_gro(path: Path, *, ligand_resname: str = "LIG", waters: int = 4) -> Path:
    names: list[tuple[str, str]] = []
    for resname, atoms in PROTEIN_RESIDUES:
        for name, _element in atoms:
            names.append((resname, name))
    for name, _element in LIGAND_ATOMS:
        names.append((ligand_resname, name))
    names.append(("ZN", "ZN"))
    for _ in range(waters):
        names.append(("SOL", "OW"))
    names.append(("NA", "NA"))

    lines = ["synthetic solvated system", str(len(names))]
    residue_number = 0
    current = None
    for index, (resname, atomname) in enumerate(names, start=1):
        if resname != current:
            current = resname
            residue_number += 1
        lines.append(gro_line(residue_number, resname, atomname, index, 0.1 * index, 0.0, 0.0))
    lines.append("   3.00000   3.00000   3.00000")
    path.write_text("\n".join(lines) + "\n")
    return path


def build_protein_topology(path: Path, protein_atoms: int = 15) -> Path:
    lines = [
        '#include "amber99sb-ildn.ff/forcefield.itp"',
        '#include "amber99sb-ildn.ff/tip3p.itp"',
        "",
        "[ moleculetype ]",
        "; name  nrexcl",
        "Protein_chain_A   3",
        "",
        "[ atoms ]",
        "; nr  type  resnr  residue  atom  cgnr  charge  mass",
    ]
    for index in range(1, protein_atoms + 1):
        lines.append(f"{index}  CT  1  ALA  CA  {index}  -0.1  12.01")
    lines += [
        "",
        "[ system ]",
        "test system",
        "",
        "[ molecules ]",
        "; name  count",
        "Protein_chain_A   1",
        "",
    ]
    path.write_text("\n".join(lines))
    return path


def build_ligand_itp(path: Path, resname: str = "MOL", atoms: int = 5,
                     charge_each: float = -0.2) -> Path:
    lines = [
        "[ moleculetype ]",
        f"{resname}   3",
        "",
        "[ atoms ]",
        "; nr type resnr residue atom cgnr charge mass",
    ]
    for index in range(1, atoms + 1):
        lines.append(f"{index}  c3  1  {resname}  C{index}  {index}  {charge_each}  12.01")
    path.write_text("\n".join(lines) + "\n")
    return path
