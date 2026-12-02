#!/usr/bin/env python3
"""Protein-ligand structure classification and PDB preprocessing.

This module prepares one PDB entry for topology generation. It

* classifies every residue as protein, nucleic acid, water, metal,
  counter-ion, cofactor, ligand candidate or other heteroatom;
* resolves alternate locations by residue wide occupancy, not per atom;
* prefers the validated PDB element column and only falls back to atom-name
  chemistry when the column is empty;
* requires an unambiguous ligand choice (a single candidate, or an explicit
  ``--ligand-residue``) instead of silently taking the shortest residue name;
* writes a **complete** complex file that contains the ligand atoms, and
  separates receptor, ligand, metal and ignored heteroatom files;
* preserves ligand ``CONECT`` records (remapped to the written serial numbers)
  so that bond perception downstream starts from the deposited connectivity;
* emits machine-readable reports (structure_report.json) plus the legacy
  human-readable text/CSV summaries.

Scientific boundary: PDB coordinates alone do not determine bond orders. The
report states which connectivity source was used so that topology generation
can require a validated SDF/MOL2/CCD reference when reliability matters.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_utils import PipelineError, require, utc_now, write_json  # noqa: E402

# --------------------------------------------------------------------------
# Chemical classification tables
# --------------------------------------------------------------------------

AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # protonation/force-field variants and common caps
    "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH",
    "LYN", "ARN", "SEC", "PYL", "ACE", "NME", "NHE", "NH2", "FOR",
}

NUCLEIC_ACIDS = {
    "DA", "DC", "DG", "DT", "DU", "DI", "A", "C", "G", "U", "I",
    "RA", "RC", "RG", "RU", "ADE", "CYT", "GUA", "THY", "URA",
}

WATER_RESIDUES = {"HOH", "WAT", "DOD", "H2O", "TIP", "TIP3", "TIP4", "SOL", "T3P", "T4P"}

METAL_ELEMENTS = {
    "LI", "NA", "K", "RB", "CS", "FR", "BE", "MG", "CA", "SR", "BA", "RA",
    "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "Y", "ZR",
    "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "HF", "TA", "W", "RE",
    "OS", "IR", "PT", "AU", "HG", "AL", "GA", "IN", "TL", "SN", "PB", "BI",
}

#: Ions that GROMACS' ion database (and Amber ion parameters) normally provide.
ION_RESIDUES = {
    "LI", "NA", "K", "RB", "CS", "MG", "CA", "ZN", "MN", "FE", "FE2", "FE3",
    "CO", "NI", "CU", "CU1", "CD", "HG", "SR", "BA", "AL", "GA", "IN", "TL",
    "PB", "AG", "AU", "PT", "PD", "MO", "W", "V", "CR", "EU", "SM", "YB",
    "GD", "TB", "HO", "ER", "LU", "SC", "Y", "ZR", "NB", "TA", "RE", "OS",
    "IR", "SN", "SB", "TE", "CL", "BR", "F", "I", "SC",
}

#: Ions used for charge neutralisation; never part of the coordination sphere
#: group, so they stay out of the ``Metal`` index group.
COUNTER_IONS = {"NA", "K", "CL", "BR", "F", "LI", "CS", "RB", "I"}

COFACTOR_RESIDUES = {
    "ATP", "ADP", "AMP", "GTP", "GDP", "GMP", "FMN", "FAD", "NAD", "NDP",
    "NADP", "HEM", "HEA", "HEC", "HEB", "PLP", "SAM", "SAH", "TPP", "COA",
    "ACO", "UDP", "TDP", "PAP", "MTH", "THF", "BIOT", "B12", "PQQ", "MGD",
    "FES", "SF4", "F3S", "CLF", "MOL",  # MOL is a placeholder; see note below
}

#: Buffers, cryoprotectants and crystallisation additives. Excluded from the
#: simulated system but reported, because dropping them changes the system.
ADDITIVE_RESIDUES = {
    "SO4", "PO4", "NO3", "NH4", "ACT", "ACE", "FMT", "CIT", "EDO", "GOL",
    "PEG", "PG4", "1PE", "PGE", "MPD", "DMS", "TRS", "MES", "HEP", "EPE",
    "BOG", "LDA", "SDS", "TFA", "MSE", "IOD", "CAC", "DTT", "BCN", "AZI",
    "SCN", "BME", "EOH", "MOH", "IPA", "TBU", "PGO", "SIN", "IMD", "BCT",
}

COFACTOR_RESIDUES.discard("MOL")

ELEMENTS = {
    "H", "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "NA", "MG", "AL",
    "SI", "P", "S", "CL", "AR", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE",
    "CO", "NI", "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR", "RB", "SR",
    "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN",
    "SB", "TE", "I", "XE", "CS", "BA", "LA", "CE", "PR", "ND", "PM", "SM",
    "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU", "HF", "TA", "W",
    "RE", "OS", "IR", "PT", "AU", "HG", "TL", "PB", "BI", "PO", "AT", "RN",
    "D",
}

TWO_LETTER_ELEMENTS = {e for e in ELEMENTS if len(e) == 2}

RECORD_ATOM = ("ATOM  ", "HETATM")


# --------------------------------------------------------------------------
# PDB records
# --------------------------------------------------------------------------

@dataclass
class Atom:
    record: str
    serial: int
    name: str
    altloc: str
    resname: str
    chain: str
    resseq: int
    icode: str
    occupancy: float
    element: str
    line: str

    @property
    def residue_key(self) -> tuple[str, int, str, str]:
        return (self.chain, self.resseq, self.icode, self.resname)

    @property
    def heavy(self) -> bool:
        return self.element not in ("H", "D")


def parse_pdb(path: Path) -> tuple[list[Atom], dict[int, list[int]], list[str]]:
    """Read ATOM/HETATM records, the CONECT table, and leftover header lines."""
    atoms: list[Atom] = []
    conect: dict[int, list[int]] = {}
    header: list[str] = []
    for line in path.read_text(errors="replace").splitlines():
        record = line[:6]
        if record in RECORD_ATOM:
            atoms.append(
                Atom(
                    record=line[:6].strip(),
                    serial=_int(line[6:11], len(atoms) + 1),
                    name=line[12:16].strip(),
                    altloc=line[16:17],
                    resname=line[17:20].strip(),
                    chain=line[21:22],
                    resseq=_int(line[22:26], 0),
                    icode=line[26:27],
                    occupancy=_float(line[54:60], 1.0),
                    element=_element_from_pdb(line),
                    line=line,
                )
            )
        elif record == "CONECT":
            tokens = line[6:].split()
            if not tokens:
                continue
            try:
                source = int(tokens[0])
                targets = [int(tok) for tok in tokens[1:]]
            except ValueError:
                continue
            conect.setdefault(source, []).extend(targets)
        elif record.startswith(("HEADER", "TITLE ", "COMPND", "REMARK", "CRYST1", "SEQRES", "DBREF", "HETNAM", "HET   ")):
            header.append(line)
    require(bool(atoms), f"{path}: no ATOM/HETATM records found")
    return atoms, conect, header


def _int(text: str, default: int) -> int:
    try:
        return int(text.strip())
    except (TypeError, ValueError):
        return default


def _float(text: str, default: float) -> float:
    try:
        return float(text.strip())
    except (TypeError, ValueError):
        return default


def _element_from_pdb(line: str) -> str:
    """Element from the validated PDB columns 77-78, else ''."""
    if len(line) >= 78:
        candidate = line[76:78].strip().upper()
        if candidate in ELEMENTS:
            return candidate
    return ""


def infer_element(atom_name: str, resname: str) -> str:
    """Conservative element inference used only when the PDB column is empty.

    Metal and ion residues take their element from the residue name; protein
    atom names such as ``CA`` must stay carbon because the residue is an amino
    acid.
    """
    resname = resname.strip().upper()
    if resname in ION_RESIDUES:
        if resname in ("FE2", "FE3"):
            return "FE"
        if resname in ELEMENTS:
            return resname
    name = atom_name.strip()
    stripped = "".join(ch for ch in name if ch.isalpha())
    if not stripped:
        return ""
    if resname in AMINO_ACIDS or resname in NUCLEIC_ACIDS:
        # Two-letter elements are not used for protein/nucleic atom names.
        return stripped[0].upper()
    if len(stripped) >= 2 and stripped[:2].upper() in TWO_LETTER_ELEMENTS:
        return stripped[:2].upper()
    return stripped[0].upper()


# --------------------------------------------------------------------------
# Alternate locations
# --------------------------------------------------------------------------

def resolve_altlocs(atoms: list[Atom]) -> tuple[list[Atom], list[dict]]:
    """Keep one alternate conformation per residue.

    The chosen alternate is the one with the largest summed occupancy in that
    residue; atoms without an alternate location are always kept. This avoids
    mixing A/B conformations atom by atom.
    """
    by_residue: dict[tuple, list[Atom]] = {}
    for atom in atoms:
        by_residue.setdefault(atom.residue_key, []).append(atom)

    kept: list[Atom] = []
    resolved: list[dict] = []
    for key, residue_atoms in by_residue.items():
        occupancies: dict[str, float] = {}
        for atom in residue_atoms:
            occupancies[atom.altloc] = occupancies.get(atom.altloc, 0.0) + atom.occupancy
        alternatives = {alt: total for alt, total in occupancies.items() if alt.strip()}
        if not alternatives:
            kept.extend(residue_atoms)
            continue
        best = max(alternatives, key=lambda alt: (alternatives[alt], alt))
        kept.extend(a for a in residue_atoms if a.altloc in (" ", best))
        resolved.append(
            {
                "chain": key[0],
                "resname": key[3],
                "resseq": key[1],
                "altlocs": sorted(occupancies),
                "kept": best,
            }
        )
    order = {id(atom): index for index, atom in enumerate(atoms)}
    kept.sort(key=lambda atom: order[id(atom)])
    return kept, resolved


# --------------------------------------------------------------------------
# Classification
# --------------------------------------------------------------------------

@dataclass
class Residue:
    key: tuple[str, int, str, str]
    resname: str
    chain: str
    resseq: int
    icode: str
    atoms: list[Atom] = field(default_factory=list)
    category: str = "other"

    @property
    def label(self) -> str:
        return f"{self.resname}{self.resseq}{self.chain}".strip()

    @property
    def heavy_atoms(self) -> int:
        return sum(1 for atom in self.atoms if atom.heavy)

    @property
    def elements(self) -> set[str]:
        return {atom.element for atom in self.atoms if atom.element}


def build_residues(atoms: list[Atom]) -> list[Residue]:
    residues: dict[tuple, Residue] = {}
    order: list[tuple] = []
    for atom in atoms:
        key = atom.residue_key
        if key not in residues:
            residues[key] = Residue(
                key=key,
                resname=atom.resname.upper(),
                chain=atom.chain,
                resseq=atom.resseq,
                icode=atom.icode,
            )
            order.append(key)
        residues[key].atoms.append(atom)
    return [residues[key] for key in order]


def classify(residue: Residue) -> str:
    """Return one of the structural categories used by the pipeline."""
    name = residue.resname
    if name in AMINO_ACIDS:
        return "protein"
    if name in NUCLEIC_ACIDS:
        return "nucleic"
    if name in WATER_RESIDUES:
        return "water"
    if name in COFACTOR_RESIDUES:
        return "cofactor"
    elements = residue.elements
    if name in ION_RESIDUES or (len(residue.atoms) == 1 and elements & METAL_ELEMENTS):
        if name in COUNTER_IONS:
            return "counter_ion"
        return "metal"
    if name in ADDITIVE_RESIDUES:
        return "additive"
    if residue.heavy_atoms <= 1:
        return "additive"
    return "ligand_candidate"


def ligand_candidates(residues: list[Residue], min_heavy: int = 3) -> list[Residue]:
    return sorted(
        (r for r in residues if r.category == "ligand_candidate" and r.heavy_atoms >= min_heavy),
        key=lambda r: (-r.heavy_atoms, r.label),
    )


# --------------------------------------------------------------------------
# Output writing
# --------------------------------------------------------------------------

def _format_atom(atom: Atom, serial: int, resname: str | None = None) -> str:
    """Patch serial, residue name and element of the original record in place.

    Everything else (atom name, coordinates, occupancy, B-factor) is preserved
    byte for byte, which keeps the output readable by GROMACS and Open Babel.
    """
    line = atom.line.ljust(80)
    record = (atom.record or "ATOM").ljust(6)
    new_resname = (resname or atom.resname).upper()[:3].rjust(3)
    rebuilt = f"{record}{serial:>5}{line[11:17]}{new_resname}{line[20:]}"
    if atom.element:
        if len(rebuilt) >= 78:
            rebuilt = rebuilt[:76] + f"{atom.element:>2}" + rebuilt[78:]
        else:
            rebuilt = rebuilt.rstrip().ljust(76) + f"{atom.element:>2}"
    return rebuilt.rstrip()


@dataclass
class BuiltFile:
    """A written PDB file plus the original -> written serial mapping."""

    lines: list[str] = field(default_factory=list)
    serial_of: dict[int, int] = field(default_factory=dict)


def build_file(entries: list[tuple[Atom, str | None]]) -> BuiltFile:
    built = BuiltFile()
    for index, (atom, resname) in enumerate(entries, start=1):
        built.serial_of.setdefault(atom.serial, index)
        built.lines.append(_format_atom(atom, index, resname))
    return built


def remap_conect(source_map: dict[int, list[int]], serial_of: dict[int, int]) -> dict[int, list[int]]:
    """Translate CONECT partner numbers into the newly written serial numbers."""
    remapped: dict[int, list[int]] = {}
    for source_serial, targets in source_map.items():
        if source_serial not in serial_of:
            continue
        mapped = [serial_of[t] for t in targets if t in serial_of]
        if mapped:
            remapped[serial_of[source_serial]] = mapped
    return remapped


def _write_pdb(path: Path, lines: list[str], conect: dict[int, list[int]] | None = None) -> None:
    body = list(lines)
    if conect:
        for source in sorted(conect):
            targets = sorted({t for t in conect[source] if t != source})
            for start in range(0, len(targets), 4):
                chunk = targets[start:start + 4]
                body.append(f"CONECT{source:>5}" + "".join(f"{t:>5}" for t in chunk))
    body.append("END")
    path.write_text("\n".join(body) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help="source PDB file")
    parser.add_argument("--output", required=True, help="output directory")
    parser.add_argument("--ligand-residue", default="",
                        help="ligand residue name(s), comma separated; RES:CHAIN:SEQ also accepted. "
                             "Required when more than one candidate is present.")
    parser.add_argument("--ligand-name", default="LIG", help="standard 3-letter ligand name (default LIG)")
    parser.add_argument("--min-ligand-heavy-atoms", type=int, default=3)
    parser.add_argument("--ligand-reference", default="",
                        help="SDF/MOL2 reference for bond orders (recorded for topology generation)")
    parser.add_argument("--ligand-charge", type=int, default=None,
                        help="expected net ligand charge (recorded for validation)")
    parser.add_argument("--keep-additives", action="store_true",
                        help="keep buffer/additive heteroatoms in the processed complex")
    parser.add_argument("--strict", action="store_true",
                        help="refuse cofactors/additives that would be excluded instead of warning")
    args = parser.parse_args(argv)

    source = Path(args.input).resolve()
    out = Path(args.output).resolve()
    out.mkdir(parents=True, exist_ok=True)
    require(source.is_file(), f"Input structure not found: {source}")

    ligand_name = args.ligand_name.strip().upper()
    require(len(ligand_name) <= 3 and ligand_name.isalnum(),
            f"--ligand-name must be a short alphanumeric residue name, got {args.ligand_name!r}")

    atoms, conect_map, header = parse_pdb(source)
    atoms, altloc_log = resolve_altlocs(atoms)
    for atom in atoms:
        if not atom.element:
            atom.element = infer_element(atom.name, atom.resname)
    residues = build_residues(atoms)
    for residue in residues:
        residue.category = classify(residue)

    warnings: list[str] = []
    if altloc_log:
        warnings.append(f"resolved alternate locations in {len(altloc_log)} residue(s)")
    missing_elements = sorted({r.label for r in residues if any(not a.element for a in r.atoms)})
    if missing_elements:
        warnings.append(
            "element column empty and atom names ambiguous for: " + ", ".join(missing_elements[:20])
        )

    # ---- ligand selection (must be unambiguous) ---------------------------
    candidates = ligand_candidates(residues, args.min_ligand_heavy_atoms)
    requested = [token.strip() for token in args.ligand_residue.split(",") if token.strip()]
    selected: list[Residue] = []

    if requested:
        for token in requested:
            matches = _match_residue_spec(residues, token)
            if not matches:
                available = ", ".join(f"{r.label}({r.heavy_atoms} heavy)" for r in candidates) or "none"
                raise PipelineError(
                    f"Ligand selection {token!r} matched no residue. Candidates: {available}. "
                    "Use NAME, NAME:CHAIN or NAME:CHAIN:SEQ."
                )
            if len(matches) > 1:
                labels = ", ".join(r.label for r in matches)
                raise PipelineError(
                    f"Ligand selection {token!r} is ambiguous ({labels}); add chain and sequence, "
                    "for example UNL:A:501."
                )
            selected.append(matches[0])
    else:
        if not candidates:
            raise PipelineError(
                f"{source}: no ligand candidate detected (hetero residues with at least "
                f"{args.min_ligand_heavy_atoms} heavy atoms). Pass --ligand-residue to name it explicitly."
            )
        if len(candidates) > 1:
            listing = "\n".join(
                f"  - {r.label}: {r.heavy_atoms} heavy atoms, elements {','.join(sorted(r.elements))}"
                for r in candidates
            )
            raise PipelineError(
                "Ambiguous ligand: several hetero residues qualify and none was named.\n"
                f"{listing}\n"
                "Pass --ligand-residue with the intended ligand (comma separate multi-residue ligands). "
                "Silently choosing one would change the chemistry of the simulated system."
            )
        selected = candidates

    selected_keys = {r.key for r in selected}
    for residue in selected:
        if residue.category == "cofactor":
            warnings.append(f"{residue.label} is a cofactor being used as the ligand; parameterisation may need a reference")

    # ---- duplicate / chain sanity ----------------------------------------
    chain_ids = sorted({r.chain for r in residues if r.category in ("protein", "nucleic") and r.chain.strip()})
    duplicate_serials = _duplicate_serials(residues)
    if duplicate_serials:
        warnings.append("duplicate atom serial numbers were renumbered on output")

    # ---- partition residues ----------------------------------------------
    receptor_residues = [r for r in residues if r.category in ("protein", "nucleic")]
    metal_residues = [r for r in residues if r.category == "metal"]
    counter_residues = [r for r in residues if r.category == "counter_ion"]
    cofactor_residues = [r for r in residues if r.category == "cofactor" and r.key not in selected_keys]
    additive_residues = [r for r in residues if r.category in ("additive", "ligand_candidate") and r.key not in selected_keys]
    water_residues = [r for r in residues if r.category == "water"]

    if args.strict and (cofactor_residues or additive_residues):
        raise PipelineError(
            "Strict mode: the structure contains heteroatoms that would be excluded: "
            + ", ".join(r.label for r in cofactor_residues + additive_residues)
        )

    # ---- write outputs ----------------------------------------------------
    # Each file is numbered independently; CONECT records are remapped per file
    # so that ligand connectivity is correct in both ligand.pdb and the
    # combined complex file.
    processed_entries: list[tuple[Atom, str | None]] = [
        (atom, None) for residue in receptor_residues for atom in residue.atoms
    ]
    processed_entries += [
        (atom, ligand_name) for residue in selected for atom in residue.atoms
    ]
    # Only metals belong to the simulated complex. Counter ions are removed
    # here and re-added as neutralising ions by gmx genion; mixing them into
    # metals.pdb used to make the assembled complex larger than the topology.
    processed_entries += [
        (atom, None) for residue in metal_residues for atom in residue.atoms
    ]
    if args.keep_additives:
        processed_entries += [
            (atom, None)
            for residue in cofactor_residues + additive_residues
            for atom in residue.atoms
        ]

    processed = build_file(processed_entries)
    receptor = build_file([(atom, None) for r in receptor_residues for atom in r.atoms])
    ligand = build_file([(atom, ligand_name) for r in selected for atom in r.atoms])
    metals = build_file([(atom, None) for r in metal_residues for atom in r.atoms])
    counter_ions = build_file([(atom, None) for r in counter_residues for atom in r.atoms])
    cofactors = build_file([(atom, None) for r in cofactor_residues for atom in r.atoms])
    ignored = build_file(
        [(atom, None) for r in additive_residues + water_residues for atom in r.atoms]
    )

    _write_pdb(out / "processed_complex.pdb", processed.lines, remap_conect(conect_map, processed.serial_of))
    _write_pdb(out / "receptor.pdb", receptor.lines)
    _write_pdb(out / "ligand.pdb", ligand.lines, remap_conect(conect_map, ligand.serial_of))
    _write_pdb(out / "metals.pdb", metals.lines)
    _write_pdb(out / "counter_ions.pdb", counter_ions.lines)
    _write_pdb(out / "cofactors.pdb", cofactors.lines)
    _write_pdb(out / "ignored_hetero.pdb", ignored.lines)

    atom_map = [
        {
            "original_serial": atom.serial,
            "new_serial": ligand.serial_of[atom.serial],
            "atom_name": atom.name,
            "element": atom.element,
            "source_resname": residue.resname,
            "chain": residue.chain,
            "resseq": residue.resseq,
        }
        for residue in selected
        for atom in residue.atoms
    ]
    ligand_conect = remap_conect(conect_map, ligand.serial_of)

    # ---- sanity: the ligand must be present in the processed complex -----
    missing = [
        atom.serial
        for residue in selected
        for atom in residue.atoms
        if atom.serial not in processed.serial_of
    ]
    require(
        not missing,
        f"internal error: {len(missing)} ligand atoms are missing from processed_complex.pdb",
    )
    require(
        len(processed.lines) == len(processed_entries),
        "internal error: processed complex record count mismatch",
    )

    report = {
        "generated": utc_now(),
        "source": str(source),
        "ligand_name": ligand_name,
        "ligand": {
            "residues": [
                {
                    "resname": r.resname,
                    "chain": r.chain,
                    "resseq": r.resseq,
                    "atoms": len(r.atoms),
                    "heavy_atoms": r.heavy_atoms,
                    "elements": sorted(r.elements),
                }
                for r in selected
            ],
            "heavy_atoms": sum(r.heavy_atoms for r in selected),
            "connectivity_source": "pdb_conect" if ligand_conect else "none",
            "reference": args.ligand_reference or None,
            "expected_charge": args.ligand_charge,
        },
        "protein": {
            "chains": chain_ids,
            "residues": len(receptor_residues),
            "atoms": len(receptor.lines),
            "nucleic_residues": sum(1 for r in residues if r.category == "nucleic"),
        },
        "metals": [
            {"resname": r.resname, "chain": r.chain, "resseq": r.resseq, "elements": sorted(r.elements)}
            for r in metal_residues
        ],
        "counter_ions": sorted({r.resname for r in counter_residues}),
        "cofactors": [
            {"resname": r.resname, "chain": r.chain, "resseq": r.resseq, "heavy_atoms": r.heavy_atoms}
            for r in cofactor_residues
        ],
        "additives": [
            {"resname": r.resname, "chain": r.chain, "resseq": r.resseq, "heavy_atoms": r.heavy_atoms}
            for r in additive_residues
        ],
        "waters_removed": len(water_residues),
        "alternate_locations": altloc_log,
        "warnings": warnings,
    }
    write_json(out / "structure_report.json", report)
    write_json(out / "ligand_atom_map.json", {"ligand": ligand_name, "atoms": atom_map})
    with (out / "ligand_atom_map.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["original_serial", "new_serial", "atom_name", "element",
                        "source_resname", "chain", "resseq"],
        )
        writer.writeheader()
        writer.writerows(atom_map)

    _write_legacy_reports(out, report, residues, selected)

    if cofactor_residues:
        print(
            "WARNING: cofactors present but excluded from the simulated complex: "
            + ", ".join(r.label for r in cofactor_residues),
            file=sys.stderr,
        )
    if additive_residues:
        print(
            "WARNING: buffer/additive heteroatoms excluded: "
            + ", ".join(r.label for r in additive_residues[:12]),
            file=sys.stderr,
        )
    print(
        f"preprocessing complete: {len(receptor_residues)} protein/nucleic residues, "
        f"ligand {'+'.join(r.label for r in selected)} ({report['ligand']['heavy_atoms']} heavy atoms), "
        f"{len(metal_residues)} metal residue(s), {len(water_residues)} waters removed"
    )
    return 0


def _match_residue_spec(residues: list[Residue], token: str) -> list[Residue]:
    parts = [p.strip() for p in token.split(":")]
    name = parts[0].upper()
    chain = parts[1] if len(parts) > 1 else None
    resseq = parts[2] if len(parts) > 2 else None
    matches = [r for r in residues if r.resname == name]
    if chain is not None:
        matches = [r for r in matches if r.chain == chain]
    if resseq is not None:
        matches = [r for r in matches if str(r.resseq) == resseq]
    return matches


def _duplicate_serials(residues: list[Residue]) -> set[int]:
    seen: set[int] = set()
    duplicates: set[int] = set()
    for residue in residues:
        for atom in residue.atoms:
            if atom.serial in seen:
                duplicates.add(atom.serial)
            seen.add(atom.serial)
    return duplicates


def _write_legacy_reports(out: Path, report: dict, residues: list[Residue], selected: list[Residue]) -> None:
    """Human-readable report and the CSV summary used by older tooling."""
    by_category: dict[str, list[Residue]] = {}
    for residue in residues:
        by_category.setdefault(residue.category, []).append(residue)

    lines = [
        f"Source: {report['source']}",
        f"Ligand: {'+'.join(r.label for r in selected)} -> {report['ligand_name']}",
        f"Ligand heavy atoms: {report['ligand']['heavy_atoms']}",
        f"Ligand connectivity source: {report['ligand']['connectivity_source']}",
        f"Protein residues: {report['protein']['residues']} (chains {','.join(report['protein']['chains']) or '-'})",
        f"Metals: {', '.join(m['resname'] + str(m['resseq']) for m in report['metals']) or 'none'}",
        f"Counter ions: {', '.join(report['counter_ions']) or 'none'}",
        f"Cofactors excluded: {', '.join(c['resname'] + str(c['resseq']) for c in report['cofactors']) or 'none'}",
        f"Additives excluded: {', '.join(a['resname'] + str(a['resseq']) for a in report['additives']) or 'none'}",
        f"Waters removed: {report['waters_removed']}",
        f"Alternate locations resolved: {len(report['alternate_locations'])}",
        "Warnings:",
    ]
    lines += [f"  - {warning}" for warning in report["warnings"]] or ["  - none"]
    lines += [
        "",
        "Bond orders are not inferred from coordinates. Use --ligand-reference",
        "(SDF/MOL2/CCD) when the deposited CONECT records are absent or unreliable.",
    ]
    (out / "preprocessing_report.txt").write_text("\n".join(lines) + "\n")

    with (out / "preprocessing_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["key", "value"])
        writer.writerow(["source", report["source"]])
        writer.writerow(["ligand_source", "+".join(r.label for r in selected)])
        writer.writerow(["ligand_standard", report["ligand_name"]])
        writer.writerow(["ligand_heavy_atoms", report["ligand"]["heavy_atoms"]])
        writer.writerow(["ligand_connectivity", report["ligand"]["connectivity_source"]])
        writer.writerow(["metals", ",".join(m["resname"] for m in report["metals"])])
        writer.writerow(["cofactors_excluded", ",".join(c["resname"] for c in report["cofactors"])])
        writer.writerow(["additives_excluded", ",".join(a["resname"] for a in report["additives"])])
        writer.writerow(["protein_residues", report["protein"]["residues"]])
        writer.writerow(["waters_removed", report["waters_removed"]])
        writer.writerow(["altlocs_resolved", len(report["alternate_locations"])])


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2)
