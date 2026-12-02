#!/usr/bin/env python3
"""Trajectory-wide protein-ligand interaction profiling.

The previous module only checked whether PyMOL was importable and then exited,
so the pipeline could never report interactions. This implementation actually
walks the production trajectory and computes, per frame:

* hydrogen bonds (heavy-atom distance plus D-H...A angle when hydrogens exist);
* hydrophobic contacts (apolar carbon-carbon contacts);
* salt bridges (protein charged side chains against ligand partial charges
  taken from the parameterised topology);
* aromatic / pi-stacking contacts (protein ring templates against rings found
  in the ligand bond graph);
* metal coordination (metal to N/O/S of protein and ligand).

Results are aggregated into occupancies over the analysed frames and written as
CSV tables plus plots. The output keeps the ``Interaction_Signature`` /
``Frames_Occurred`` layout used by the original notebook, so existing
post-processing keeps working.

Requirements: MDAnalysis (``pip install MDAnalysis``). The module fails with an
explicit message when it is missing - it never invents interaction data.

Benchmark note: this is a geometric profiler, not PLIP. PLIP remains available
through ``trajectory_interaction_analysis_SK.py`` when the original PLIP
workflow (with its own dependencies) is preferred.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_utils import (  # noqa: E402
    PipelineError,
    nonempty_file,
    read_json,
    require,
    utc_now,
    write_csv,
    write_json,
)
from topology_manager import parse_itp_atoms  # noqa: E402

HBOND_TYPES = ("hydrogen_bond", "hydrophobic_interaction", "salt_bridge", "pi_stack", "metal_complex")

COLORS = {
    "hydrophobic_interaction": "#0000CC",
    "hydrogen_bond": "#FFD700",
    "salt_bridge": "#800080",
    "pi_cation_interaction": "#008000",
    "pi_stack": "#FF00FF",
    "metal_complex": "#CC0000",
}

PROTEIN_RINGS: dict[str, list[list[str]]] = {
    "PHE": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "TYR": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "TRP": [["CG", "CD1", "NE1", "CE2", "CD2"], ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"]],
    "HIS": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HID": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HIE": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HIP": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HSD": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HSE": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HSP": [["CG", "ND1", "CD2", "CE1", "NE2"]],
}

ACIDIC_PROTEIN = {"ASP": ["OD1", "OD2"], "GLU": ["OE1", "OE2"]}
BASIC_PROTEIN = {
    "LYS": ["NZ"],
    "ARG": ["NH1", "NH2", "NE"],
    "HIS": ["ND1", "NE2"],
    "HIP": ["ND1", "NE2"],
}

DONOR_ACCEPTOR_ELEMENTS = {"N", "O", "S"}


@dataclass
class ProfileConfig:
    structure: Path
    trajectory: Path
    ligand: str
    output: Path
    metals: list[str] = field(default_factory=list)
    ligand_itp: Path | None = None
    stride: int = 1
    max_frames: int | None = None
    hbond_distance: float = 3.5
    hbond_angle: float = 120.0
    hydrophobic_distance: float = 4.0
    salt_bridge_distance: float = 4.0
    aromatic_distance: float = 5.5
    metal_distance: float = 2.8
    min_occupancy: float = 0.0
    plot: bool = True


# --------------------------------------------------------------------------
# Structure preparation
# --------------------------------------------------------------------------

def _require_mdanalysis():
    try:
        import MDAnalysis as mda  # noqa: F401
        import numpy as np  # noqa: F401
    except Exception as error:  # pragma: no cover - environment dependent
        raise PipelineError(
            "MDAnalysis is required for trajectory interaction profiling "
            f"(import failed: {error}). Install it with `pip install MDAnalysis` "
            "or run the original PLIP workflow through trajectory_interaction_analysis_SK.py."
        ) from error
    import MDAnalysis as mda

    return mda


def _residue_label(residue) -> str:
    chain = (residue.segid or residue.chainID or "").strip()
    return f"{residue.resname}{residue.resid}{chain}"


def _element(atom) -> str:
    element = getattr(atom, "element", "") or ""
    if element:
        return str(element).upper()
    name = str(atom.name).strip()
    stripped = "".join(ch for ch in name if ch.isalpha())
    return stripped[:1].upper() if stripped else ""


def _bond_graph(atoms, cutoff: float = 1.9) -> dict[int, set[int]]:
    """Distance-based heavy-atom adjacency, built once from frame 0."""
    np = __import__("numpy")
    from MDAnalysis.lib.distances import capped_distance

    graph: dict[int, set[int]] = defaultdict(set)
    if len(atoms) == 0:
        return graph
    pairs, _ = capped_distance(
        atoms.positions.astype(np.float32),
        atoms.positions.astype(np.float32),
        max_cutoff=cutoff,
        return_distances=True,
        box=None,
    )
    for i, j in pairs:
        if i == j:
            continue
        graph[int(atoms[i].index)].add(int(atoms[j].index))
        graph[int(atoms[j].index)].add(int(atoms[i].index))
    return graph


def _find_hydrogen_attachments(universe, heavy_atoms, max_cutoff: float = 1.3):
    """Return {heavy_index: [hydrogen_index, ...]} using frame-0 distances."""
    np = __import__("numpy")
    from MDAnalysis.lib.distances import capped_distance

    hydrogens = universe.select_atoms("name H*")
    attachments: dict[int, list[int]] = defaultdict(list)
    if len(hydrogens) == 0 or len(heavy_atoms) == 0:
        return attachments
    pairs, _ = capped_distance(
        np.asarray(heavy_atoms.positions, dtype=np.float32),
        np.asarray(hydrogens.positions, dtype=np.float32),
        max_cutoff=max_cutoff,
        return_distances=True,
        box=None,
    )
    for heavy_local, hydrogen_local in pairs:
        heavy_index = int(heavy_atoms[heavy_local].index)
        hydrogen_index = int(hydrogens[hydrogen_local].index)
        attachments[heavy_index].append(hydrogen_index)
    return attachments


def _find_cycles(graph: dict[int, set[int]], max_length: int = 6, limit: int = 40) -> list[list[int]]:
    """Small ring systems in the ligand bond graph (aromatic ring candidates)."""
    cycles: set[tuple[int, ...]] = set()
    nodes = sorted(graph)
    for start in nodes:
        stack = [(start, [start])]
        while stack:
            node, path = stack.pop()
            for neighbour in graph.get(node, ()):  # type: ignore[union-attr]
                if neighbour == start and len(path) >= 4:
                    cycles.add(tuple(sorted(path)))
                elif neighbour not in path and len(path) < max_length:
                    stack.append((neighbour, path + [neighbour]))
            if len(cycles) >= limit:
                break
        if len(cycles) >= limit:
            break
    return [list(cycle) for cycle in sorted(cycles, key=lambda c: (len(c), c))]


# --------------------------------------------------------------------------
# Interaction detection
# --------------------------------------------------------------------------

def _angle_degrees(a, b, c, np) -> float:
    """Angle at ``b`` in degrees, formed by points a-b-c."""
    ba = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    bc = np.asarray(c, dtype=float) - np.asarray(b, dtype=float)
    na = np.linalg.norm(ba)
    nc = np.linalg.norm(bc)
    if na == 0 or nc == 0:
        return 180.0
    cosine = float(np.clip(np.dot(ba, bc) / (na * nc), -1.0, 1.0))
    return float(np.degrees(np.arccos(cosine)))


def _ring_normal(positions, np):
    centred = np.asarray(positions, dtype=float) - np.mean(positions, axis=0)
    if len(centred) < 3:
        return np.array([0.0, 0.0, 1.0])
    _, _, vh = np.linalg.svd(centred)
    return vh[-1]


def profile(config: ProfileConfig) -> dict:
    mda = _require_mdanalysis()
    np = __import__("numpy")
    from MDAnalysis.lib.distances import capped_distance

    log_lines: list[str] = []

    def note(message: str) -> None:
        log_lines.append(message)

    universe = mda.Universe(str(config.structure), str(config.trajectory))
    ligand_atoms = universe.select_atoms(f"resname {config.ligand}")
    if len(ligand_atoms) == 0:
        raise PipelineError(f"no atoms with residue name {config.ligand!r} in {config.structure}")

    protein_atoms = universe.select_atoms("protein")
    if len(protein_atoms) == 0:
        raise PipelineError(
            "MDAnalysis found no protein atoms; check that the topology is a GROMACS "
            "structure with standard residue names"
        )

    metal_resnames = [name.upper() for name in config.metals]
    metal_atoms = (
        universe.select_atoms("resname " + " ".join(metal_resnames)) if metal_resnames else None
    )

    ligand_charge: dict[int, float] = {}
    ligand_bonds: dict[int, set[int]] = defaultdict(set)
    if config.ligand_itp and config.ligand_itp.is_file():
        itp_atoms = parse_itp_atoms(config.ligand_itp)
        if len(itp_atoms) == len(ligand_atoms):
            for offset, atom in enumerate(itp_atoms):
                ligand_charge[int(ligand_atoms[offset].index)] = atom.charge
            note(f"ligand partial charges read from {config.ligand_itp.name} ({len(itp_atoms)} atoms)")
        else:
            note(
                f"ligand topology has {len(itp_atoms)} atoms but the trajectory has "
                f"{len(ligand_atoms)}; charge-based salt bridges disabled"
            )
    if not ligand_charge:
        # Fall back to formal-charge atom-name rules.
        for atom in ligand_atoms:
            name = str(atom.name).upper()
            if name.startswith(("O1", "O2", "OD", "OE", "O3P", "O2P")):
                ligand_charge[int(atom.index)] = -0.5
            elif name.startswith(("N1", "NZ", "NH")):
                ligand_charge[int(atom.index)] = 0.5
        if ligand_charge:
            note("ligand charges inferred from atom names (no usable topology charges)")

    # ---- atom role sets ---------------------------------------------------
    protein_indices = [int(atom.index) for atom in protein_atoms]
    ligand_indices = [int(atom.index) for atom in ligand_atoms]
    roles = {
        "donor_acceptor": {
            int(atom.index) for atom in itertools.chain(protein_atoms, ligand_atoms)
            if _element(atom) in DONOR_ACCEPTOR_ELEMENTS
        },
        "apolar_carbon": set(),
        "acidic": set(),
        "basic": set(),
    }

    # Bond graphs are built from real AtomGroups (frame 0), never from a
    # generator: distances and global indices are required.
    complex_atoms = universe.atoms[protein_indices + ligand_indices]
    heavy_graph = _bond_graph(complex_atoms)
    ligand_graph = _bond_graph(ligand_atoms)

    for atom in itertools.chain(protein_atoms, ligand_atoms):
        index = int(atom.index)
        if _element(atom) != "C":
            continue
        neighbours = heavy_graph.get(index, set())
        if all(_element(universe.atoms[n]) in ("C", "H", "S") for n in neighbours) and neighbours:
            roles["apolar_carbon"].add(index)
    for residue in protein_atoms.residues:
        names_acidic = ACIDIC_PROTEIN.get(residue.resname.upper(), [])
        names_basic = BASIC_PROTEIN.get(residue.resname.upper(), [])
        for atom in residue.atoms:
            if atom.name.strip() in names_acidic:
                roles["acidic"].add(int(atom.index))
            if atom.name.strip() in names_basic:
                roles["basic"].add(int(atom.index))
    ligand_anionic = {i for i, q in ligand_charge.items() if q <= -0.4}
    ligand_cationic = {i for i, q in ligand_charge.items() if q >= 0.4}

    attachments = _find_hydrogen_attachments(
        universe, universe.atoms[protein_indices + ligand_indices]
    )
    hbond_mode = "donor-H...acceptor (distance + angle)" if attachments else "heavy-atom donor...acceptor distance only"
    note(f"hydrogen-bond criterion: {hbond_mode}")

    # ---- ring definitions -------------------------------------------------
    protein_rings: list[tuple[str, str, list[int]]] = []
    for residue in protein_atoms.residues:
        templates = PROTEIN_RINGS.get(residue.resname.upper())
        if not templates:
            continue
        names = {atom.name.strip(): int(atom.index) for atom in residue.atoms}
        for ring in templates:
            indices = [names[name] for name in ring if name in names]
            if len(indices) == len(ring):
                protein_rings.append((_residue_label(residue), "protein", indices))

    ligand_ring_indices = _find_cycles(ligand_graph)
    ligand_rings: list[tuple[str, str, list[int]]] = []
    ligand_residue = ligand_atoms.residues[0] if len(ligand_atoms.residues) else None
    ligand_label = _residue_label(ligand_residue) if ligand_residue is not None else config.ligand
    for cycle in ligand_ring_indices:
        ligand_rings.append((ligand_label, "ligand", cycle))
    note(f"aromatic candidates: {len(protein_rings)} protein ring(s), {len(ligand_rings)} ligand ring(s)")

    # ---- per-frame scan ---------------------------------------------------
    interaction_frames: dict[tuple[str, str, str], set[int]] = defaultdict(set)
    interaction_distance: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    interaction_detail: dict[tuple[str, str, str], dict] = {}
    frame_counts: list[dict] = []
    total_frames = 0

    trajectory = universe.trajectory[:: config.stride]
    for frame_index, _ts in enumerate(trajectory):
        if config.max_frames is not None and frame_index >= config.max_frames:
            break
        total_frames += 1
        time_ps = float(universe.trajectory.time)
        protein_positions = np.asarray(protein_atoms.positions, dtype=np.float32)
        ligand_positions = np.asarray(ligand_atoms.positions, dtype=np.float32)
        positions = np.asarray(universe.atoms.positions)
        per_type_counts = defaultdict(int)

        # hydrogen bonds
        pairs, distances = capped_distance(
            ligand_positions, protein_positions, max_cutoff=config.hbond_distance, return_distances=True
        )
        for (lig_local, prot_local), distance in zip(pairs, distances):
            lig_atom = ligand_atoms[lig_local]
            prot_atom = protein_atoms[prot_local]
            lig_index = int(lig_atom.index)
            prot_index = int(prot_atom.index)
            if lig_index not in roles["donor_acceptor"] or prot_index not in roles["donor_acceptor"]:
                continue
            valid = False
            if attachments:
                for donor_index, acceptor_index in ((lig_index, prot_index), (prot_index, lig_index)):
                    for hydrogen in attachments.get(donor_index, []):
                        angle = _angle_degrees(
                            positions[donor_index], positions[hydrogen], positions[acceptor_index], np
                        )
                        if angle >= config.hbond_angle:
                            valid = True
                            break
                    if valid:
                        break
            else:
                valid = True
            if not valid:
                continue
            key = ("hydrogen_bond", _residue_label(prot_atom.residue), ligand_label)
            interaction_frames[key].add(total_frames)
            interaction_distance[key].append(float(distance) / 10.0)
            interaction_detail.setdefault(
                key,
                {
                    "protein_atom": prot_atom.name.strip(),
                    "ligand_atom": lig_atom.name.strip(),
                },
            )
            per_type_counts["hydrogen_bond"] += 1

        # hydrophobic contacts
        apolar_ligand = [i for i in ligand_indices if i in roles["apolar_carbon"]]
        apolar_protein = [i for i in protein_indices if i in roles["apolar_carbon"]]
        if apolar_ligand and apolar_protein:
            ligand_sub = universe.atoms[apolar_ligand]
            protein_sub = universe.atoms[apolar_protein]
            pairs, distances = capped_distance(
                np.asarray(ligand_sub.positions, dtype=np.float32),
                np.asarray(protein_sub.positions, dtype=np.float32),
                max_cutoff=config.hydrophobic_distance,
                return_distances=True,
            )
            for (lig_local, prot_local), distance in zip(pairs, distances):
                lig_atom = ligand_sub[lig_local]
                prot_atom = protein_sub[prot_local]
                key = ("hydrophobic_interaction", _residue_label(prot_atom.residue), ligand_label)
                interaction_frames[key].add(total_frames)
                interaction_distance[key].append(float(distance) / 10.0)
                interaction_detail.setdefault(
                    key,
                    {"protein_atom": prot_atom.name.strip(), "ligand_atom": lig_atom.name.strip()},
                )
                per_type_counts["hydrophobic_interaction"] += 1

        # salt bridges
        if roles["acidic"] and roles["basic"]:
            for positively_charged, negatively_charged, protein_side in (
                (roles["basic"], ligand_anionic, "protein"),
                (ligand_cationic, roles["acidic"], "protein"),
            ):
                if not positively_charged or not negatively_charged:
                    continue
                pos_atoms = universe.atoms[sorted(positively_charged)]
                neg_atoms = universe.atoms[sorted(negatively_charged)]
                pairs, distances = capped_distance(
                    np.asarray(pos_atoms.positions, dtype=np.float32),
                    np.asarray(neg_atoms.positions, dtype=np.float32),
                    max_cutoff=config.salt_bridge_distance,
                    return_distances=True,
                )
                for (pos_local, neg_local), distance in zip(pairs, distances):
                    pos_atom = pos_atoms[pos_local]
                    neg_atom = neg_atoms[neg_local]
                    protein_atom = pos_atom if protein_side == "protein" else neg_atom
                    ligand_atom = neg_atom if protein_side == "protein" else pos_atom
                    key = ("salt_bridge", _residue_label(protein_atom.residue), ligand_label)
                    interaction_frames[key].add(total_frames)
                    interaction_distance[key].append(float(distance) / 10.0)
                    interaction_detail.setdefault(
                        key,
                        {
                            "protein_atom": protein_atom.name.strip(),
                            "ligand_atom": ligand_atom.name.strip(),
                        },
                    )
                    per_type_counts["salt_bridge"] += 1

        # aromatic / pi-stacking
        if protein_rings and ligand_rings:
            for protein_label, _, protein_ring in protein_rings:
                protein_centroid = positions[protein_ring].mean(axis=0)
                protein_normal = _ring_normal(positions[protein_ring], np)
                for ligand_ring_label, _, ligand_ring in ligand_rings:
                    ligand_centroid = positions[ligand_ring].mean(axis=0)
                    distance = float(np.linalg.norm(protein_centroid - ligand_centroid))
                    if distance > config.aromatic_distance:
                        continue
                    ligand_normal = _ring_normal(positions[ligand_ring], np)
                    angle = float(np.degrees(np.arccos(
                        np.clip(abs(float(np.dot(protein_normal, ligand_normal))), -1.0, 1.0)
                    )))
                    key = ("pi_stack", protein_label, ligand_ring_label)
                    interaction_frames[key].add(total_frames)
                    interaction_distance[key].append(distance / 10.0)
                    interaction_detail.setdefault(key, {"ring_angle_deg": round(angle, 1)})
                    per_type_counts["pi_stack"] += 1

        # metal coordination
        if metal_atoms is not None and len(metal_atoms):
            candidates = universe.atoms[
                [i for i in protein_indices + ligand_indices if i in roles["donor_acceptor"]]
            ]
            for metal in metal_atoms:
                metal_position = positions[int(metal.index)].reshape(1, 3).astype(np.float32)
                pairs, distances = capped_distance(
                    metal_position,
                    np.asarray(candidates.positions, dtype=np.float32),
                    max_cutoff=config.metal_distance,
                    return_distances=True,
                )
                for (_, candidate_local), distance in zip(pairs, distances):
                    candidate = candidates[candidate_local]
                    is_ligand = int(candidate.index) in set(ligand_indices)
                    partner_label = ligand_label if is_ligand else _residue_label(candidate.residue)
                    key = ("metal_complex", partner_label, f"{metal.resname}{metal.resid}")
                    interaction_frames[key].add(total_frames)
                    interaction_distance[key].append(float(distance) / 10.0)
                    interaction_detail.setdefault(
                        key, {"protein_atom": candidate.name.strip(), "ligand_atom": ""}
                    )
                    per_type_counts["metal_complex"] += 1

        if per_type_counts:
            frame_counts.append(
                {"frame": total_frames, "time_ps": time_ps, **per_type_counts}
            )

    if total_frames == 0:
        raise PipelineError("the trajectory contained no frames to analyse")

    rows = []
    for key, frames in interaction_frames.items():
        interaction_type, partner, ligand_side = key
        percentage = 100.0 * len(frames) / total_frames
        if percentage < config.min_occupancy:
            continue
        distances = interaction_distance[key]
        rows.append(
            {
                "Interaction_Signature": f"{interaction_type}:{partner}->{ligand_side}",
                "Interaction_type": interaction_type,
                "Partner_residue": partner,
                "Ligand_residue": ligand_side,
                "Frames_Occurred": len(frames),
                "Total_Frames": total_frames,
                "Percentage": round(percentage, 2),
                "Mean_distance_nm": round(sum(distances) / len(distances), 3) if distances else "",
                "Min_distance_nm": round(min(distances), 3) if distances else "",
                "Protein_atom": interaction_detail.get(key, {}).get("protein_atom", ""),
                "Ligand_atom": interaction_detail.get(key, {}).get("ligand_atom", ""),
                "Ring_angle_deg": interaction_detail.get(key, {}).get("ring_angle_deg", ""),
            }
        )
    rows.sort(key=lambda row: (-row["Percentage"], row["Interaction_type"], row["Partner_residue"]))

    output = Path(config.output)
    output.mkdir(parents=True, exist_ok=True)

    write_csv(
        output / "interactions_summary.csv",
        ["Interaction_Signature", "Frames_Occurred", "Percentage"],
        [[row["Interaction_Signature"], row["Frames_Occurred"], row["Percentage"]] for row in rows],
    )
    write_csv(
        output / f"{config.ligand}_md_interactions.csv",
        ["Interaction_Signature", "Frames_Occurred", "Percentage"],
        [[row["Interaction_Signature"], row["Frames_Occurred"], row["Percentage"]] for row in rows],
    )
    write_csv(
        output / "interaction_pairs.csv",
        list(rows[0].keys()) if rows else ["Interaction_Signature"],
        [[row[column] for column in rows[0]] for row in rows] if rows else [],
    )

    residue_rows: dict[tuple[str, str], set[int]] = defaultdict(set)
    for key, frames in interaction_frames.items():
        residue_rows[(key[0], key[1])].update(frames)
    write_csv(
        output / "interaction_occupancy.csv",
        ["Interaction_type", "Residue_involved", "Percentage"],
        [
            [interaction_type, residue, round(100.0 * len(frames) / total_frames, 2)]
            for (interaction_type, residue), frames in sorted(residue_rows.items())
        ],
    )
    write_csv(
        output / "frame_interactions.csv",
        ["frame", "time_ps", *HBOND_TYPES],
        [[row.get("frame"), round(row.get("time_ps", 0.0), 3)]
         + [row.get(kind, 0) for kind in HBOND_TYPES] for row in frame_counts],
    )

    per_type: dict[str, int] = defaultdict(int)
    for row in rows:
        per_type[row["Interaction_type"]] += 1
    report = {
        "generated": utc_now(),
        "structure": str(config.structure),
        "trajectory": str(config.trajectory),
        "ligand": config.ligand,
        "ligand_residue_label": ligand_label,
        "metals": metal_resnames,
        "frames_analysed": total_frames,
        "stride": config.stride,
        "criteria": {
            "hbond": f"{config.hbond_distance} A" + (f", angle {config.hbond_angle} deg" if attachments else " (no hydrogens)"),
            "hydrophobic": f"{config.hydrophobic_distance} A",
            "salt_bridge": f"{config.salt_bridge_distance} A",
            "pi_stack": f"{config.aromatic_distance} A centroid distance",
            "metal": f"{config.metal_distance} A",
        },
        "n_interacting_pairs": len(rows),
        "pairs_per_type": dict(per_type),
        "notes": log_lines,
        "caveat": (
            "Geometric interaction profiling of a classical MD trajectory. Occupancies are "
            "descriptive; they are not binding free energies."
        ),
    }
    write_json(output / "interaction_report.json", report)
    with (output / "interaction_report.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"Interaction profiling for {config.ligand}\n")
        handle.write(f"Frames analysed: {total_frames} (stride {config.stride})\n")
        handle.write("Criteria: " + json.dumps(report["criteria"], indent=2) + "\n")
        handle.write(f"Interacting pairs: {len(rows)}\n")
        for note_line in log_lines:
            handle.write(f"note: {note_line}\n")
        handle.write("\nTop interactions:\n")
        for row in rows[:20]:
            handle.write(
                f"  {row['Interaction_Signature']:<60} {row['Percentage']:6.2f}%  "
                f"({row['Frames_Occurred']}/{total_frames})\n"
            )

    if config.plot:
        _plot(output, rows, total_frames, log_lines)

    return report


def _plot(output: Path, rows: list[dict], total_frames: int, notes: list[str]) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
    except Exception as error:  # pragma: no cover - environment dependent
        notes.append(f"matplotlib unavailable, interaction plot skipped: {error}")
        return
    if not rows:
        return
    top = rows[:25]
    figure, axis = plt.subplots(figsize=(9.0, max(4.0, 0.32 * len(top))), dpi=150)
    labels = [row["Interaction_Signature"] for row in top]
    values = [row["Percentage"] for row in top]
    colors = [COLORS.get(row["Interaction_type"], "gray") for row in top]
    axis.barh(range(len(top)), values, color=colors)
    axis.set_yticks(range(len(top)))
    axis.set_yticklabels(labels, fontsize=7)
    axis.invert_yaxis()
    axis.set_xlabel(f"Occupancy (% of {total_frames} frames)")
    axis.set_title("Protein-ligand interactions")
    axis.set_xlim(0, 100)
    handles = [Patch(color=color, label=kind.replace("_", " ")) for kind, color in COLORS.items()]
    axis.legend(handles=handles, fontsize=6, loc="lower right")
    figure.tight_layout()
    target = output / "interaction_occupancy.png"
    figure.savefig(target)
    plt.close(figure)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Trajectory-wide protein-ligand interaction profiling")
    parser.add_argument("--dir", default="", help="complex directory (defaults to the trajectory's directory)")
    parser.add_argument("--structure", default="", help="topology/coordinates, e.g. md.gro")
    parser.add_argument("--trajectory", default="md_fit.xtc")
    parser.add_argument("--ligand", default="LIG")
    parser.add_argument("--metal", action="append", default=[], help="metal residue name (repeatable)")
    parser.add_argument("--ligand-itp", default="ligand.itp")
    parser.add_argument("--output", default="07_Analysis/Interaction_Profiling")
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--max-frames", type=int, default=None)
    parser.add_argument("--min-occupancy", type=float, default=0.0)
    parser.add_argument("--no-plots", action="store_true")
    # Accepted for CLI compatibility with the original wrapper; not required.
    parser.add_argument("--xtc", default="")
    parser.add_argument("--tpr", default="")
    parser.add_argument("--ndx", default="")
    args = parser.parse_args(argv)

    base = Path(args.dir).resolve() if args.dir else Path(args.xtc or args.trajectory).resolve().parent
    structure = Path(args.structure).resolve() if args.structure else base / "md.gro"
    trajectory = Path(args.xtc).resolve() if args.xtc else (base / args.trajectory).resolve()

    metals = list(args.metal)
    if not metals:
        groups = read_json(base / "index_groups.json", default={}) or {}
        metals = [site["resname"] for site in groups.get("metal_sites", [])]

    config = ProfileConfig(
        structure=structure,
        trajectory=trajectory,
        ligand=args.ligand.upper(),
        output=Path(args.output) if Path(args.output).is_absolute() else base / args.output,
        metals=metals,
        ligand_itp=(base / args.ligand_itp) if (base / args.ligand_itp).is_file() else None,
        stride=max(1, args.stride),
        max_frames=args.max_frames,
        min_occupancy=args.min_occupancy,
        plot=not args.no_plots,
    )
    try:
        require(nonempty_file(config.structure), f"structure missing: {config.structure}")
        require(nonempty_file(config.trajectory), f"trajectory missing: {config.trajectory}")
        report = profile(config)
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 3
    print(
        f"interaction profiling complete: {report['frames_analysed']} frames, "
        f"{report['n_interacting_pairs']} interacting pairs"
    )
    print(f"results in {config.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
