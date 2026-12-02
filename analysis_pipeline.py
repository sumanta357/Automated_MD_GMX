#!/usr/bin/env python3
"""RMSD, RMSF, ligand RMSD, clustering and representative-pose extraction.

Design rules
------------
* Every GROMACS call receives an explicit selection from the *single* shared
  index file; nothing relies on interactive prompts or on group numbers that
  shift between systems.
* Protein backbone and C-alpha RMSD are separate calculations.
* Two distinct ligand RMSDs are produced and labelled as such:
  - ``ligand_protein_aligned``: frames least-squares fitted on the protein
    backbone, then the ligand displacement is measured without fitting the
    ligand itself;
  - ``ligand_internal``: frames fitted on the ligand, measuring internal
    conformational change.
* Clustering uses the complex group (``Protein_Ligand`` or
  ``Protein_Ligand_Metal``) and extracts, for every cluster, exactly one
  combined PDB of the cluster's central structure - a real trajectory frame,
  never an averaged structure.
* Plots are generated when matplotlib is importable; when it is not, the run
  records that plots were skipped instead of failing or pretending otherwise.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_utils import (  # noqa: E402
    PipelineError,
    nonempty_file,
    parse_gro,
    parse_ndx,
    read_json,
    require,
    run,
    tail,
    utc_now,
    write_csv,
    write_json,
    xvg_data,
)

RMSD_DIR = "RMSD"
RMSF_DIR = "RMSF"
LIGAND_DIR = "Ligand_RMSD"
CLUSTER_DIR = "Clustering"
REP_DIR = "representatives"
PLOT_DIR = "Plots"


@dataclass
class AnalysisInputs:
    gmx: str
    tpr: Path
    xtc: Path
    ndx: Path
    ligand: str
    reference_pdb: Path | None = None
    cluster_group: str = "Protein_Ligand"
    complex_group: str = "Protein_Ligand"
    metal_present: bool = False
    start_time: float | None = None
    end_time: float | None = None
    dt: float | None = None
    cutoff: float = 0.25
    method: str = "gromos"
    skip_clustering: bool = False
    skip_rmsf: bool = False
    make_plots: bool = True


@dataclass
class Manifest:
    files: dict[str, dict] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    summary: dict = field(default_factory=dict)

    def add(self, path: Path, **extra) -> None:
        entry = {"bytes": path.stat().st_size if path.is_file() else 0}
        entry.update(extra)
        self.files[str(path)] = entry

    def as_dict(self) -> dict:
        return {
            "generated": utc_now(),
            "files": self.files,
            "warnings": self.warnings,
            "summary": self.summary,
        }


def _gmx(inp: AnalysisInputs, args: list[str], stdin: str, log: Path, cwd: Path):
    proc = run([inp.gmx, *args], cwd=cwd, log=log, stdin=stdin, check=False)
    if proc.returncode != 0:
        raise PipelineError(
            "GROMACS command failed: " + " ".join([inp.gmx, *args]) + "\n" + tail(proc.stdout)
        )
    return proc


def _time_args(inp: AnalysisInputs) -> list[str]:
    args: list[str] = []
    if inp.start_time is not None:
        args += ["-b", str(inp.start_time)]
    if inp.end_time is not None:
        args += ["-e", str(inp.end_time)]
    if inp.dt is not None:
        args += ["-dt", str(inp.dt)]
    return args


def check_groups(inp: AnalysisInputs, required: list[str]) -> dict[str, list[int]]:
    groups = dict(parse_ndx(inp.ndx))
    missing = [name for name in required if name not in groups]
    if missing:
        raise PipelineError(
            f"index file {inp.ndx} has no group(s) {missing}. Available groups: {sorted(groups)}. "
            "Re-run index_manager.py so that every downstream analysis shares one validated index."
        )
    return groups


def xvg_to_csv(xvg: Path, csv_path: Path, header: list[str]) -> int:
    data = xvg_data(xvg)
    rows = list(zip(*data.columns))

    def clean(value: float) -> float | str:
        return value

    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        for row in rows:
            writer.writerow([clean(value) for value in row])
    return len(rows)


def statistics(values: list[float]) -> dict:
    if not values:
        return {"n": 0}
    mean = sum(values) / len(values)
    variance = sum((v - mean) ** 2 for v in values) / len(values)
    return {
        "n": len(values),
        "mean": mean,
        "std": variance ** 0.5,
        "min": min(values),
        "max": max(values),
    }


def run_rmsd(inp: AnalysisInputs, out: Path, log: Path, manifest: Manifest) -> dict:
    """Backbone, C-alpha and both ligand RMSD workflows."""
    directory = out / RMSD_DIR
    directory.mkdir(parents=True, exist_ok=True)
    ligand_dir = out / LIGAND_DIR
    ligand_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict] = {}
    time_args = _time_args(inp)

    jobs = [
        ("protein_backbone", "Backbone Backbone", directory / "protein_backbone_rmsd.xvg",
         "protein backbone RMSD (fit: Backbone, calc: Backbone)"),
        ("protein_ca", "Backbone Protein-CA", directory / "protein_ca_rmsd.xvg",
         "C-alpha RMSD after backbone fit (fit: Backbone, calc: Protein-CA)"),
        ("ligand_protein_aligned", "Backbone Ligand", ligand_dir / "ligand_protein_aligned_rmsd.xvg",
         "ligand displacement after protein fit (fit: Backbone, calc: Ligand, ligand not fitted)"),
        ("ligand_internal", "Ligand Ligand", ligand_dir / "ligand_internal_rmsd.xvg",
         "internal ligand RMSD after ligand fit (fit: Ligand, calc: Ligand)"),
    ]

    for key, selection, xvg_path, description in jobs:
        _gmx(
            inp,
            ["rms", "-s", str(inp.tpr), "-f", str(inp.xtc), "-n", str(inp.ndx),
             "-o", str(xvg_path), "-tu", "ns", "-xvg", "none", "-fit", "rot+trans", *time_args],
            stdin=selection + "\n",
            log=log,
            cwd=out,
        )
        require(nonempty_file(xvg_path, 20), f"{xvg_path} was not produced")
        csv_path = xvg_path.with_suffix(".csv")
        rows = xvg_to_csv(xvg_path, csv_path, ["time_ns", "rmsd_nm"])
        data = xvg_data(xvg_path)
        stats = statistics(data.columns[1] if len(data.columns) > 1 else [])
        stats_path = xvg_path.with_suffix(".statistics.json")
        write_json(stats_path, {"metric": key, "description": description, **stats})
        results[key] = stats
        manifest.add(xvg_path, rows=rows, description=description)
        manifest.add(csv_path, rows=rows)
        manifest.add(stats_path)
        require(rows > 0, f"{xvg_path} contains no data rows")

    # Per-atom ligand displacement (stable atom order from the topology).
    mol_xvg = ligand_dir / "ligand_protein_aligned_per_atom.xvg"
    try:
        _gmx(
            inp,
            ["rms", "-s", str(inp.tpr), "-f", str(inp.xtc), "-n", str(inp.ndx),
             "-o", str(ligand_dir / "ligand_per_atom_mean.xvg"), "-mol", str(mol_xvg),
             "-xvg", "none", "-fit", "rot+trans", *time_args],
            stdin="Backbone Ligand\n",
            log=log,
            cwd=out,
        )
        if nonempty_file(mol_xvg, 20):
            data = xvg_data(mol_xvg)
            # -mol writes time in the first column, then one column per atom.
            atom_columns = data.columns[1:] if len(data.columns) > 1 else []
            labels = _ligand_atom_labels(out, len(atom_columns))
            rows = []
            for index, column in enumerate(atom_columns):
                label = labels[index] if index < len(labels) else f"atom_{index + 1}"
                rows.append([index + 1, label, statistics(column).get("mean", ""),
                             statistics(column).get("max", "")])
            csv_path = ligand_dir / "ligand_per_atom_rmsd.csv"
            write_csv(csv_path, ["atom_index", "atom_name", "mean_rmsd_nm", "max_rmsd_nm"], rows)
            manifest.add(mol_xvg)
            manifest.add(csv_path, rows=len(rows))
    except PipelineError as error:
        manifest.warnings.append(f"per-atom ligand RMSD skipped: {error}")

    return results


def _ligand_atom_labels(out: Path, count: int) -> list[str]:
    mapping = read_json(out.parent / "01_Preprocessing" / "ligand_atom_map.json", default=None)
    if mapping and isinstance(mapping.get("atoms"), list):
        return [entry["atom_name"] for entry in mapping["atoms"]][:count]
    reference = out.parent / "01_Preprocessing" / "ligand.pdb"
    if reference.is_file():
        names = [
            line[12:16].strip()
            for line in reference.read_text(errors="replace").splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
        return names[:count]
    return [f"atom_{i + 1}" for i in range(count)]


def run_rmsf(inp: AnalysisInputs, out: Path, log: Path, manifest: Manifest) -> dict:
    directory = out / RMSF_DIR
    directory.mkdir(parents=True, exist_ok=True)
    xvg_path = directory / "protein_ca_rmsf.xvg"
    _gmx(
        inp,
        ["rmsf", "-s", str(inp.tpr), "-f", str(inp.xtc), "-n", str(inp.ndx),
         "-o", str(xvg_path), "-res", "-xvg", "none", *_time_args(inp)],
        stdin="Protein-CA\n",
        log=log,
        cwd=out,
    )
    require(nonempty_file(xvg_path, 20), f"{xvg_path} was not produced")
    data = xvg_data(xvg_path)
    csv_path = directory / "protein_ca_rmsf.csv"
    rows = xvg_to_csv(xvg_path, csv_path, ["residue", "rmsf_nm"])
    values = data.columns[1] if len(data.columns) > 1 else []
    peak = max(range(len(values)), key=lambda i: values[i]) if values else None
    stats = statistics(values)
    stats_path = directory / "protein_ca_rmsf.statistics.json"
    write_json(stats_path, {
        "metric": "protein_ca_rmsf",
        "description": "per-residue C-alpha RMSF",
        "peak_residue_index": peak,
        "peak_residue": data.columns[0][peak] if peak is not None else None,
        **stats,
    })
    manifest.add(xvg_path, rows=rows)
    manifest.add(csv_path, rows=rows)
    manifest.add(stats_path)
    require(rows > 0, f"{xvg_path} contains no data rows")
    return stats


def run_clustering(inp: AnalysisInputs, out: Path, log: Path, manifest: Manifest) -> dict:
    """Cluster on the complex group and extract one combined PDB per cluster."""
    directory = out / CLUSTER_DIR
    directory.mkdir(parents=True, exist_ok=True)
    reps = directory / REP_DIR
    reps.mkdir(parents=True, exist_ok=True)

    groups = check_groups(inp, [inp.cluster_group])
    n_atoms_in_group = len(groups[inp.cluster_group])

    cluster_traj = directory / "cluster_centers.xtc"
    clid_xvg = directory / "cluster_ids.xvg"
    sizes_xvg = directory / "cluster_sizes.xvg"
    dist_xvg = directory / "rmsd_distribution.xvg"

    _gmx(
        inp,
        ["cluster", "-s", str(inp.tpr), "-f", str(inp.xtc), "-n", str(inp.ndx),
         "-cutoff", str(inp.cutoff), "-method", inp.method,
         "-cl", str(cluster_traj), "-clid", str(clid_xvg), "-sz", str(sizes_xvg),
         "-dist", str(dist_xvg), "-g", str(directory / "cluster.log"),
         "-xvg", "none", *_time_args(inp)],
        stdin=f"{inp.cluster_group}\n",
        log=log,
        cwd=out,
    )
    require(nonempty_file(cluster_traj), "gmx cluster produced no central-structure trajectory")

    # One combined structure per cluster, taken from the cluster's central
    # (medoid) frame, which gmx cluster writes when -av is not requested.
    _gmx(
        inp,
        ["trjconv", "-s", str(inp.tpr), "-f", str(cluster_traj), "-n", str(inp.ndx),
         "-sep", "-o", str(directory / "cluster.pdb")],
        stdin=f"{inp.cluster_group}\n",
        log=log,
        cwd=out,
    )

    populations = _cluster_populations(sizes_xvg, clid_xvg)
    extracted: list[dict] = []
    for produced in sorted(directory.glob("cluster*.pdb"), key=_natural_key):
        if produced.name == "cluster_centers.pdb":
            continue
        match = re.search(r"(\d+)", produced.stem)
        if not match:
            continue
        index = int(match.group(1))
        cluster_id = index + 1
        target = reps / f"cluster_{cluster_id:02d}.pdb"
        produced.replace(target)
        atoms = _count_pdb_atoms(target)
        entry = {
            "cluster": cluster_id,
            "file": str(target),
            "atoms": atoms,
            "expected_atoms": n_atoms_in_group,
            "population_fraction": populations.get(cluster_id),
            "source": "central structure of the cluster (actual trajectory frame)",
            "group": inp.cluster_group,
            "includes_metal": inp.cluster_group.endswith("_Metal"),
        }
        if atoms != n_atoms_in_group:
            entry["warning"] = "atom count differs from the clustering group size"
            manifest.warnings.append(f"cluster {cluster_id}: atom count {atoms} != {n_atoms_in_group}")
        if inp.ligand and not _pdb_has_residue(target, inp.ligand):
            entry["warning"] = f"ligand residue {inp.ligand} not found in the representative structure"
            manifest.warnings.append(f"cluster {cluster_id}: ligand missing from representative PDB")
        extracted.append(entry)
        manifest.add(target, rows=atoms, cluster=cluster_id)

    require(bool(extracted), "no representative structures were extracted")
    representative = {
        "generated": utc_now(),
        "cluster_group": inp.cluster_group,
        "metal_included": inp.cluster_group.endswith("_Metal"),
        "method": inp.method,
        "cutoff_nm": inp.cutoff,
        "clusters": extracted,
        "note": (
            "Each file is one combined complex (protein + ligand, plus metals when the metal "
            "group was used) extracted from the central frame of that cluster. Averaged or "
            "artificial poses are never written."
        ),
    }
    write_json(directory / "representatives.json", representative)
    manifest.add(directory / "representatives.json")
    for name in ("cluster_ids.xvg", "cluster_sizes.xvg", "rmsd_distribution.xvg", "cluster.log"):
        path = directory / name
        if path.is_file():
            manifest.add(path)

    return {
        "n_clusters": len(extracted),
        "cluster_group": inp.cluster_group,
        "largest_cluster_fraction": max(
            (entry.get("population_fraction") or 0.0) for entry in extracted
        ),
    }


def _cluster_populations(sizes_xvg: Path, clid_xvg: Path) -> dict[int, float]:
    """Population fraction per cluster (1-based cluster ids)."""
    populations: dict[int, float] = {}
    if sizes_xvg.is_file():
        data = xvg_data(sizes_xvg)
        for index in range(data.n_rows):
            cluster_id = int(data.columns[1][index]) if len(data.columns) > 1 else index + 1
            value = data.columns[0][index] if data.columns else 0.0
            populations[cluster_id] = float(value)
        total = sum(populations.values()) * 100.0
        if total > 0:
            return {cid: value * 100.0 / total for cid, value in populations.items()}
        return populations
    if clid_xvg.is_file():
        data = xvg_data(clid_xvg)
        ids = data.columns[1] if len(data.columns) > 1 else []
        counts: dict[int, int] = {}
        for value in ids:
            cluster_id = int(value)
            if cluster_id <= 0:
                continue
            counts[cluster_id] = counts.get(cluster_id, 0) + 1
        total = sum(counts.values())
        return {cid: count / total for cid, count in counts.items() if total}
    return populations


def _count_pdb_atoms(path: Path) -> int:
    return sum(
        1 for line in path.read_text(errors="replace").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    )


def _pdb_has_residue(path: Path, resname: str) -> bool:
    return any(
        line[17:20].strip().upper() == resname.upper()
        for line in path.read_text(errors="replace").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    )


def _natural_key(path: Path):
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", path.name)]


def make_plots(inp: AnalysisInputs, out: Path, manifest: Manifest) -> None:
    """Optional PNG plots; skipped cleanly when matplotlib is unavailable."""
    notes = out / PLOT_DIR / "plots_status.txt"
    if not inp.make_plots:
        notes.parent.mkdir(parents=True, exist_ok=True)
        notes.write_text("plot generation disabled by request (--no-plots)\n")
        manifest.warnings.append("plots disabled by request")
        return
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as error:  # pragma: no cover - environment dependent
        notes.parent.mkdir(parents=True, exist_ok=True)
        notes.write_text(
            "matplotlib is not installed, so plots were skipped.\n"
            f"import error: {error}\n"
            "Install matplotlib (pip install matplotlib) and re-run with --plots-only.\n"
        )
        manifest.warnings.append("matplotlib unavailable: plots skipped")
        return

    plot_dir = out / PLOT_DIR
    plot_dir.mkdir(parents=True, exist_ok=True)

    def series(path: Path) -> tuple[list[float], list[float]]:
        data = xvg_data(path)
        if len(data.columns) < 2:
            return [], []
        return list(data.columns[0]), list(data.columns[1])

    figures = [
        (RMSD_DIR, "protein_backbone_rmsd.xvg", "Protein backbone RMSD", "RMSD (nm)"),
        (RMSD_DIR, "protein_ca_rmsd.xvg", "Protein C-alpha RMSD", "RMSD (nm)"),
        (LIGAND_DIR, "ligand_protein_aligned_rmsd.xvg", "Ligand RMSD after protein fit", "RMSD (nm)"),
        (LIGAND_DIR, "ligand_internal_rmsd.xvg", "Internal ligand RMSD", "RMSD (nm)"),
        (RMSF_DIR, "protein_ca_rmsf.xvg", "Per-residue C-alpha RMSF", "RMSF (nm)"),
    ]
    for directory, name, title, ylabel in figures:
        path = out / directory / name
        if not path.is_file():
            continue
        x, y = series(path)
        if not x:
            continue
        figure, axis = plt.subplots(figsize=(6.4, 4.0), dpi=150)
        axis.plot(x, y, linewidth=1.2)
        axis.set_xlabel("Residue" if "rmsf" in name else "Time (ns)")
        axis.set_ylabel(ylabel)
        axis.set_title(title)
        figure.tight_layout()
        target = plot_dir / (path.stem + ".png")
        figure.savefig(target)
        plt.close(figure)
        manifest.add(target)

    sizes = out / CLUSTER_DIR / "cluster_sizes.xvg"
    if sizes.is_file():
        data = xvg_data(sizes)
        if data.n_rows:
            ids = [int(v) for v in data.columns[1]] if len(data.columns) > 1 else list(range(1, data.n_rows + 1))
            values = list(data.columns[0])
            figure, axis = plt.subplots(figsize=(6.4, 4.0), dpi=150)
            axis.bar([str(i) for i in ids], values, color="#3b6ea5")
            axis.set_xlabel("Cluster")
            axis.set_ylabel("Frames")
            axis.set_title("Cluster populations")
            figure.tight_layout()
            target = plot_dir / "cluster_populations.png"
            figure.savefig(target)
            plt.close(figure)
            manifest.add(target)


def _persist(out: Path, manifest: Manifest, summary: dict) -> None:
    """Merge with any existing manifest so independently restarted stages accumulate."""
    path = out / "analysis_manifest.json"
    existing = read_json(path, default=None) or {}
    files = dict(existing.get("files") or {})
    files.update(manifest.files)
    warnings = list(dict.fromkeys(list(existing.get("warnings") or []) + manifest.warnings))
    merged_summary = dict(existing.get("summary") or {})
    merged_summary.update(summary)
    write_json(path, {
        "generated": utc_now(),
        "files": files,
        "warnings": warnings,
        "summary": merged_summary,
    })
    write_json(out / "analysis_summary.json", merged_summary)


def analyse(
    inp_: AnalysisInputs,
    out: Path,
    *,
    log: Path | None = None,
    only: str = "all",
) -> Manifest:
    """Run the full analysis and return a manifest of validated artifacts."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    log = log or out / "analysis.log"
    manifest = Manifest()

    for path, what in ((inp_.tpr, "production TPR"), (inp_.xtc, "fitted trajectory"),
                       (inp_.ndx, "index file"), (inp_.gmx, "gmx executable")):
        if what == "gmx executable":
            continue
        require(nonempty_file(path), f"{what} missing: {path}")

    required = ["Backbone", "Protein-CA", "Ligand", "Ligand-H", inp_.cluster_group]
    check_groups(inp_, required)

    summary: dict = {"ligand": inp_.ligand, "groups": {}}
    if only in ("all", "rmsd"):
        summary["rmsd"] = run_rmsd(inp_, out, log, manifest)
        if not inp_.skip_rmsf:
            summary["rmsf"] = run_rmsf(inp_, out, log, manifest)
        else:
            manifest.warnings.append("RMSF skipped by request")
    if only in ("all", "clustering"):
        if not inp_.skip_clustering:
            summary["clustering"] = run_clustering(inp_, out, log, manifest)
        else:
            manifest.warnings.append("clustering skipped by request")

    make_plots(inp_, out, manifest)
    manifest.summary = summary
    _persist(out, manifest, summary)
    return manifest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="GROMACS trajectory analysis with explicit groups")
    parser.add_argument("--dir", required=True, help="complex directory")
    parser.add_argument("--output", default="07_Analysis")
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--tpr", default="md.tpr")
    parser.add_argument("--xtc", default="md_fit.xtc")
    parser.add_argument("--ndx", default="index.ndx")
    parser.add_argument("--ligand", default="LIG")
    parser.add_argument("--cluster-group", default="")
    parser.add_argument("--cutoff", type=float, default=0.25)
    parser.add_argument("--method", default="gromos")
    parser.add_argument("--start", type=float, default=None, help="first frame time (ps)")
    parser.add_argument("--end", type=float, default=None, help="last frame time (ps)")
    parser.add_argument("--dt", type=float, default=None, help="frame stride (ps)")
    parser.add_argument("--skip-clustering", action="store_true")
    parser.add_argument("--skip-rmsf", action="store_true")
    parser.add_argument("--only", choices=("all", "rmsd", "clustering"), default="all",
                        help="run only one analysis group (stages are independently restartable)")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--plots-only", action="store_true", help="regenerate plots from existing data")
    args = parser.parse_args(argv)

    complex_dir = Path(args.dir).resolve()
    out = (complex_dir / args.output).resolve()
    groups_manifest = read_json(complex_dir / "index_groups.json", default={}) or {}
    cluster_group = args.cluster_group or groups_manifest.get("complex_group") or "Protein_Ligand"

    inp = AnalysisInputs(
        gmx=args.gmx,
        tpr=(complex_dir / args.tpr).resolve(),
        xtc=(complex_dir / args.xtc).resolve(),
        ndx=(complex_dir / args.ndx).resolve(),
        ligand=args.ligand.upper(),
        cluster_group=cluster_group,
        complex_group=cluster_group,
        metal_present=bool(groups_manifest.get("metal_present")),
        start_time=args.start,
        end_time=args.end,
        dt=args.dt,
        cutoff=args.cutoff,
        method=args.method,
        skip_clustering=args.skip_clustering,
        skip_rmsf=args.skip_rmsf,
        make_plots=not args.no_plots,
    )
    try:
        if args.plots_only:
            manifest = Manifest()
            make_plots(inp, out, manifest)
            print(f"plots regenerated in {out / PLOT_DIR}")
            return 0
        manifest = analyse(inp, out, only=args.only)
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    summary = manifest.summary
    print(f"analysis complete in {out}")
    if "rmsd" in summary:
        for name, stats in summary["rmsd"].items():
            print(f"  {name}: mean {stats.get('mean', float('nan')):.3f} nm over {stats.get('n', 0)} frames")
    if "clustering" in summary:
        print(f"  clusters: {summary['clustering']['n_clusters']} (group {summary['clustering']['cluster_group']})")
    for warning in manifest.warnings:
        print(f"  warning: {warning}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
