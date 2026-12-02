#!/usr/bin/env python3
"""Validation-gated cleanup of intermediate files.

Deletion happens only when every required result has been generated *and*
checked at file level - an empty analysis directory is not evidence that an
analysis completed. Anything the pipeline needs to reproduce or extend the run
is preserved.

Kept unconditionally
--------------------
production ``md.tpr``/``md.xtc``/``md.cpt``, the PBC-fitted ``md_fit.xtc``,
the production structure ``md.gro``/``final.gro``, ``topol.top``, ligand
parameters, ``index.ndx``/``index_groups.json``, the whole preprocessing and
topology evidence trail, all analysis outputs, representative complexes,
MM/GBSA results, interaction results, the state file, reports and logs of the
production run.

Deleted after validation
------------------------
minimisation/equilibration outputs (``em_steep.*``, ``em.*``, ``nvt.*``,
``npt.*``), solvation intermediates (``complex_newbox.gro``,
``complex_solv*.gro``, ``ions.*``), checkpoint/trajectory debris
(``*.trr``, ``*.edr``, ``*.bak``, ``*.tmp``, ``*~``), ACPYPE/Open Babel
intermediates and per-stage logs other than the production log.
"""

from __future__ import annotations

import argparse
import csv
import fnmatch
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_utils import (  # noqa: E402
    PipelineError,
    nonempty_file,
    read_json,
    require,
    tail,
    utc_now,
    write_json,
    xvg_data,
)

#: Absolute protections: never deleted, never descended into for deletion.
PROTECTED_NAMES = {
    "md.tpr", "md.xtc", "md.cpt", "md.gro", "md.log", "md.edr",
    "md_fit.xtc", "final.gro", "topol.top", "index.ndx", "index_groups.json",
    "ligand.itp", "ligand.gro", "posre_ligand.itp", "ligand_atom_map.csv",
    "ligand_atom_map.json", "structure_report.json", "pipeline_state.json",
    "complex.pdb", "complex.gro", "receptor_GMX.pdb", "processed_complex.pdb",
    "ligand.pdb", "receptor.pdb", "metals.pdb", "topology_report.json",
    "preprocessing_report.txt", "preprocessing_summary.csv",
    "analysis_manifest.json", "analysis_summary.json", "representatives.json",
    "cleanup_report.json", "cleanup_report.csv", "Summary.json",
}

#: Directories whose contents are results and therefore never cleaned.
PROTECTED_DIRS = {
    "01_Preprocessing", "02_Topology", "07_Analysis", "reports", "Summary", "Plots",
    "RMSD", "RMSF", "Ligand_RMSD", "Clustering", "representatives", "MMGBSA",
    "Interaction_Profiling",
}

#: Explicit deletion candidates in the complex root.
DELETABLE_PATTERNS = [
    "complex_newbox.gro", "complex_solv.gro", "complex_solv_ions.gro",
    "ions.tpr", "ions.gro", "ions.log", "ions.mdp",
    "em_steep.*", "em.tpr", "em.gro", "em.edr", "em.trr", "em.log",
    "em_cg.*", "em_steep*",
    "nvt.tpr", "nvt.gro", "nvt.edr", "nvt.trr", "nvt.log", "nvt.cpt", "nvt.xtc",
    "npt.tpr", "npt.gro", "npt.edr", "npt.trr", "npt.log", "npt.cpt", "npt.xtc",
    "topology_check.tpr", "topology_check.log", "ligand.mol", "ligand_reference.*",
    "*.trr", "*.edr", "*.bak", "*.tmp", "*.old", "*~",
    "make_ndx_reference.ndx", "mdout.mdp", "trajout.xtc",
]

#: Stages whose successful completion is required before anything is removed.
REQUIRED_STAGES = (
    "production",
    "postprocess",
    "analysis_rmsd",
    "analysis_clustering",
    "mmgbsa",
    "interaction_profiling",
)


@dataclass
class ValidationResult:
    ok: bool
    problems: list[str] = field(default_factory=list)
    checked: dict[str, str] = field(default_factory=dict)


def _csv_rows(path: Path) -> int:
    if not nonempty_file(path, 10):
        return 0
    lines = path.read_text(errors="replace").splitlines()
    return max(0, len([line for line in lines if line.strip()]) - 1)


def validate_results(
    complex_dir: Path,
    required_stages: tuple[str, ...] = REQUIRED_STAGES,
    state: dict | None = None,
) -> ValidationResult:
    """Check real files, not directory existence, before allowing deletion."""
    complex_dir = Path(complex_dir)
    problems: list[str] = []
    checked: dict[str, str] = {}
    state = state if state is not None else (read_json(complex_dir / "pipeline_state.json", default={}) or {})
    stages = (state or {}).get("stages", {})

    for stage in required_stages:
        status = (stages.get(stage) or {}).get("status")
        checked[f"stage:{stage}"] = status or "missing"
        if status != "completed":
            problems.append(f"stage {stage} is {status or 'missing'}, not completed")

    analysis = complex_dir / "07_Analysis"
    required_files = {
        "production_tpr": complex_dir / "md.tpr",
        "production_xtc": complex_dir / "md.xtc",
        "fitted_xtc": complex_dir / "md_fit.xtc",
        "production_structure": complex_dir / "md.gro",
        "final_structure": complex_dir / "final.gro",
        "topology": complex_dir / "topol.top",
        "index": complex_dir / "index.ndx",
    }
    for label, path in required_files.items():
        present = nonempty_file(path)
        checked[label] = "ok" if present else "missing"
        if not present:
            problems.append(f"{label} missing or empty: {path}")

    if nonempty_file(complex_dir / "final.gro") and nonempty_file(complex_dir / "md.gro"):
        same = (complex_dir / "final.gro").read_bytes() == (complex_dir / "md.gro").read_bytes()
        checked["final_is_production"] = "ok" if same else "mismatch"
        if not same:
            problems.append("final.gro is not the production structure (it differs from md.gro)")

    csv_expectations = {
        "rmsd_backbone": analysis / "RMSD" / "protein_backbone_rmsd.csv",
        "rmsd_ca": analysis / "RMSD" / "protein_ca_rmsd.csv",
        "rmsf": analysis / "RMSF" / "protein_ca_rmsf.csv",
        "ligand_protein_aligned": analysis / "Ligand_RMSD" / "ligand_protein_aligned_rmsd.csv",
        "ligand_internal": analysis / "Ligand_RMSD" / "ligand_internal_rmsd.csv",
    }
    if "analysis_rmsd" in required_stages:
        for label, path in csv_expectations.items():
            rows = _csv_rows(path)
            checked[label] = f"{rows} rows"
            if rows < 1:
                problems.append(f"{label} has no data rows: {path}")

    if "analysis_clustering" in required_stages:
        reps = analysis / "Clustering" / "representatives.json"
        representative_files = sorted((analysis / "Clustering" / "representatives").glob("cluster_*.pdb"))
        checked["representatives"] = f"{len(representative_files)} structures"
        if not nonempty_file(reps):
            problems.append(f"clustering manifest missing: {reps}")
        if not representative_files:
            problems.append("no representative complex PDB was extracted")
        for pdb in representative_files:
            if not nonempty_file(pdb, 200):
                problems.append(f"representative structure is empty: {pdb}")

    if "mmgbsa" in required_stages:
        dat = analysis / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat"
        checked["mmgbsa"] = "ok" if nonempty_file(dat, 20) else "missing"
        if not nonempty_file(dat, 20):
            problems.append(f"MM/GBSA results missing: {dat}")
        elif "DELTA TOTAL" not in dat.read_text(errors="replace"):
            problems.append(f"{dat} has no DELTA TOTAL section")

    if "interaction_profiling" in required_stages:
        summaries = [
            analysis / "Interaction_Profiling" / "interactions_summary.csv",
            analysis / "Interaction_Profiling" / "interaction_pairs.csv",
        ]
        present = [path for path in summaries if nonempty_file(path)]
        checked["interactions"] = f"{len(present)} file(s)"
        if not present:
            problems.append("interaction profiling produced no summary table")
        elif _csv_rows(summaries[0]) < 1 and _csv_rows(summaries[1]) < 1:
            problems.append("interaction tables are empty (no interactions were recorded)")

    manifest = read_json(analysis / "analysis_manifest.json", default=None)
    checked["analysis_manifest"] = "ok" if manifest else "missing"
    if not manifest:
        problems.append("07_Analysis/analysis_manifest.json is missing")

    return ValidationResult(ok=not problems, problems=problems, checked=checked)


def deletion_candidates(complex_dir: Path) -> list[Path]:
    """Files that may be removed once validation passes."""
    complex_dir = Path(complex_dir)
    candidates: list[Path] = []
    for pattern in DELETABLE_PATTERNS:
        for path in complex_dir.glob(pattern):
            if not path.is_file():
                continue
            if path.name in PROTECTED_NAMES:
                continue
            candidates.append(path)
    for directory_name in ("__pycache__",):
        directory = complex_dir / directory_name
        if directory.is_dir():
            candidates.extend(path for path in directory.rglob("*") if path.is_file())
    for acpype_dir in complex_dir.rglob("*.acpype"):
        if acpype_dir.is_dir():
            candidates.extend(path for path in acpype_dir.rglob("*") if path.is_file())
    seen: set[Path] = set()
    unique: list[Path] = []
    for path in candidates:
        if path in seen:
            continue
        if any(part in PROTECTED_DIRS for part in path.relative_to(complex_dir).parts[:-1]):
            continue
        seen.add(path)
        unique.append(path)
    return sorted(unique)


def cleanup(
    complex_dir: Path,
    report: Path | None = None,
    *,
    required_stages: tuple[str, ...] = REQUIRED_STAGES,
    dry_run: bool = False,
    extra_keep: tuple[str, ...] = (),
) -> dict:
    complex_dir = Path(complex_dir)
    state = read_json(complex_dir / "pipeline_state.json", default={}) or {}
    validation = validate_results(complex_dir, required_stages, state)
    if not validation.ok:
        raise PipelineError(
            "cleanup refused; results are incomplete or invalid:\n  - "
            + "\n  - ".join(validation.problems)
        )

    candidates = [
        path for path in deletion_candidates(complex_dir)
        if not any(fnmatch.fnmatch(path.name, pattern) for pattern in extra_keep)
    ]
    freed = 0
    removed: list[dict] = []
    for path in candidates:
        try:
            size = path.stat().st_size
        except OSError:
            size = 0
        removed.append({"path": str(path.relative_to(complex_dir)), "bytes": size})
        freed += size
        if not dry_run:
            try:
                path.unlink()
            except OSError as error:
                raise PipelineError(f"could not remove {path}: {error}") from error

    summary = {
        "generated": utc_now(),
        "complex": complex_dir.name,
        "dry_run": dry_run,
        "required_stages": list(required_stages),
        "validated": validation.checked,
        "removed_count": len(removed),
        "freed_bytes": freed,
        "removed": removed,
        "kept": sorted(PROTECTED_NAMES),
    }
    report_path = Path(report) if report else complex_dir / "cleanup_report.json"
    write_json(report_path, summary)
    csv_path = report_path.with_suffix(".csv")
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Deleted_File", "Bytes"])
        writer.writerows([[entry["path"], entry["bytes"]] for entry in removed])
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validation-gated cleanup of intermediates")
    parser.add_argument("--complex", required=True)
    parser.add_argument("--report", default="")
    parser.add_argument("--require", default=",".join(REQUIRED_STAGES),
                        help="comma separated stages that must be complete")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--keep", action="append", default=[], help="glob to preserve (repeatable)")
    args = parser.parse_args(argv)

    required = tuple(stage.strip() for stage in args.require.split(",") if stage.strip())
    try:
        summary = cleanup(
            Path(args.complex).resolve(),
            Path(args.report).resolve() if args.report else None,
            required_stages=required,
            dry_run=args.dry_run,
            extra_keep=tuple(args.keep),
        )
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(
        f"cleanup {'(dry run) ' if summary['dry_run'] else ''}removed "
        f"{summary['removed_count']} files, {summary['freed_bytes'] / 1e6:.1f} MB freed"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
