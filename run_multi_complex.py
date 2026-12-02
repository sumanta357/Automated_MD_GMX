#!/usr/bin/env python3
"""Multi-complex GROMACS orchestrator with validated stage restarts.

The controller owns no chemistry and no GROMACS command sequences of its own:

* preprocessing      -> preprocess_complex.py
* topology           -> topology_manager.py
* system setup + MD  -> md_execution.sh (parameterised reference workflow)
* indexing           -> index_manager.py
* analysis           -> analysis_pipeline.py
* MM/GBSA            -> mmgbsa.sh
* interactions       -> interaction_analysis.py
* cleanup            -> cleanup_pipeline.py

Each complex gets its own directory, a ``pipeline_state.json`` and an
independent restart path: a completed production MD is never repeated because a
later analysis failed, and each analysis sub-stage can be re-run on its own.

Usage
-----
    python3 run_multi_complex.py --input input --output MD_Simulation
    python3 run_multi_complex.py --input input --only interaction_profiling,mmgbsa
    python3 run_multi_complex.py --input input --dry-run
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
import zipfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import analysis_pipeline  # noqa: E402
import cleanup_pipeline  # noqa: E402
import index_manager  # noqa: E402
import md_execution  # noqa: E402
import topology_manager  # noqa: E402
from pipeline_utils import (  # noqa: E402
    STAGE_DEPENDENCIES,
    STAGES,
    PipelineError,
    PipelineState,
    append_log,
    nonempty_file,
    read_json,
    require,
    run,
    safe_name,
    tail,
    utc_now,
    write_json,
    write_version_report,
)

PREP_DIR = "01_Preprocessing"
TOP_DIR = "02_Topology"
ANALYSIS_DIR = "07_Analysis"

DEFAULT_SETTINGS: dict = {
    "gmx": "gmx",
    "forcefield": "amber99sb-ildn",
    "water": "tip3p",
    "nt": 8,
    "ntmpi": None,
    "gpu_id": None,
    "box_size": 1.0,
    "box_type": "cubic",
    "solvent_box": None,
    "maxwarn": 0,
    "mdp_dir": "",
    "ligand": "LIG",
    "ligand_residue": "",
    "ligand_reference": "",
    "ligand_charge": None,
    "pdb2gmx_input": "1\n",
    "cluster_cutoff": 0.25,
    "cluster_method": "gromos",
    "plots": True,
    "mmgbsa": {
        "enabled": True,
        "startframe": 0,
        "endframe": 999999,
        "interval": 10,
        "salt": 0.15,
        "igb": 5,
        "forcefields": "leaprc.protein.ff99SBildn,leaprc.gaff2",
    },
    "interaction": {"enabled": True, "stride": 1, "max_frames": None},
    "cleanup": {
        "enabled": True,
        "require": list(cleanup_pipeline.REQUIRED_STAGES),
    },
    "complexes": {},
}

SKIP_PDB_STEMS = {
    "receptor", "ligand", "metals", "cofactors", "ignored_hetero",
    "processed_complex", "complex", "final", "receptor_gmx",
}


# --------------------------------------------------------------------------
# Settings
# --------------------------------------------------------------------------

def deep_merge(base: dict, overlay: dict) -> dict:
    merged = dict(base)
    for key, value in (overlay or {}).items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def load_settings(args) -> dict:
    settings = dict(DEFAULT_SETTINGS)
    if args.config:
        config_path = Path(args.config).resolve()
        require(config_path.is_file(), f"config file not found: {config_path}")
        try:
            user_config = json.loads(config_path.read_text())
        except json.JSONDecodeError as error:
            raise PipelineError(f"{config_path} is not valid JSON: {error}") from error
        settings = deep_merge(settings, user_config)

    cli_overrides = {
        "gmx": args.gmx,
        "forcefield": args.forcefield,
        "water": args.water,
        "nt": args.nt,
        "gpu_id": args.gpu_id,
        "box_size": args.box_size,
        "box_type": args.box_type,
        "solvent_box": args.solvent_box,
        "maxwarn": args.maxwarn,
        "mdp_dir": args.mdp_dir,
        "ligand": args.ligand,
        "ligand_residue": args.ligand_residue,
        "ligand_reference": args.ligand_reference,
        "ligand_charge": args.ligand_charge,
        "cluster_cutoff": args.cluster_cutoff,
        "cluster_method": args.cluster_method,
    }
    settings = deep_merge(settings, {k: v for k, v in cli_overrides.items() if v is not None})
    if args.no_plots:
        settings["plots"] = False
    if args.no_mmgbsa:
        settings["mmgbsa"] = dict(settings.get("mmgbsa") or {}, enabled=False)
    if args.no_interactions:
        settings["interaction"] = dict(settings.get("interaction") or {}, enabled=False)
    if args.no_cleanup:
        settings["cleanup"] = dict(settings.get("cleanup") or {}, enabled=False)
    return settings


def settings_for(settings: dict, complex_name: str) -> dict:
    """Per-complex overrides from the config file's ``complexes`` block."""
    overrides = (settings.get("complexes") or {}).get(complex_name) or {}
    return deep_merge(settings, overrides)


# --------------------------------------------------------------------------
# Discovery and MDP resolution
# --------------------------------------------------------------------------

def discover_complexes(input_path: Path, settings: dict) -> list[tuple[str, Path]]:
    input_path = Path(input_path).resolve()
    if input_path.is_file():
        return [(safe_name(input_path.stem), input_path)]
    require(input_path.is_dir(), f"input path does not exist: {input_path}")

    defaults = settings.get("ligand_residue") or ""
    discovered: list[tuple[str, Path]] = []
    used: set[str] = set()
    for pdb in sorted(input_path.rglob("*.pdb")):
        if any(part.startswith(("01_", "02_", "03_", "04_", "05_", "06_", "07_")) for part in pdb.parts):
            continue
        if pdb.stem.lower() in SKIP_PDB_STEMS:
            continue
        folder = pdb.parent.name
        name = safe_name(folder if folder and folder != input_path.name else pdb.stem)
        if name in used:
            name = safe_name(f"{name}_{pdb.stem}")
        suffix = 1
        candidate = name
        while candidate in used:
            suffix += 1
            candidate = f"{name}_{suffix}"
        used.add(candidate)
        discovered.append((candidate, pdb))
    del defaults
    return discovered


def resolve_mdp_dir(input_path: Path, settings: dict, output_root: Path) -> Path:
    """Locate the MDP directory, extracting AMBER_MDP.zip when needed."""
    if settings.get("mdp_dir"):
        explicit = Path(settings["mdp_dir"]).resolve()
        require((explicit / "ions.mdp").is_file(), f"no ions.mdp in {explicit}")
        return explicit

    search_roots = [Path(input_path).resolve(), Path(input_path).resolve().parent, HERE, Path.cwd()]
    for root in search_roots:
        for name in ("MDPS", "AMBER_MDP"):
            candidate = root / name
            if (candidate / "ions.mdp").is_file():
                return candidate
    for root in search_roots:
        archive = root / "AMBER_MDP.zip"
        if archive.is_file():
            target = output_root / "_mdp" / "MDPS"
            target.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(archive) as zipped:
                zipped.extractall(target.parent)
            for candidate in (target, target.parent / "AMBER_MDP"):
                if (candidate / "ions.mdp").is_file():
                    return candidate
    raise PipelineError(
        "no MDP directory found (looked for MDPS/, AMBER_MDP/ and AMBER_MDP.zip). "
        "Pass --mdp-dir explicitly."
    )


# --------------------------------------------------------------------------
# Artifact validation
# --------------------------------------------------------------------------

def _csv_has_rows(path: Path) -> bool:
    if not nonempty_file(path, 10):
        return False
    return len([line for line in path.read_text(errors="replace").splitlines() if line.strip()]) > 1


def artifacts_valid(stage: str, complex_dir: Path) -> bool:
    complex_dir = Path(complex_dir)
    if stage == "preprocessing":
        return nonempty_file(complex_dir / PREP_DIR / "structure_report.json") and nonempty_file(
            complex_dir / PREP_DIR / "processed_complex.pdb"
        ) and nonempty_file(complex_dir / PREP_DIR / "ligand.pdb")
    if stage == "topology":
        return (
            nonempty_file(complex_dir / "topol.top")
            and nonempty_file(complex_dir / "complex.gro")
            and nonempty_file(complex_dir / TOP_DIR / "topology_report.json")
        )
    if stage == "system_setup":
        return md_execution.stage_complete("system_setup", complex_dir) and nonempty_file(
            complex_dir / "index.ndx"
        ) and nonempty_file(complex_dir / "index_groups.json")
    if stage in md_execution.STAGE_ARTIFACTS:
        ok, _ = md_execution.validate_stage(stage, complex_dir)
        return ok
    if stage == "analysis_rmsd":
        return all(
            _csv_has_rows(complex_dir / ANALYSIS_DIR / folder / name)
            for folder, name in (
                ("RMSD", "protein_backbone_rmsd.csv"),
                ("RMSD", "protein_ca_rmsd.csv"),
                ("RMSF", "protein_ca_rmsf.csv"),
                ("Ligand_RMSD", "ligand_protein_aligned_rmsd.csv"),
                ("Ligand_RMSD", "ligand_internal_rmsd.csv"),
            )
        )
    if stage == "analysis_clustering":
        return nonempty_file(complex_dir / ANALYSIS_DIR / "Clustering" / "representatives.json") and bool(
            list((complex_dir / ANALYSIS_DIR / "Clustering" / "representatives").glob("cluster_*.pdb"))
        )
    if stage == "mmgbsa":
        dat = complex_dir / ANALYSIS_DIR / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat"
        return nonempty_file(dat, 50) and "DELTA TOTAL" in dat.read_text(errors="replace")
    if stage == "interaction_profiling":
        return nonempty_file(complex_dir / ANALYSIS_DIR / "Interaction_Profiling" / "interactions_summary.csv", 10)
    if stage == "cleanup":
        return nonempty_file(complex_dir / "cleanup_report.json")
    return False


# --------------------------------------------------------------------------
# Stage implementations
# --------------------------------------------------------------------------

def _metadata(complex_dir: Path) -> dict:
    return read_json(complex_dir / "pipeline_state.json", default={}) or {}


def stage_preprocessing(complex_dir: Path, pdb: Path, settings: dict, log: Path) -> dict:
    ligand_name = settings["ligand"].upper()
    argv = [
        sys.executable, str(HERE / "preprocess_complex.py"),
        "--input", str(pdb),
        "--output", str(complex_dir / PREP_DIR),
        "--ligand-name", ligand_name,
    ]
    if settings.get("ligand_residue"):
        argv += ["--ligand-residue", settings["ligand_residue"]]
    if settings.get("ligand_reference"):
        argv += ["--ligand-reference", str(Path(settings["ligand_reference"]).resolve())]
    if settings.get("ligand_charge") is not None:
        argv += ["--ligand-charge", str(settings["ligand_charge"])]
    proc = run(argv, cwd=complex_dir, log=log, check=False)
    if proc.returncode != 0:
        message = tail(proc.stdout, 20)
        raise PipelineError(f"preprocessing failed:\n{message}")
    report = read_json(complex_dir / PREP_DIR / "structure_report.json", default={}) or {}
    return {
        "ligand_source": "+".join(r["resname"] for r in report.get("ligand", {}).get("residues", [])),
        "metadata_update": {
            "ligand": ligand_name,
            "ligand_heavy_atoms": report.get("ligand", {}).get("heavy_atoms"),
            "ligand_connectivity": report.get("ligand", {}).get("connectivity_source"),
            "metals": [m["resname"] for m in report.get("metals", [])],
            "metal_sites": [
                {"resname": m["resname"], "resseq": m["resseq"], "chain": m.get("chain", "")}
                for m in report.get("metals", [])
            ],
            "warnings": report.get("warnings", []),
        },
    }


def stage_topology(complex_dir: Path, settings: dict, log: Path, mdp_dir: Path) -> dict:
    result = topology_manager.prepare_system(
        complex_dir,
        gmx=settings["gmx"],
        forcefield=settings["forcefield"],
        water=settings["water"],
        mdp_dir=mdp_dir,
        ligand_name=settings["ligand"].upper(),
        ligand_reference=Path(settings["ligand_reference"]).resolve() if settings.get("ligand_reference") else None,
        ligand_charge=settings.get("ligand_charge"),
        maxwarn=int(settings.get("maxwarn") or 0),
        log=log,
    )
    return {
        "atom_counts": result.atom_counts,
        "ligand_charge": result.ligand_charge,
        "connectivity_source": result.connectivity_source,
        "metadata_update": {
            "atom_counts": result.atom_counts,
            "ligand_charge": result.ligand_charge,
            "connectivity_source": result.connectivity_source,
            "topology_warnings": result.warnings,
        },
    }


def stage_system_setup(complex_dir: Path, settings: dict, log: Path, mdp_dir: Path) -> dict:
    cfg = _md_config(settings, mdp_dir)
    md_execution.run_stage("system_setup", complex_dir, cfg, log=log)

    report = read_json(complex_dir / PREP_DIR / "structure_report.json", default={}) or {}
    metal_sites = [
        {"resname": m["resname"], "resseq": m["resseq"], "chain": m.get("chain", "")}
        for m in report.get("metals", [])
    ]
    build = index_manager.build_index(
        complex_dir / "complex_solv_ions.gro",
        [settings["ligand"].upper()],
        complex_dir / "index.ndx",
        metal_sites=metal_sites,
        expected_ligand_heavy=report.get("ligand", {}).get("heavy_atoms"),
        gmx=settings["gmx"],
        log=log,
    )
    write_json(complex_dir / "index_groups.json", build.manifest(complex_dir / "complex_solv_ions.gro"))
    return {
        "groups": len(build.order),
        "complex_group": build.complex_group,
        "metal_present": build.metal_present,
        "metadata_update": {
            "complex_group": build.complex_group,
            "metal_present": build.metal_present,
            "index_groups": {name: len(build.groups[name]) for name in build.order},
        },
        "warnings": build.warnings,
    }


def _md_config(settings: dict, mdp_dir: Path) -> md_execution.MdConfig:
    return md_execution.MdConfig(
        gmx=settings["gmx"],
        mdp_dir=Path(mdp_dir),
        nt=int(settings["nt"]),
        ntmpi=settings.get("ntmpi"),
        gpu_id=str(settings["gpu_id"]) if settings.get("gpu_id") not in (None, "") else None,
        box_size=float(settings["box_size"]),
        box_type=settings["box_type"],
        water=settings["water"],
        solvent_box=settings.get("solvent_box"),
        maxwarn=int(settings.get("maxwarn") or 0),
    )


def stage_md_stage(stage: str, complex_dir: Path, settings: dict, log: Path, mdp_dir: Path) -> dict:
    cfg = _md_config(settings, mdp_dir)
    manifest = read_json(complex_dir / "index_groups.json", default={}) or {}
    center = index_manager.complex_group_name(manifest, manifest.get("metal_present"))
    outcome = md_execution.run_stage(stage, complex_dir, cfg, log=log, center_group=center)
    return {"artifacts": outcome.artifacts}


def stage_analysis(complex_dir: Path, settings: dict, log: Path, only: str) -> dict:
    manifest = read_json(complex_dir / "index_groups.json", default={}) or {}
    cluster_group = index_manager.complex_group_name(manifest, manifest.get("metal_present"))
    inputs = analysis_pipeline.AnalysisInputs(
        gmx=settings["gmx"],
        tpr=complex_dir / "md.tpr",
        xtc=complex_dir / "md_fit.xtc",
        ndx=complex_dir / "index.ndx",
        ligand=settings["ligand"].upper(),
        cluster_group=cluster_group,
        complex_group=cluster_group,
        metal_present=bool(manifest.get("metal_present")),
        cutoff=float(settings["cluster_cutoff"]),
        method=settings["cluster_method"],
        make_plots=bool(settings.get("plots", True)),
    )
    result = analysis_pipeline.analyse(inputs, complex_dir / ANALYSIS_DIR, log=log, only=only)
    return {"summary": result.summary, "warnings": result.warnings}


def stage_mmgbsa(complex_dir: Path, settings: dict, log: Path) -> dict:
    options = settings.get("mmgbsa") or {}
    outdir = complex_dir / ANALYSIS_DIR / "MMGBSA"
    outdir.mkdir(parents=True, exist_ok=True)
    script = HERE / "mmgbsa.sh"
    argv = [
        "bash", str(script),
        "--tpr", str(complex_dir / "md.tpr"),
        "--xtc", str(complex_dir / "md_fit.xtc"),
        "--ndx", str(complex_dir / "index.ndx"),
        "--top", str(complex_dir / "topol.top"),
        "--receptor-group", "Protein",
        "--ligand-group", "Ligand",
        "--outdir", str(outdir),
        "--startframe", str(options.get("startframe", 0)),
        "--endframe", str(options.get("endframe", 999999)),
        "--interval", str(options.get("interval", 10)),
        "--salt", str(options.get("salt", 0.15)),
        "--igb", str(options.get("igb", 5)),
        "--forcefields", str(options.get("forcefields", "leaprc.protein.ff99SBildn,leaprc.gaff2")),
    ]
    manifest = read_json(complex_dir / "index_groups.json", default={}) or {}
    if manifest.get("metal_present"):
        argv.append("--allow-metal")
    proc = run(argv, cwd=complex_dir, log=log, check=False)
    if proc.returncode != 0:
        raise PipelineError(f"MM/GBSA failed (exit {proc.returncode}):\n{tail(proc.stdout, 25)}")
    dat = outdir / "FINAL_RESULTS_MMGBSA.dat"
    require(nonempty_file(dat), "MM/GBSA produced no results file")
    require("DELTA TOTAL" in dat.read_text(errors="replace"),
            "MM/GBSA results file has no DELTA TOTAL section")
    return {"delta_total": _parse_delta_total(dat)}


def _parse_delta_total(path: Path) -> float | None:
    lines = path.read_text(errors="replace").splitlines()
    for index, line in enumerate(lines):
        if "DELTA TOTAL" in line.upper():
            parts = line.replace("=", " ").split()
            for token in reversed(parts):
                try:
                    return float(token)
                except ValueError:
                    continue
            if index + 1 < len(lines):
                for token in reversed(lines[index + 1].split()):
                    try:
                        return float(token)
                    except ValueError:
                        continue
    return None


def stage_interactions(complex_dir: Path, settings: dict, log: Path) -> dict:
    options = settings.get("interaction") or {}
    manifest = read_json(complex_dir / "index_groups.json", default={}) or {}
    argv = [
        sys.executable, str(HERE / "interaction_analysis.py"),
        "--dir", str(complex_dir),
        "--ligand", settings["ligand"].upper(),
        "--output", str(complex_dir / ANALYSIS_DIR / "Interaction_Profiling"),
        "--stride", str(options.get("stride", 1)),
    ]
    for site in manifest.get("metal_sites", []):
        argv += ["--metal", site["resname"]]
    if options.get("max_frames"):
        argv += ["--max-frames", str(options["max_frames"])]
    if not settings.get("plots", True):
        argv.append("--no-plots")
    proc = run(argv, cwd=complex_dir, log=log, check=False)
    if proc.returncode != 0:
        raise PipelineError(
            f"interaction profiling failed (exit {proc.returncode}):\n{tail(proc.stdout, 25)}"
        )
    report = read_json(complex_dir / ANALYSIS_DIR / "Interaction_Profiling" / "interaction_report.json",
                       default={}) or {}
    return {
        "frames": report.get("frames_analysed"),
        "pairs": report.get("n_interacting_pairs"),
    }


def stage_cleanup_run(complex_dir: Path, settings: dict) -> dict:
    options = settings.get("cleanup") or {}
    required = tuple(options.get("require") or cleanup_pipeline.REQUIRED_STAGES)
    summary = cleanup_pipeline.cleanup(complex_dir, required_stages=required)
    return {"removed": summary["removed_count"], "freed_bytes": summary["freed_bytes"]}


STAGE_RUNNERS = {
    "preprocessing": "prep",
    "topology": "top",
    "system_setup": "system",
    "em": "md",
    "nvt": "md",
    "npt": "md",
    "production": "md",
    "postprocess": "md",
    "analysis_rmsd": "analysis",
    "analysis_clustering": "analysis",
    "mmgbsa": "mmgbsa",
    "interaction_profiling": "interaction",
    "cleanup": "cleanup",
}


# --------------------------------------------------------------------------
# Per-complex pipeline
# --------------------------------------------------------------------------

@dataclass
class ComplexRun:
    name: str
    source: Path
    directory: Path
    status: str = "pending"
    error: str = ""
    stages: dict = field(default_factory=dict)
    started: str = field(default_factory=utc_now)
    finished: str = ""
    report: dict = field(default_factory=dict)


def run_complex(
    run_: ComplexRun,
    settings: dict,
    mdp_dir: Path,
    *,
    only_stages: set[str] | None = None,
    force_stages: set[str] | None = None,
    resume: bool = True,
    dry_run: bool = False,
) -> ComplexRun:
    complex_dir = run_.directory
    complex_dir.mkdir(parents=True, exist_ok=True)
    log = complex_dir / "pipeline.log"
    state = PipelineState(complex_dir / "pipeline_state.json", run_.name)
    state.set_metadata(source_pdb=str(run_.source), settings={
        key: value for key, value in settings.items() if key != "complexes"
    })
    force_stages = force_stages or set()
    append_log(log, f"\n=== {run_.name}: {run_.source} -> {complex_dir} ({utc_now()}) ===")

    for stage in STAGES:
        if only_stages and stage not in only_stages:
            run_.stages[stage] = "excluded"
            continue
        if stage in ("cleanup",) and not (settings.get("cleanup") or {}).get("enabled", True):
            run_.stages[stage] = "disabled"
            continue
        if stage == "mmgbsa" and not (settings.get("mmgbsa") or {}).get("enabled", True):
            run_.stages[stage] = "disabled"
            continue
        if stage == "interaction_profiling" and not (settings.get("interaction") or {}).get("enabled", True):
            run_.stages[stage] = "disabled"
            continue

        completed_ok = state.is_complete(stage) and artifacts_valid(stage, complex_dir)
        if resume and completed_ok and stage not in force_stages:
            run_.stages[stage] = "skipped"
            continue

        dependency_problem = _dependency_problem(stage, run_.stages, state)
        if dependency_problem:
            run_.stages[stage] = "blocked"
            state.record(stage, "pending", f"blocked: {dependency_problem}")
            continue

        if dry_run:
            run_.stages[stage] = "planned"
            continue

        state.record(stage, "running", "started")
        try:
            detail = _execute_stage(stage, run_, settings, mdp_dir, log, state)
        except PipelineError as error:
            state.record(stage, "failed", str(error))
            run_.stages[stage] = "failed"
            run_.status = "failed"
            run_.error = str(error)
            append_log(log, f"STAGE {stage} FAILED: {error}")
            break
        except Exception as error:  # unexpected bug: record it with a traceback tail
            import traceback

            details = traceback.format_exc()
            append_log(log, details)
            state.record(stage, "failed", f"{type(error).__name__}: {error}")
            run_.stages[stage] = "failed"
            run_.status = "failed"
            run_.error = f"{type(error).__name__}: {error}"
            break

        metadata_update = (detail or {}).get("metadata_update") or {}
        if metadata_update:
            state.set_metadata(**metadata_update)
        warnings = (detail or {}).get("warnings") or []
        state.record(stage, "completed", "; ".join(warnings) if warnings else "ok",
                     artifacts=_artifact_names(stage))
        run_.stages[stage] = "completed"

    if not dry_run:
        run_.status = _overall_status(run_)
        run_.finished = utc_now()
        run_.report = _collect_report(run_, settings, state)
        state.set_metadata(overall_status=run_.status, error=run_.error, finished=run_.finished)
    return run_


def _execute_stage(stage: str, run_: ComplexRun, settings: dict, mdp_dir: Path,
                   log: Path, state: PipelineState) -> dict:
    kind = STAGE_RUNNERS[stage]
    complex_dir = run_.directory
    if kind == "prep":
        return stage_preprocessing(complex_dir, run_.source, settings, log)
    if kind == "top":
        return stage_topology(complex_dir, settings, log, mdp_dir)
    if kind == "system":
        return stage_system_setup(complex_dir, settings, log, mdp_dir)
    if kind == "md":
        return stage_md_stage(stage, complex_dir, settings, log, mdp_dir)
    if kind == "analysis":
        return stage_analysis(complex_dir, settings, log, "rmsd" if stage == "analysis_rmsd" else "clustering")
    if kind == "mmgbsa":
        return stage_mmgbsa(complex_dir, settings, log)
    if kind == "interaction":
        return stage_interactions(complex_dir, settings, log)
    if kind == "cleanup":
        return stage_cleanup_run(complex_dir, settings)
    raise PipelineError(f"no runner for stage {stage}")


def _artifact_names(stage: str) -> list[str]:
    return list(md_execution.STAGE_ARTIFACTS.get(stage, ())) or []


def _dependency_problem(stage: str, statuses: dict, state: PipelineState) -> str:
    for dependency in STAGE_DEPENDENCIES.get(stage, ()):
        status = statuses.get(dependency)
        if status in ("failed", "blocked"):
            return f"{dependency} did not complete"
        if status in ("excluded", "disabled") and not state.is_complete(dependency):
            return f"{dependency} was excluded and is not complete from an earlier run"
    return ""


def _overall_status(run_: ComplexRun) -> str:
    failed = [stage for stage, status in run_.stages.items() if status == "failed"]
    if failed:
        return "failed"
    blocked = [stage for stage, status in run_.stages.items() if status == "blocked"]
    if blocked:
        return "partial"
    completed = [stage for stage, status in run_.stages.items()
                 if status in ("completed", "skipped")]
    if completed and (len(completed) + len([s for s in run_.stages.values() if s in ("disabled", "excluded")])
                      == len(run_.stages)):
        return "completed"
    return "partial"


def _collect_report(run_: ComplexRun, settings: dict, state: PipelineState) -> dict:
    complex_dir = run_.directory
    analysis_summary = read_json(complex_dir / ANALYSIS_DIR / "analysis_summary.json", default={}) or {}
    clustering = read_json(complex_dir / ANALYSIS_DIR / "Clustering" / "representatives.json",
                           default={}) or {}
    interaction = read_json(complex_dir / ANALYSIS_DIR / "Interaction_Profiling" / "interaction_report.json",
                            default={}) or {}
    topology = read_json(complex_dir / TOP_DIR / "topology_report.json", default={}) or {}
    rmsd = analysis_summary.get("rmsd", {}) if isinstance(analysis_summary, dict) else {}
    report = {
        "complex": run_.name,
        "source_pdb": str(run_.source),
        "directory": str(complex_dir),
        "status": run_.status,
        "error": run_.error,
        "ligand": (state.metadata("ligand") or settings["ligand"]),
        "metals": state.metadata("metals", []),
        "atom_counts": topology.get("atom_counts", {}),
        "rmsd_backbone_mean_nm": (rmsd.get("protein_backbone") or {}).get("mean"),
        "ligand_rmsd_mean_nm": (rmsd.get("ligand_protein_aligned") or {}).get("mean"),
        "clusters": len(clustering.get("clusters", [])) if clustering else None,
        "mmgbsa_delta_total": _parse_delta_total(
            complex_dir / ANALYSIS_DIR / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat"
        ) if nonempty_file(complex_dir / ANALYSIS_DIR / "MMGBSA" / "FINAL_RESULTS_MMGBSA.dat") else None,
        "interaction_pairs": interaction.get("n_interacting_pairs"),
        "stages": dict(run_.stages),
        "started": run_.started,
        "finished": run_.finished,
    }
    return report


# --------------------------------------------------------------------------
# Summary output
# --------------------------------------------------------------------------

def write_summaries(output_root: Path, runs: list[ComplexRun], settings: dict) -> None:
    summary_dir = output_root / "Summary"
    summary_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for run_ in runs:
        report = run_.report or {}
        rows.append({
            "Complex": run_.name,
            "Source_PDB": str(run_.source),
            "Status": report.get("status", run_.status),
            "Ligand": report.get("ligand", settings["ligand"]),
            "Metals": ",".join(report.get("metals") or []),
            "Atoms": (report.get("atom_counts") or {}).get("complex", ""),
            "RMSD_backbone_mean_nm": report.get("rmsd_backbone_mean_nm", ""),
            "Ligand_RMSD_mean_nm": report.get("ligand_rmsd_mean_nm", ""),
            "Clusters": report.get("clusters", ""),
            "MMGBSA_DELTA_TOTAL": report.get("mmgbsa_delta_total", ""),
            "Interaction_pairs": report.get("interaction_pairs", ""),
            "Failed_stage": next((s for s, st in (report.get("stages") or {}).items() if st == "failed"), ""),
            "Error": (report.get("error") or "")[:500],
        })

    fields = list(rows[0].keys()) if rows else ["Complex", "Status"]
    with (summary_dir / "All_Complexes_Summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    write_json(summary_dir / "summary.json", {
        "generated": utc_now(),
        "complexes": [run_.report or {"complex": run_.name, "status": run_.status} for run_ in runs],
        "settings": {k: v for k, v in settings.items() if k != "complexes"},
    })
    with (summary_dir / "comparative_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Complex", "RMSD_backbone_mean_nm", "Clusters", "MMGBSA_DELTA_TOTAL", "Interaction_pairs"])
        for row in rows:
            writer.writerow([
                row["Complex"], row["RMSD_backbone_mean_nm"], row["Clusters"],
                row["MMGBSA_DELTA_TOTAL"], row["Interaction_pairs"],
            ])


def print_plan(runs: list[ComplexRun], settings: dict, mdp_dir: Path) -> None:
    print(f"MDP directory: {mdp_dir}")
    print(f"Complexes discovered: {len(runs)}")
    for run_ in runs:
        resolved = settings_for(settings, run_.name)
        ligand_residue = resolved.get("ligand_residue") or "auto-detect"
        print(f"  - {run_.name}: {run_.source}  (ligand residue: {ligand_residue})")
    print("Stage order: " + " -> ".join(STAGES))


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def parse_args(argv: list[str] | None = None):
    parser = argparse.ArgumentParser(
        description="Automated multi-complex GROMACS pipeline with validated restarts",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, help="PDB file or directory of complexes")
    parser.add_argument("--output", default="MD_Simulation")
    parser.add_argument("--config", default="", help="JSON settings file")
    parser.add_argument("--gmx", default=None)
    parser.add_argument("--forcefield", default=None)
    parser.add_argument("--water", default=None)
    parser.add_argument("--nt", type=int, default=None)
    parser.add_argument("--gpu-id", default=None)
    parser.add_argument("--box-size", type=float, default=None)
    parser.add_argument("--box-type", default=None)
    parser.add_argument("--solvent-box", default=None)
    parser.add_argument("--maxwarn", type=int, default=None)
    parser.add_argument("--mdp-dir", default=None)
    parser.add_argument("--ligand", default=None, help="standard ligand residue name")
    parser.add_argument("--ligand-residue", default=None, help="source residue name/spec")
    parser.add_argument("--ligand-reference", default=None, help="SDF/MOL2 reference for bond orders")
    parser.add_argument("--ligand-charge", type=int, default=None)
    parser.add_argument("--cluster-cutoff", type=float, default=None)
    parser.add_argument("--cluster-method", default=None)
    parser.add_argument("--only", default="", help="comma separated stages to run")
    parser.add_argument("--force", default="", help="comma separated stages to rerun (or 'all')")
    parser.add_argument("--no-resume", action="store_true", help="ignore completed stages")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--no-mmgbsa", action="store_true")
    parser.add_argument("--no-interactions", action="store_true")
    parser.add_argument("--no-cleanup", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        settings = load_settings(args)
        input_path = Path(args.input).resolve()
        require(input_path.exists(), f"input path does not exist: {input_path}")
        output_root = Path(args.output).resolve()
        output_root.mkdir(parents=True, exist_ok=True)

        mdp_dir = resolve_mdp_dir(input_path, settings, output_root)
        discovered = discover_complexes(input_path, settings)
        require(bool(discovered), f"no input PDB files found under {input_path}")

        runs = [
            ComplexRun(name=name, source=pdb, directory=output_root / name)
            for name, pdb in discovered
        ]

        if args.dry_run:
            print_plan(runs, settings, mdp_dir)
            for run_ in runs:
                resolved = settings_for(settings, run_.name)
                print(f"\n{run_.name} -> {run_.directory}")
                for stage in STAGES:
                    state = PipelineState(run_.directory / "pipeline_state.json", run_.name)
                    if state.is_complete(stage) and artifacts_valid(stage, run_.directory):
                        print(f"  {stage:<22} skip (completed, artifacts valid)")
                    else:
                        print(f"  {stage:<22} run")
                if resolved.get("ligand_reference"):
                    print(f"  ligand reference: {resolved['ligand_reference']}")
            return 0

        version_paths = write_version_report(output_root / "Summary" / "reproducibility")
        print(f"reproducibility report: {version_paths[1]}")

        only_stages = {s.strip() for s in args.only.split(",") if s.strip()}
        unknown = only_stages - set(STAGES)
        if unknown:
            raise PipelineError(f"unknown stages in --only: {sorted(unknown)}")
        force = {s.strip() for s in args.force.split(",") if s.strip()}
        if "all" in force:
            force = set(STAGES)

        for run_ in runs:
            resolved = settings_for(settings, run_.name)
            print(f"\n=== {run_.name} -> {run_.directory}")
            run_complex(
                run_,
                resolved,
                mdp_dir,
                only_stages=only_stages or None,
                force_stages=force,
                resume=not args.no_resume,
                dry_run=False,
            )
            print(f"    status: {run_.status}")
            for stage, status in run_.stages.items():
                if status in ("failed", "blocked"):
                    print(f"    {stage}: {status}")
            if run_.error:
                print(f"    error: {run_.error.splitlines()[0] if run_.error else ''}")
            if run_.directory.is_dir():
                write_json(run_.directory / "complex_report.json", run_.report)

        write_summaries(output_root, runs, settings)
        print(f"\nsummary: {output_root / 'Summary' / 'All_Complexes_Summary.csv'}")
        return 0 if all(run_.status != "failed" for run_ in runs) else 1
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
