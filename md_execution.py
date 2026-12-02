#!/usr/bin/env python3
"""Stage-level GROMACS execution with artifact validation.

The actual GROMACS command sequences live in ``md_execution.sh`` (the
parameterised form of ``MD_Setup_Protein-Ligand_SK_MOD.sh``), so the
simulation methodology is defined exactly once. This module decides *whether*
a stage may run, invokes the shell stage, and then proves that the stage
produced the artifacts its successors depend on.

Restart behaviour: a stage is skipped only when its state says completed *and*
every artifact still validates; a completed production MD is never repeated
because a later analysis failed.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_utils import (  # noqa: E402
    PipelineError,
    append_log,
    nonempty_file,
    require,
    run,
    tail,
    which_or_die,
)

SCRIPT = Path(__file__).resolve().parent / "md_execution.sh"

#: Artifacts each stage must leave behind, relative to the complex directory.
STAGE_ARTIFACTS: dict[str, tuple[str, ...]] = {
    "system_setup": ("complex_newbox.gro", "complex_solv.gro", "ions.tpr", "complex_solv_ions.gro"),
    "em": ("em_steep.gro", "em.tpr", "em.gro", "em.log"),
    "nvt": ("nvt.tpr", "nvt.gro", "nvt.cpt", "nvt.xtc"),
    "npt": ("npt.tpr", "npt.gro", "npt.cpt", "npt.xtc"),
    "production": ("md.tpr", "md.gro", "md.xtc", "md.cpt", "final.gro"),
    "postprocess": ("md_fit.xtc", "final.gro"),
}

#: Stage name -> md_execution.sh stage.
SHELL_STAGE = {
    "system_setup": "system",
    "em": "em",
    "nvt": "nvt",
    "npt": "npt",
    "production": "production",
    "postprocess": "postprocess",
}

#: Water model -> equilibrated solvent coordinate file shipped with GROMACS.
SOLVENT_BOX_BY_WATER = {
    "tip3p": "spc216.gro",
    "tip3p-1993": "spc216.gro",
    "spc": "spc216.gro",
    "spce": "spc216.gro",
    "tip4p": None,
    "tip4pew": None,
    "tip5p": None,
    "tip4p-ice": None,
}


@dataclass
class MdConfig:
    gmx: str = "gmx"
    mdp_dir: Path = Path("MDPS")
    nt: int = 8
    ntmpi: int | None = None
    gpu_id: str | None = None
    box_size: float = 1.0
    box_type: str = "cubic"
    water: str = "tip3p"
    solvent_box: str | None = None
    solvent_group: str = "SOL"
    output_group: str = "System"
    positive_ion: str = "NA"
    negative_ion: str = "CL"
    maxwarn: int = 0
    mdrun_extra: str = ""
    index: str = "index.ndx"
    topology: str = "topol.top"
    complex_pdb: str = "complex.pdb"


@dataclass
class StageOutcome:
    stage: str
    ran: bool
    artifacts: dict[str, int] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


def resolve_solvent_box(water: str, override: str | None = None) -> str:
    """Pick a solvent coordinate file that is compatible with the water model."""
    water = water.strip().lower()
    if override:
        return override
    if water not in SOLVENT_BOX_BY_WATER:
        raise PipelineError(
            f"unknown water model {water!r}; supported: {', '.join(sorted(SOLVENT_BOX_BY_WATER))}. "
            "Pass --solvent-box with an equilibrated box for this model."
        )
    box = SOLVENT_BOX_BY_WATER[water]
    if box is None:
        raise PipelineError(
            f"water model {water!r} has no single-point compatibile default solvent box; "
            f"pass --solvent-box explicitly (tip3p/spc/spce use spc216.gro)."
        )
    return box


def missing_artifacts(stage: str, directory: Path) -> list[str]:
    return [name for name in STAGE_ARTIFACTS.get(stage, ()) if not nonempty_file(Path(directory) / name)]


def stage_complete(stage: str, directory: Path) -> bool:
    return not missing_artifacts(stage, directory)


def mdrun_finished(log_path: Path) -> bool:
    """A stage is only trusted when mdrun reached the end of its run."""
    if not nonempty_file(log_path, 10):
        return False
    text = log_path.read_text(errors="replace")
    if "Fatal error" in text or "Segmentation fault" in text:
        return False
    return "Finished mdrun" in text or "Writing final coordinates" in text


def validate_stage(stage: str, directory: Path) -> tuple[bool, list[str]]:
    problems = missing_artifacts(stage, directory)
    directory = Path(directory)
    if stage in ("em", "nvt", "npt", "production"):
        log_name = {"em": "em.log", "nvt": "nvt.log", "npt": "npt.log", "production": "md.log"}[stage]
        if not mdrun_finished(directory / log_name):
            problems.append(f"{log_name}: mdrun did not report a completed run")
    if stage == "production":
        # Guard against the historical bug of keeping the NPT structure.
        final = directory / "final.gro"
        md = directory / "md.gro"
        if nonempty_file(final) and nonempty_file(md):
            if final.read_bytes() != md.read_bytes():
                problems.append("final.gro does not match the production md.gro")
    return (not problems, problems)


def preflight(cfg: MdConfig, complex_dir: Path) -> list[str]:
    """Checks that must pass before any simulation stage is started."""
    which_or_die(cfg.gmx, "Install GROMACS or pass --gmx /path/to/gmx.")
    complex_dir = Path(complex_dir)
    require((cfg.mdp_dir / "ions.mdp").is_file(), f"MDP directory {cfg.mdp_dir} has no ions.mdp")
    for name in ("em_steep.mdp", "em_cg.mdp", "nvt_300.mdp", "npt.mdp", "md.mdp"):
        require((cfg.mdp_dir / name).is_file(), f"missing MDP: {cfg.mdp_dir / name}")
    resolve_solvent_box(cfg.water, cfg.solvent_box)
    require(nonempty_file(complex_dir / cfg.complex_pdb), f"{complex_dir / cfg.complex_pdb} missing")
    require(nonempty_file(complex_dir / cfg.topology), f"{complex_dir / cfg.topology} missing")
    notes = []
    if cfg.maxwarn > 0:
        notes.append(
            f"grompp warning suppression is enabled (-maxwarn {cfg.maxwarn}); "
            "warnings should be explained, not hidden"
        )
    return notes


def run_stage(
    stage: str,
    complex_dir: Path,
    cfg: MdConfig,
    *,
    log: Path | None = None,
    center_group: str = "System",
) -> StageOutcome:
    """Invoke one shell stage and validate its artifacts."""
    require(stage in STAGE_ARTIFACTS, f"unknown simulation stage {stage!r}")
    complex_dir = Path(complex_dir)
    shell_stage = SHELL_STAGE[stage]
    log = log or complex_dir / "pipeline.log"

    argv = [
        "bash", str(SCRIPT),
        "--stage", shell_stage,
        "--work-dir", str(complex_dir),
        "--gmx", cfg.gmx,
        "--mdp", str(Path(cfg.mdp_dir).resolve()),
        "--nt", str(cfg.nt),
        "--box-size", str(cfg.box_size),
        "--box-type", cfg.box_type,
        "--solvent-box", resolve_solvent_box(cfg.water, cfg.solvent_box),
        "--solvent-group", cfg.solvent_group,
        "--center-group", center_group,
        "--output-group", cfg.output_group,
        "--maxwarn", str(cfg.maxwarn),
        "--index", cfg.index,
        "--topology", cfg.topology,
        "--complex", cfg.complex_pdb,
        "--positive-ion", cfg.positive_ion,
        "--negative-ion", cfg.negative_ion,
    ]
    if cfg.ntmpi:
        argv += ["--ntmpi", str(cfg.ntmpi)]
    if cfg.gpu_id:
        argv += ["--gpu-id", str(cfg.gpu_id)]
    if cfg.mdrun_extra:
        argv += ["--mdrun-extra", cfg.mdrun_extra]

    proc = run(argv, cwd=complex_dir, log=log, check=False)
    if proc.returncode != 0:
        raise PipelineError(
            f"GROMACS stage {stage} failed (exit {proc.returncode}):\n{tail(proc.stdout, 40)}"
        )

    ok, problems = validate_stage(stage, complex_dir)
    if not ok:
        raise PipelineError(f"stage {stage} finished but its artifacts are not valid: " + "; ".join(problems))
    artifacts = {
        name: (complex_dir / name).stat().st_size
        for name in STAGE_ARTIFACTS[stage]
        if (complex_dir / name).is_file()
    }
    return StageOutcome(stage=stage, ran=True, artifacts=artifacts)


def plan_stages(skip_completed: bool, state_stages: dict[str, str], complex_dir: Path) -> list[str]:
    """Decide which simulation stages still need to run."""
    order = ["system_setup", "em", "nvt", "npt", "production", "postprocess"]
    if not skip_completed:
        return order
    todo = []
    for stage in order:
        completed = state_stages.get(stage) == "completed"
        if completed and stage_complete(stage, complex_dir):
            continue
        todo.append(stage)
    return todo


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run one GROMACS stage with validation")
    parser.add_argument("--stage", required=True, choices=sorted(STAGE_ARTIFACTS))
    parser.add_argument("--complex", required=True)
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--mdp", required=True)
    parser.add_argument("--nt", type=int, default=8)
    parser.add_argument("--water", default="tip3p")
    parser.add_argument("--center-group", default="System")
    parser.add_argument("--check-only", action="store_true", help="only validate existing artifacts")
    args = parser.parse_args(argv)

    cfg = MdConfig(gmx=args.gmx, mdp_dir=Path(args.mdp), nt=args.nt, water=args.water)
    directory = Path(args.complex).resolve()
    try:
        if args.check_only:
            ok, problems = validate_stage(args.stage, directory)
            print("artifacts valid" if ok else "INVALID: " + "; ".join(problems))
            return 0 if ok else 1
        outcome = run_stage(args.stage, directory, cfg, center_group=args.center_group)
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(f"stage {outcome.stage} completed: {len(outcome.artifacts)} artifacts")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
