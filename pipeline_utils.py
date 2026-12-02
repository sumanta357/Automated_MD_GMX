#!/usr/bin/env python3
"""Shared utilities for the Automated_MD_GMX pipeline.

Everything here is standard library only so that the orchestrator, the
preprocessor and the report generators can run on a bare Python install.
Optional third-party packages (MDAnalysis, matplotlib) are imported lazily by
the modules that actually need them.

Contents
--------
run()                  subprocess wrapper that records every command and its
                       output in a per-complex log file
PipelineState          persistent per-complex stage state (pipeline_state.json)
parse_gro()/parse_ndx()/write_ndx()/xvg_data()
                       small GROMACS file-format readers used by index_manager,
                       analysis_pipeline and cleanup_pipeline
write_json()/read_json()
                       atomic JSON helpers
collect_versions()     reproducibility report of tool and library versions
"""

from __future__ import annotations

import importlib
import json
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Sequence

# --------------------------------------------------------------------------
# Pipeline vocabulary
# --------------------------------------------------------------------------

#: Ordered stages. Analysis is split into independently restartable sub-stages
#: so that a failed interaction profile never forces a production MD rerun.
STAGES: tuple[str, ...] = (
    "preprocessing",
    "topology",
    "system_setup",
    "em",
    "nvt",
    "npt",
    "production",
    "postprocess",
    "analysis_rmsd",
    "analysis_clustering",
    "mmgbsa",
    "interaction_profiling",
    "cleanup",
)

#: Stages that depend on production MD having completed.
POST_PRODUCTION_STAGES: tuple[str, ...] = (
    "production",
    "postprocess",
    "analysis_rmsd",
    "analysis_clustering",
    "mmgbsa",
    "interaction_profiling",
    "cleanup",
)

STAGE_DEPENDENCIES: dict[str, tuple[str, ...]] = {
    "preprocessing": (),
    "topology": ("preprocessing",),
    "system_setup": ("topology",),
    "em": ("system_setup",),
    "nvt": ("em",),
    "npt": ("nvt",),
    "production": ("npt",),
    "postprocess": ("production",),
    "analysis_rmsd": ("postprocess",),
    "analysis_clustering": ("postprocess",),
    "mmgbsa": ("postprocess",),
    "interaction_profiling": ("postprocess",),
    "cleanup": (
        "production",
        "postprocess",
        "analysis_rmsd",
        "analysis_clustering",
        "mmgbsa",
        "interaction_profiling",
    ),
}

STATUS_PENDING = "pending"
STATUS_RUNNING = "running"
STATUS_COMPLETED = "completed"
STATUS_FAILED = "failed"
STATUS_SKIPPED = "skipped"


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class PipelineError(RuntimeError):
    """Raised for any recoverable pipeline failure with a human explanation."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise PipelineError(message)


# --------------------------------------------------------------------------
# Command execution
# --------------------------------------------------------------------------

def _as_text(chunk) -> str:
    if chunk is None:
        return ""
    if isinstance(chunk, bytes):
        return chunk.decode("utf-8", "replace")
    return chunk


def append_log(log: Path | None, text: str) -> None:
    if log is None:
        return
    log = Path(log)
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8", errors="replace") as handle:
        handle.write(text)
        if not text.endswith("\n"):
            handle.write("\n")


def run(
    cmd: Sequence[object],
    cwd: Path | str | None = None,
    log: Path | None = None,
    check: bool = True,
    stdin: str | None = None,
    env: dict[str, str] | None = None,
    timeout: float | None = None,
) -> subprocess.CompletedProcess:
    """Run a command, log it verbatim, and return the completed process.

    ``stdout`` and ``stderr`` are merged so that GROMACS warnings appear in
    order next to the messages they belong to.
    """
    argv = [str(part) for part in cmd]
    printable = " ".join(argv)
    append_log(log, f"\n$ {printable}" + (f"   (cwd={cwd})" if cwd else ""))

    full_env = dict(os.environ)
    full_env.setdefault("GMX_MAXBACKUP", "-1")  # never let gmx rename previous outputs
    if env:
        full_env.update({str(k): str(v) for k, v in env.items()})

    try:
        proc = subprocess.run(
            argv,
            cwd=str(cwd) if cwd else None,
            input=stdin,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            env=full_env,
            timeout=timeout,
        )
    except FileNotFoundError as exc:
        raise PipelineError(f"Executable not found: {argv[0]!r} ({exc})") from exc
    except subprocess.TimeoutExpired as exc:
        append_log(log, f"TIMEOUT after {timeout}s: {printable}")
        raise PipelineError(f"Command timed out after {timeout}s: {printable}") from exc

    output = _as_text(proc.stdout)
    append_log(log, output.rstrip())
    if check and proc.returncode != 0:
        raise PipelineError(
            f"Command failed (exit {proc.returncode}): {printable}\n{tail(output)}"
        )
    return proc


def tail(text: str, lines: int = 25) -> str:
    parts = _as_text(text).strip().splitlines()
    return "\n".join(parts[-lines:])


# --------------------------------------------------------------------------
# Small file helpers
# --------------------------------------------------------------------------

def nonempty_file(path: Path | str, min_bytes: int = 1) -> bool:
    path = Path(path)
    try:
        return path.is_file() and path.stat().st_size >= min_bytes
    except OSError:
        return False


def write_json(path: Path | str, data) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=False, default=str) + "\n")
    tmp.replace(path)
    return path


def read_json(path: Path | str, default=None):
    path = Path(path)
    if not path.is_file():
        return default
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return default


# --------------------------------------------------------------------------
# GROMACS file formats
# --------------------------------------------------------------------------

@dataclass
class GroAtom:
    index: int          # 1-based position in the coordinate file
    resnum: int
    resname: str
    atomname: str
    x: float
    y: float
    z: float
    raw: str = ""


@dataclass
class GroFile:
    title: str
    atoms: list[GroAtom] = field(default_factory=list)
    box: str = ""


def parse_gro(path: Path | str) -> GroFile:
    """Parse a fixed-column .gro file (coordinates only, no velocities)."""
    path = Path(path)
    lines = path.read_text(errors="replace").splitlines()
    require(len(lines) >= 3, f"{path} is not a readable .gro file")
    title = lines[0]
    try:
        declared = int(lines[1].strip())
    except ValueError as exc:
        raise PipelineError(f"{path}: second line is not an atom count") from exc
    atoms: list[GroAtom] = []
    for offset, line in enumerate(lines[2:2 + declared], start=1):
        if len(line) < 44:
            raise PipelineError(f"{path}: truncated .gro record: {line!r}")
        try:
            atoms.append(
                GroAtom(
                    index=offset,
                    resnum=int(line[0:5]),
                    resname=line[5:10].strip(),
                    atomname=line[10:15].strip(),
                    x=float(line[20:28]),
                    y=float(line[28:36]),
                    z=float(line[36:44]),
                    raw=line,
                )
            )
        except ValueError as exc:
            raise PipelineError(f"{path}: malformed .gro record: {line!r}") from exc
    require(
        len(atoms) == declared,
        f"{path}: header declares {declared} atoms but {len(atoms)} were read",
    )
    box = lines[2 + declared].strip() if len(lines) > 2 + declared else ""
    return GroFile(title=title, atoms=atoms, box=box)


def parse_ndx(path: Path | str) -> list[tuple[str, list[int]]]:
    """Parse an index file into ``[(group_name, [atom_numbers]), ...]``."""
    path = Path(path)
    groups: list[tuple[str, list[int]]] = []
    name: str | None = None
    numbers: list[int] = []
    for line in path.read_text(errors="replace").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("["):
            if name is not None:
                groups.append((name, numbers))
            name = stripped.strip("[]").strip()
            numbers = []
        elif name is not None:
            numbers.extend(int(tok) for tok in stripped.split())
    if name is not None:
        groups.append((name, numbers))
    return groups


def write_ndx(path: Path | str, groups: dict[str, list[int]] | list[tuple[str, list[int]]]) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    items = list(groups.items()) if isinstance(groups, dict) else list(groups)
    chunks: list[str] = []
    for group_name, atoms in items:
        chunks.append(f"[ {group_name} ]")
        for start in range(0, len(atoms), 10):
            chunks.append(" ".join(str(a) for a in atoms[start:start + 10]))
    path.write_text("\n".join(chunks) + "\n")
    return path


@dataclass
class XvgData:
    """Numeric columns of an .xvg file plus its axis legends."""

    columns: list[list[float]]
    xlabel: str = ""
    ylabel: str = ""
    title: str = ""

    @property
    def n_rows(self) -> int:
        return len(self.columns[0]) if self.columns else 0

    def paired(self) -> list[tuple[float, float]]:
        if len(self.columns) < 2:
            return []
        return list(zip(self.columns[0], self.columns[1]))


def xvg_data(path: Path | str, n_columns: int | None = None) -> XvgData:
    """Read an .xvg file without numpy.

    GROMACS 2023 can emit a compact multi-column layout with an
    ``&`` separator; that ordering is expanded so every returned column lines
    up row by row.
    """
    path = Path(path)
    text = path.read_text(errors="replace")
    xlabel = ylabel = title = ""
    rows: list[list[float]] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        lowered = stripped.lower()
        if lowered.startswith("@"):
            if "xaxis" in lowered and "label" in lowered:
                xlabel = stripped.split('"')[1] if '"' in stripped else stripped
            elif "yaxis" in lowered and "label" in lowered:
                ylabel = stripped.split('"')[1] if '"' in stripped else stripped
            elif lowered.startswith("@ title"):
                title = stripped.split('"')[1] if '"' in stripped else stripped
            continue
        if stripped.startswith(("#", "&")):
            continue
        parts = stripped.split()
        try:
            values = [float(p) for p in parts]
        except ValueError:
            continue
        if n_columns is None:
            rows.append(values)
        elif len(values) == n_columns:
            rows.append(values)
        elif rows and len(values) == 1:
            rows[-1].append(values[0])
        else:
            rows.append(values)
    width = max((len(r) for r in rows), default=0)
    columns = [[r[i] for r in rows if len(r) > i] for i in range(width)]
    return XvgData(columns=columns, xlabel=xlabel, ylabel=ylabel, title=title)


def write_csv(path: Path | str, header: Sequence[str], rows: Iterable[Sequence[object]]) -> Path:
    import csv

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    return path


# --------------------------------------------------------------------------
# Per-complex state
# --------------------------------------------------------------------------

class PipelineState:
    """Persistent stage state for one complex (``pipeline_state.json``).

    The state file records intent and evidence: a stage is only treated as
    complete when it is marked completed *and* its artifacts still validate
    (validation lives in ``run_multi_complex.py``).
    """

    def __init__(self, path: Path | str, complex_name: str = ""):
        self.path = Path(path)
        self.complex_name = complex_name
        payload = read_json(self.path, default=None)
        if isinstance(payload, dict):
            self.data = payload
            self.complex_name = payload.get("complex", complex_name) or complex_name
        else:
            self.data = {
                "complex": complex_name,
                "created": utc_now(),
                "updated": utc_now(),
                "stages": {},
                "metadata": {},
                "history": [],
            }

    # -- stage access ------------------------------------------------------
    def status(self, stage: str) -> str:
        entry = self.data.setdefault("stages", {}).get(stage) or {}
        return entry.get("status", STATUS_PENDING)

    def is_complete(self, stage: str) -> bool:
        return self.status(stage) == STATUS_COMPLETED

    def entry(self, stage: str) -> dict:
        return self.data.setdefault("stages", {}).get(stage) or {}

    def record(
        self,
        stage: str,
        status: str,
        message: str = "",
        artifacts: Sequence[str] | None = None,
        **extra,
    ) -> None:
        stages = self.data.setdefault("stages", {})
        entry = dict(stages.get(stage) or {})
        entry.update({"status": status, "updated": utc_now()})
        if message:
            entry["message"] = message
        if artifacts is not None:
            entry["artifacts"] = [str(a) for a in artifacts]
        if status == STATUS_COMPLETED:
            entry["completed_at"] = entry["updated"]
            entry.pop("error", None)
        if status == STATUS_FAILED:
            entry["error"] = message or "failed"
        entry.update({k: v for k, v in extra.items() if v is not None})
        stages[stage] = entry
        history = self.data.setdefault("history", [])
        history.append({"stage": stage, "status": status, "at": entry["updated"], "message": message})
        del history[:-500]
        self.save()

    def metadata(self, key: str, default=None):
        return self.data.setdefault("metadata", {}).get(key, default)

    def set_metadata(self, **values) -> None:
        self.data.setdefault("metadata", {}).update(values)
        self.save()

    def reset_from(self, stage: str) -> list[str]:
        """Invalidate ``stage`` and everything downstream of it."""
        cleared: list[str] = []
        start = STAGES.index(stage) if stage in STAGES else 0
        for later in STAGES[start:]:
            entry = self.data.setdefault("stages", {}).get(later)
            if entry:
                entry["status"] = STATUS_PENDING
                entry.pop("completed_at", None)
                cleared.append(later)
        if cleared:
            self.save()
        return cleared

    def save(self) -> None:
        self.data["updated"] = utc_now()
        write_json(self.path, self.data)

    # -- convenience -------------------------------------------------------
    def completed_stages(self) -> list[str]:
        return [s for s in STAGES if self.is_complete(s)]

    def pending_stages(self) -> list[str]:
        return [s for s in STAGES if not self.is_complete(s)]


# --------------------------------------------------------------------------
# Reproducibility
# --------------------------------------------------------------------------

_VERSION_MODULES = ("MDAnalysis", "numpy", "matplotlib", "rdkit", "openbabel")


def collect_versions(
    executables: Sequence[str] = ("gmx", "obabel", "acpype", "gmx_MMPBSA", "plip"),
    modules: Sequence[str] = _VERSION_MODULES,
) -> dict:
    """Record tool and library versions without failing when tools are absent."""
    report: dict = {
        "generated": utc_now(),
        "python": sys.version.split()[0],
        "executables": {},
        "modules": {},
    }
    for exe in executables:
        resolved = shutil.which(exe)
        if not resolved:
            report["executables"][exe] = {"available": False}
            continue
        info: dict = {"available": True, "path": resolved}
        try:
            proc = subprocess.run(
                [resolved, "--version"],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            info["version_output"] = " | ".join(
                line.strip() for line in _as_text(proc.stdout).splitlines()[:3] if line.strip()
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            info["version_output"] = f"unavailable ({exc})"
        report["executables"][exe] = info
    for module_name in modules:
        try:
            module = importlib.import_module(module_name)
        except Exception:  # pragma: no cover - depends on the environment
            report["modules"][module_name] = {"available": False}
            continue
        version = getattr(module, "__version__", None)
        if version is None and module_name == "openbabel":
            version = getattr(getattr(module, "openbabel", None), "__version__", None)
        report["modules"][module_name] = {"available": True, "version": str(version or "unknown")}
    return report


def write_version_report(directory: Path | str) -> tuple[Path, Path]:
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    report = collect_versions()
    json_path = write_json(directory / "dependency_versions.json", report)
    lines = [f"Reproducibility report ({report['generated']})", f"python: {report['python']}"]
    lines.append("")
    lines.append("Executables:")
    for exe, info in report["executables"].items():
        if info.get("available"):
            lines.append(f"  {exe}: {info['version_output']}  [{info['path']}]")
        else:
            lines.append(f"  {exe}: NOT FOUND")
    lines.append("")
    lines.append("Python modules:")
    for module_name, info in report["modules"].items():
        if info.get("available"):
            lines.append(f"  {module_name}: {info['version']}")
        else:
            lines.append(f"  {module_name}: not installed")
    text_path = directory / "dependency_versions.txt"
    text_path.write_text("\n".join(lines) + "\n")
    return json_path, text_path


# --------------------------------------------------------------------------
# Misc
# --------------------------------------------------------------------------

def safe_name(text: str) -> str:
    """Filesystem-friendly identifier that keeps things readable."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip())
    cleaned = cleaned.strip("._-")
    return cleaned or "complex"


def which_or_die(executable: str, hint: str = "") -> str:
    resolved = shutil.which(executable)
    if not resolved:
        raise PipelineError(
            f"Required executable {executable!r} was not found on PATH."
            + (f" {hint}" if hint else "")
        )
    return resolved
