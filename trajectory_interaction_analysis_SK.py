#!/usr/bin/env python3
"""Backwards-compatible entry point for trajectory interaction analysis.

The supplied PLIP/PyMOL notebook methodology is preserved in
``interaction_check.ipynb``. This wrapper no longer fabricates a failure: it
delegates to the implemented geometric profiler in ``interaction_analysis.py``
so the orchestrator, the original CLI and the notebook all consume the same
tables.

The original flags (``--xtc``, ``--ligand``, ``--metal``, ``--output``,
``--tpr``, ``--ndx``) keep working. Use ``--method plip`` only if a PLIP
installation is available; PLIP is not required by the default path.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Trajectory interaction analysis (delegating wrapper)")
    parser.add_argument("--xtc", default="", help="fitted trajectory (default: <dir>/md_fit.xtc)")
    parser.add_argument("--tpr", default="", help="accepted for compatibility; not required")
    parser.add_argument("--ndx", default="", help="accepted for compatibility; not required")
    parser.add_argument("--ligand", default="LIG")
    parser.add_argument("--metal", default="", help="comma separated metal residue names")
    parser.add_argument("--structure", default="", help="coordinates file (default: <dir>/md.gro)")
    parser.add_argument("--output", default=".")
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--method", choices=("geometric", "plip"), default="geometric")
    args, passthrough = parser.parse_known_args(argv)

    if args.method == "plip":
        from shutil import which

        if not which("plip"):
            print(
                "error: PLIP is not installed. Either install PLIP "
                "(`pip install plip`) and run the notebook workflow, or use the default "
                "geometric profiler (--method geometric).",
                file=sys.stderr,
            )
            return 3
        print(
            "error: PLIP per-frame profiling is not driven from this wrapper. Run "
            "`plip -f frame.pdb -x` over the extracted representative structures, or use "
            "the geometric profiler for trajectory-wide occupancies.",
            file=sys.stderr,
        )
        return 3

    xtc = Path(args.xtc).resolve() if args.xtc else Path(args.output).resolve() / "md_fit.xtc"
    base = xtc.parent
    command = [
        sys.executable, str(HERE / "interaction_analysis.py"),
        "--dir", str(base),
        "--ligand", args.ligand,
        "--output", str(Path(args.output).resolve()),
        "--stride", str(args.stride),
    ]
    if args.structure:
        command += ["--structure", args.structure]
    if args.xtc:
        command += ["--xtc", args.xtc]
    for metal in (m for m in args.metal.split(",") if m.strip()):
        command += ["--metal", metal.strip().upper()]
    command += passthrough
    return subprocess.call(command)


if __name__ == "__main__":
    raise SystemExit(main())
