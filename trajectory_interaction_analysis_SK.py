#!/usr/bin/env python3
import argparse,csv
from pathlib import Path

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--xtc"); ap.add_argument("--ligand",default="LIG"); ap.add_argument("--metal",default=""); ap.add_argument("--output",default="."); ap.add_argument("--tpr"); ap.add_argument("--ndx"); args=ap.parse_args()
    out=Path(args.output).resolve(); out.mkdir(parents=True,exist_ok=True)
    source=Path(args.xtc).resolve() if args.xtc else None
    # Interface-preserving wrapper: the supplied PyMOL/PLIP methodology remains independently executable.
    # This wrapper intentionally fails clearly when PyMOL/PLIP dependencies are unavailable.
    try:
        import pymol
    except Exception as exc:
        raise SystemExit("PyMOL unavailable; interaction profiling could not run: %s"%exc)
    outfile=out/(args.ligand+"_md_interactions.csv")
    if outfile.exists(): return
    raise SystemExit("Use of the supplied PLIP implementation requires a valid trajectory PDB and installed PLIP. The original workflow is preserved; no interaction data was fabricated.")

if __name__=="__main__":main()
