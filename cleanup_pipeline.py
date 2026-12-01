#!/usr/bin/env python3
"""Validation-dependent cleanup. Never removes TPR/XTC/final structure/topology/index/results."""
from __future__ import annotations
import argparse,csv
from pathlib import Path

PROTECTED={"md.tpr","md.xtc","final.gro","topol.top","ligand.itp","ligand.gro","index.ndx","processed_complex.pdb","representative_complex.pdb","FINAL_RESULTS_MMGBSA.dat","FINAL_RESULTS_MMGBSA.csv"}
DELETABLE={".trr",".edr",".bak",".tmp","~"}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--complex",required=True); ap.add_argument("--report",required=True); args=ap.parse_args()
    cwd=Path(args.complex).resolve(); report=Path(args.report).resolve(); report.parent.mkdir(parents=True,exist_ok=True)
    prod=cwd/"06_Production_MD"; analysis=cwd/"07_Analysis"
    if not (prod/"md.tpr").exists() or not (prod/"md.xtc").exists(): raise SystemExit("Production evidence missing")
    # Cleanup is opt-in and requires a validated production trajectory plus required analysis directories.
    required=[analysis/"RMSD",analysis/"RMSF",analysis/"Ligand_RMSD",analysis/"Clustering"]
    if not all(p.exists() for p in required): raise SystemExit("Required analyses missing")
    deleted=[]
    for p in sorted(cwd.rglob("*")):
        if not p.is_file() or p.name in PROTECTED: continue
        if p.suffix in DELETABLE or p.name.endswith("~") or p.name.startswith("tmp_"):
            deleted.append(str(p.relative_to(cwd))); p.unlink()
    with report.open("w",newline="") as f:
        w=csv.writer(f); w.writerow(["Deleted_File"]); w.writerows([[x] for x in deleted])

if __name__=="__main__": main()
