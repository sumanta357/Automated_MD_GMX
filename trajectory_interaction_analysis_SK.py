#!/usr/bin/env python3
import argparse
import csv
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tpr", required=False)
    ap.add_argument("--xtc", required=False)
    ap.add_argument("--ndx", required=False)
    ap.add_argument("--ligand", required=False, default="")
    ap.add_argument("--metal", required=False, default="")
    ap.add_argument("--output", required=False, default=".")
    args = ap.ap.parse_args() if False else ap.parse_args()

    out = Path(args.output).resolve(); out.mkdir(parents=True, exist_ok=True)
    ligand = args.ligand.strip().upper()
    metals = [x.strip().upper() for x in args.metal.split(",") if x.strip()] if args.metal else []

    if args.xtc:
        traj = Path(args.xtc).resolve()
        struc = traj.with_suffix(".pdb")
        if not struc.exists():
            struc = traj.parent / "final.gro"
    else:
        traj = Path("md_clean.xtc").resolve()
        struc = Path("md_clean.pdb").resolve()

    try:
        import pymol as p
    except Exception as exc:
        print(f"PyMOL unavailable: {exc}", file=sys.stderr)
        return 2

    import xml.etree.ElementTree as ET
    p.cmd.load(str(struc))
    p.cmd.load_traj(str(traj))
    n_frames=p.cmd.count_frames()
    frames=out / "frames"; frames.mkdir(exist_ok=True)
    counts=Counter(); frame_interactions={}

    for i in range(1,n_frames+1):
        p.cmd.frame(i)
        pdb=frames/f"frame_{i:04d}.pdb"
        p.cmd.save(str(pdb),"all")
        report=frames/f"frame_{i:04d}_report.xml"
        subprocess.run(["plip","-f",str(pdb),"-x","-q","-o",str(frames)],check=False)
        candidates=list(frames.glob(f"frame_{i:04d}*_report.xml"))+list(Path.cwd().glob(f"frame_{i:04d}*_report.xml"))
        if not candidates:
            pdb.unlink(missing_ok=True); continue
        report=candidates[0]
        try:
            root=ET.parse(report).getroot()
        except Exception:
            continue
        signatures=set()
        allowed={ligand,*metals}
        for site in root.findall('.//bindingsite'):
            hetid=(site.findtext('./identifiers/hetid') or '').strip().upper()
            if hetid not in allowed:
                continue
            interactions=site.find('interactions')
            if interactions is None:
                continue
            for interaction_type in interactions:
                for interaction in interaction_type:
                    restype=interaction.findtext('restype') or ''
                    resnr=interaction.findtext('resnr') or ''
                    reschain=interaction.findtext('reschain') or ''
                    restype_lig=interaction.findtext('restype_lig') or ''
                    resnr_lig=interaction.findtext('resnr_lig') or ''
                    reschain_lig=interaction.findtext('reschain_lig') or ''
                    if interaction_type.tag == 'metal_complexes':
                        metal_type=interaction.findtext('metal_type') or ''
                        target_type=interaction.findtext('target_type') or ''
                        signature=f"metal_complex:{restype}{resnr}{reschain}->{restype_lig}{resnr_lig}{reschain_lig}:metal={metal_type}:atom={target_type}"
                    else:
                        itype=interaction_type.tag[:-1]
                        signature=f"{itype}:{restype}{resnr}{reschain}->{restype_lig}{resnr_lig}{reschain_lig}"
                    signatures.add(signature)
        counts.update(signatures)
        frame_interactions[f"frame_{i:04d}"]=signatures
        pdb.unlink(missing_ok=True)

    outfile=out / (f"{ligand}_{'_'.join(metals)}_md_interactions.csv" if ligand else "md_interactions.csv")
    with outfile.open("w",newline="") as f:
        w=csv.writer(f); w.writerow(["Interaction_Signature","Frames_Occurred"])
        for signature,count in sorted(counts.items(),key=lambda x:x[1],reverse=True):
            w.writerow([signature,count])
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
