#!/usr/bin/env python3
"""Post-production GROMACS analysis and cleanup helpers."""
from __future__ import annotations
import argparse,csv,subprocess,shutil
from pathlib import Path

def run(cmd,cwd,log):
    with log.open("a") as f: f.write("\n$ "+" ".join(map(str,cmd))+"\n")
    p=subprocess.run([str(x) for x in cmd],cwd=cwd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    with log.open("a") as f: f.write(p.stdout)
    if p.returncode: raise RuntimeError("Command failed: %s\n%s"%(cmd,p.stdout))

def stats(values):
    import statistics
    return {"mean":statistics.fmean(values),"std":statistics.pstdev(values),"min":min(values),"max":max(values)}

def parse_xvg(path):
    rows=[]
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("#","@","&")): continue
        parts=line.split()
        if len(parts)>=2:
            try: rows.append((float(parts[0]),float(parts[1])))
            except ValueError: pass
    return rows

def xvg_to_csv(path):
    dst=path.with_suffix(".csv")
    rows=parse_xvg(path)
    with dst.open("w",newline="") as f:
        w=csv.writer(f); w.writerow(["Time_ns","RMSD_nm"] if "rmsd" in path.name.lower() else ["Time_ns","Value"])
        w.writerows(rows)
    vals=[v for _,v in rows]
    if vals:
        with dst.with_suffix(".statistics.txt").open("w") as f:
            s=stats(vals)
            f.write("mean=%g\nstd=%g\nmin=%g\nmax=%g\n"%(s["mean"],s["std"],s["min"],s["max"]))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--gmx",default="gmx")
    ap.add_argument("--tpr",required=True)
    ap.add_argument("--xtc",required=True)
    ap.add_argument("--ndx",required=True)
    ap.add_argument("--ligand",required=True)
    ap.add_argument("--output",required=True)
    ap.add_argument("--cutoff",type=float,default=.25)
    args=ap.parse_args()
    out=Path(args.output).resolve(); out.mkdir(parents=True,exist_ok=True); log=out/"analysis.log"

    rms=out/"RMSD"; rms.mkdir(exist_ok=True)
    run([args.gmx,"rms","-s",args.tpr,"-f",args.xtc,"-n",args.ndx,"-o",str(rms/"protein_rmsd.xvg"),"-tu","ns","-fit","rot+trans"],out,log)
    xvg_to_csv(rms/"protein_rmsd.xvg")

    ca=rms/"protein_ca_rmsd.xvg"
    run([args.gmx,"rms","-s",args.tpr,"-f",args.xtc,"-n",args.ndx,"-o",str(ca),"-tu","ns","-fit","rot+trans"],out,log)

    rmsf=out/"RMSF"; rmsf.mkdir(exist_ok=True)
    run([args.gmx,"rmsf","-s",args.tpr,"-f",args.xtc,"-n",args.ndx,"-o",str(rmsf/"protein_rmsf.xvg"),"-res"],out,log)
    xvg_to_csv(rmsf/"protein_rmsf.xvg")

    lig=out/"Ligand_RMSD"; lig.mkdir(exist_ok=True)
    run([args.gmx,"rms","-s",args.tpr,"-f",args.xtc,"-n",args.ndx,"-o",str(lig/"ligand_aligned_rmsd.xvg"),"-tu","ns","-fit","rot+trans"],out,log)
    run([args.gmx,"rms","-s",args.tpr,"-f",args.xtc,"-n",args.ndx,"-o",str(lig/"ligand_fitted_rmsd.xvg"),"-tu","ns","-fit","none"],out,log)
    xvg_to_csv(lig/"ligand_aligned_rmsd.xvg"); xvg_to_csv(lig/"ligand_fitted_rmsd.xvg")

    cluster=out/"Clustering"; cluster.mkdir(exist_ok=True)
    run([args.gmx,"cluster","-s",args.tpr,"-f",args.xtc,"-n",args.ndx,"-cutoff",str(args.cutoff),"-clid",str(cluster/"cluster_population.xvg")],out,log)

if __name__=="__main__": main()
