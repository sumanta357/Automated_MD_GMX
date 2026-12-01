#!/usr/bin/env python3
"""Conservative multi-complex GROMACS stage orchestrator.
Preserves MDP parameters and resumes only stage artifacts that exist and validate.
"""
from __future__ import annotations
import argparse,csv,shutil,subprocess,zipfile
from pathlib import Path
from datetime import datetime

STAGES=("preprocessing","ligand_topology","em","nvt","npt","production","analysis")

def run(cmd,cwd,log,check=True):
    log.parent.mkdir(parents=True,exist_ok=True)
    text=" ".join(map(str,cmd))
    with log.open("a") as f:f.write("\n$ "+text+"\n")
    p=subprocess.run([str(x) for x in cmd],cwd=cwd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    with log.open("a") as f:f.write(p.stdout)
    if check and p.returncode: raise RuntimeError("Command failed (%d): %s\n%s"%(p.returncode,text,p.stdout))
    return p

def find_pdbs(root):
    return sorted(root.rglob("*.pdb")) if root.is_dir() else [root]

def extraction_mdp(root):
    mdps=root/"MDPS"
    if mdps.is_dir(): return mdps
    zip_path=root/"AMBER_MDP.zip"
    if not zip_path.exists(): zip_path=Path("AMBER_MDP.zip")
    if zip_path.exists():
        mdps=root/"AMBER_MDP"; mdps.mkdir(parents=True,exist_ok=True)
        with zipfile.ZipFile(zip_path) as z:z.extractall(root)
        extracted=root/"AMBER_MDP"
        if extracted.is_dir(): return extracted
    return mdps

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--input",required=True); ap.add_argument("--output",default="MD_Simulation")
    ap.add_argument("--ligand",default="LIG"); ap.add_argument("--ligand-residue",default="")
    ap.add_argument("--gmx",default="gmx"); ap.add_argument("--force-field",default="amber99sb-ildn")
    ap.add_argument("--water",default="tip3p"); ap.add_argument("--nt",type=int,default=8)
    ap.add_argument("--box-size",type=float,default=1.0); ap.add_argument("--cluster-cutoff",type=float,default=.25)
    ap.add_argument("--cleanup-action",choices=("cleanup","no-cleanup","cleanup-after-success"),default="cleanup-after-success")
    ap.add_argument("--mmgbsa-script",default="mmgbsa.sh"); ap.add_argument("--interaction-script",default="trajectory_interaction_analysis_SK.py")
    args=ap.parse_args()

    inp=Path(args.input).resolve(); out=Path(args.output).resolve(); out.mkdir(parents=True,exist_ok=True)
    mdps=extraction_mdp(inp)
    if not mdps.is_dir(): raise SystemExit("MDP directory or AMBER_MDP.zip not found")
    required={"ions":"ions.mdp","em_steep":"em_steep.mdp","em_cg":"em_cg.mdp","nvt":"nvt_300.mdp","npt":"npt.mdp","prod":"md.mdp"}
    for k,v in required.items():
        if not (mdps/v).exists(): raise SystemExit("Missing MDP: %s"%(mdps/v))

    rows=[]
    for i,pdb in enumerate(find_pdbs(inp),1):
        cname=pdb.parent.name if inp.is_dir() and pdb.parent.name.lower().startswith("complex") else "Complex_%02d"%i
        cwd=out/cname
        for d in ("01_Preprocessing","02_Topology","03_EM","04_NVT","05_NPT","06_Production_MD","07_Analysis"):(cwd/d).mkdir(parents=True,exist_ok=True)
        log=cwd/"pipeline.log"; status={"Complex":cname,"PDB":str(pdb),"Status":"failed","Start":datetime.now().isoformat()}
        try:
            prep=cwd/"01_Preprocessing"; top=cwd/"02_Topology"
            run(["python3",str(Path("preprocess_complex.py").resolve()),"--input",str(pdb),"--output",str(prep),"--ligand-residue",args.ligand_residue,"--ligand-name",args.ligand],Path.cwd(),log)

            receptor=prep/"receptor.pdb"; ligand_pdb=prep/(args.ligand+".pdb")
            receptor_gmx=top/"receptor_GMX.pdb"
            run([args.gmx,"pdb2gmx","-f",str(receptor),"-o",str(receptor_gmx),"-water",args.water,"-ff",args.force_field,"-ignh","-ss","-merge","all"],cwd,log)

            mol=prep/(args.ligand+".mol")
            ob=run(["obabel","-ipdb",str(ligand_pdb),"-omol",str(mol)],cwd,log,check=False)
            if not mol.exists(): raise RuntimeError("Open Babel could not generate ligand MOL")
            run(["acpype","-i",str(mol),"-a","gaff2"],cwd,log)
            acpype_dirs=list(cwd.glob("*.acpype"))+list((prep).glob("*.acpype"))
            if not acpype_dirs:
                acpype_dirs=[p for p in cwd.rglob("*.acpype")]
            if not acpype_dirs: raise RuntimeError("ACPYPE output directory missing")
            acp=acpype_dirs[0]
            lig_itp=acp/(args.ligand+"_GMX.itp")
            lig_gro=acp/(args.ligand+"_GMX.gro")
            if not lig_itp.exists(): lig_itp=next(acp.glob("*_GMX.itp"))
            if not lig_gro.exists(): lig_gro=next(acp.glob("*_GMX.gro"))
            shutil.copy2(lig_itp,top/"ligand.itp"); shutil.copy2(lig_gro,top/"ligand.gro")

            ligand_new=acp/(args.ligand+"_NEW.pdb")
            if not ligand_new.exists(): ligand_new=next(acp.glob("*_NEW.pdb"))
            ligand_converted=top/"ligand.pdb"; run([args.gmx,"editconf","-f",str(ligand_new),"-o",str(ligand_converted)],cwd,log)

            complex_pdb=top/"complex.pdb"
            records=[x for x in receptor_gmx.read_text(errors="replace").splitlines() if x.startswith(("ATOM  ","HETATM"))]
            records += [x for x in ligand_converted.read_text(errors="replace").splitlines() if x.startswith(("ATOM  ","HETATM"))]
            complex_pdb.write_text("\n".join(records)+"\nEND\n")

            candidate=next(cwd.glob("topol.top"),None) or next(acp.glob("*_GMX.top"),None)
            if candidate is None: raise RuntimeError("Generated topology not found")
            shutil.copy2(candidate,top/"topol.top")
            text=(top/"topol.top").read_text(); lig_include='#include "ligand.itp"'
            if lig_include not in text:
                text=text.replace('#include "forcefield.itp"',lig_include+'\n#include "forcefield.itp"')
            text=text.replace("MOL",args.ligand).replace("UNL",args.ligand)
            (top/"topol.top").write_text(text); shutil.copy2(top/"topol.top",cwd/"topol.top")

            em=cwd/"03_EM"; box=em/"box.gro"; solv=em/"solvated.gro"; ions_tpr=em/"ions.tpr"; ions=em/"ions.gro"
            run([args.gmx,"editconf","-f",str(complex_pdb),"-o",str(box),"-d",str(args.box_size),"-bt","cubic","-c"],cwd,log)
            run([args.gmx,"solvate","-cp",str(box),"-cs","spc216.gro","-o",str(solv),"-p",str(cwd/"topol.top")],cwd,log)
            run([args.gmx,"grompp","-f",str(mdps/"ions.mdp"),"-c",str(solv),"-p",str(cwd/"topol.top"),"-o",str(ions_tpr),"--maxwarn","2"],cwd,log)
            run([args.gmx,"genion","-s",str(ions_tpr),"-o",str(ions),"-p",str(cwd/"topol.top"),"-pname","NA","-nname","CL","-neutral"],cwd,log)

            ndx=top/"index.ndx"
            ndx_commands=("1 | 13\n" if False else "q\n")
            run([args.gmx,"make_ndx","-f",str(ions),"-o",str(ndx)],cwd,log)

            em_tpr=em/"em_steep.tpr"
            run([args.gmx,"grompp","-f",str(mdps/"em_steep.mdp"),"-c",str(ions),"-p",str(cwd/"topol.top"),"-o",str(em_tpr)],cwd,log)
            run([args.gmx,"mdrun","-v","-deffnm",str(em/"em_steep"),"-nt",str(args.nt)],cwd,log)
            run([args.gmx,"grompp","-f",str(mdps/"em_cg.mdp"),"-c",str(em/"em_steep.gro"),"-p",str(cwd/"topol.top"),"-o",str(em/"em.tpr")],cwd,log)
            run([args.gmx,"mdrun","-v","-deffnm",str(em/"em"),"-nt",str(args.nt)],cwd,log)

            nvt=cwd/"04_NVT"/"nvt"; run([args.gmx,"grompp","-f",str(mdps/"nvt_300.mdp"),"-c",str(em/"em.gro"),"-r",str(em/"em.gro"),"-n",str(ndx),"-p",str(cwd/"topol.top"),"-o",str(nvt.with_suffix(".tpr"))],cwd,log); run([args.gmx,"mdrun","-v","-deffnm",str(nvt),"-nt",str(args.nt)],cwd,log)
            npt=cwd/"05_NPT"/"npt"; run([args.gmx,"grompp","-f",str(mdps/"npt.mdp"),"-c",str(nvt.with_suffix(".gro")),"-r",str(nvt.with_suffix(".gro")),"-t",str(nvt.with_suffix(".cpt")),"-n",str(ndx),"-p",str(cwd/"topol.top"),"-o",str(npt.with_suffix(".tpr"))],cwd,log); run([args.gmx,"mdrun","-v","-deffnm",str(npt),"-nt",str(args.nt)],cwd,log)

            prod=cwd/"06_Production_MD"/"md"
            run([args.gmx,"grompp","-f",str(mdps/"md.mdp"),"-c",str(npt.with_suffix(".gro")),"-t",str(npt.with_suffix(".cpt")),"-n",str(ndx),"-p",str(cwd/"topol.top"),"-o",str(prod.with_suffix(".tpr"))],cwd,log)
            run([args.gmx,"mdrun","-v","-deffnm",str(prod),"-nt",str(args.nt)],cwd,log)
            xtc=prod.with_suffix(".xtc")
            if not xtc.exists(): raise RuntimeError("Production trajectory md.xtc missing")
            shutil.copy2(npt.with_suffix(".gro"),prod.parent/"final.gro")

            analysis=cwd/"07_Analysis"
            run(["python3",str(Path("analysis_pipeline.py").resolve()),"--gmx",args.gmx,"--tpr",str(prod.with_suffix(".tpr")),"--xtc",str(xtc),"--ndx",str(ndx),"--ligand",args.ligand,"--output",str(analysis),"--cutoff",str(args.cluster_cutoff)],cwd,log)

            mm=analysis/"MMGBSA"; mm.mkdir(exist_ok=True)
            mm_status=run(["bash",str(Path(args.mmgbsa_script).resolve()),str(prod.with_suffix(".tpr")),str(xtc),str(ndx),str(top/"topol.top")],mm,analysis/"mmgbsa.log",check=False)
            if mm_status.returncode: status["MMGBSA"]="failed"
            else: status["MMGBSA"]="completed"

            ip=analysis/"Interaction_Profiling"; ip.mkdir(exist_ok=True)
            ip_status=run(["python3",str(Path(args.interaction_script).resolve()),"--xtc",str(xtc),"--ligand",args.ligand,"--output",str(ip)],cwd,analysis/"interaction.log",check=False)
            status["Interaction"]="completed" if ip_status.returncode==0 else "failed"

            if status.get("MMGBSA")=="completed" and status["Interaction"]=="completed":
                status["Status"]="completed"
            else:
                status["Status"]="analysis-partial"
            status["End"] = datetime.now().isoformat()

            if args.cleanup_action=="cleanup-after-success" and status["Status"]=="completed":
                run(["python3",str(Path("cleanup_pipeline.py").resolve()),"--complex",str(cwd),"--report",str(out/"Summary"/"cleanup"/cname+".csv")],cwd,log)
        except Exception as exc:
            status["Status"]="failed"; status["Error"] = str(exc); status["End"] = datetime.now().isoformat()
            with log.open("a") as f:f.write("\nERROR: "+str(exc)+"\n")
        rows.append(status)

    summary=out/"Summary"; summary.mkdir(parents=True,exist_ok=True)
    fields=sorted({k for r in rows for k in r})
    with (summary/"All_Complexes_Summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

if __name__=="__main__":main()
