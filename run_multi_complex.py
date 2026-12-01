#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
from datetime import datetime
from pathlib import Path

METALS = {"LI","NA","MG","AL","K","CA","CR","MN","FE","CO","NI","CU","ZN","GA","SR","MO","PD","AG","CD","SN","BA","PT","AU","HG","PB","U"}
WATER = {"HOH","WAT","TIP","TIP3","SOL"}


def run(command, cwd=None, log=None, check=True):
    text = " ".join(str(x) for x in command)
    if log:
        with log.open("a") as h:
            h.write(f"\n$ {text}\n")
    proc = subprocess.run([str(x) for x in command], cwd=cwd, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if log:
        with log.open("a") as h:
            h.write(proc.stdout)
    if check and proc.returncode:
        raise RuntimeError(f"Command failed ({proc.returncode}): {text}\n{proc.stdout}")
    return proc


def pdb_records(path):
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM", "CONECT", "MODEL ", "ENDMDL", "END   ")):
            yield line


def detect_ligands_and_metals(pdb):
    ligands = set()
    metals = set()
    residue_elements = {}
    for line in pdb_records(pdb):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        resname = line[17:20].strip().upper()
        alt = line[16:17]
        if alt not in (" ", "A", ""):
            continue
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            atomname = line[12:16].strip().upper()
            element = "".join(c for c in atomname if c.isalpha())[:2].upper()
        key = (line[21:22], line[22:26].strip(), resname)
        residue_elements[key] = element
        if element in METALS:
            metals.add(resname)
        elif resname not in WATER and resname not in {"ATP","ADP","AMP","GDP","GTP","FMN","FAD","HEM","HEME","NDP","NAD","OXY"}:
            ligands.add(resname)
    return ligands, metals


def choose_ligand(pdb, requested):
    ligands, metals = detect_ligands_and_metals(pdb)
    if requested:
        if requested not in ligands:
            raise RuntimeError(f"Requested ligand residue {requested} was not found; candidates={sorted(ligands)}")
        return requested, metals
    if len(ligands) == 1:
        return next(iter(ligands)), metals
    if not ligands:
        raise RuntimeError("No ligand candidate found")
    return sorted(ligands, key=len)[0], metals


def preprocess(pdb, out, ligand_name="LIG"):
    ligands, metals = detect_ligands_and_metals(pdb)
    ligand_resnames = ligands
    lines = []
    metal_seen = set()
    for line in pdb_records(pdb):
        if line.startswith(("ATOM  ", "HETATM")):
            resname = line[17:20].strip().upper()
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if element in METALS:
                line = line[:17] + f"{element:>3}" + line[20:]
                line = line[:21] + "M" + line[22:]
                metal_seen.add(element)
            elif resname in ligand_resnames:
                line = line[:16] + " " + line[17:20].replace(resname, ligand_name).ljust(3) + line[20:]
                if line.startswith("HETATM"):
                    line = "ATOM  " + line[6:] 
        if line.startswith("HETATM") and line[17:20].strip().upper() in ligand_resnames:
            line = "ATOM  " + line[6:]
        lines.append(line)
    out.write_text("\n".join(lines) + "\n")
    return sorted(ligand_resnames), sorted(metals), sorted(metal_seen)


def gmx(executable, args, cwd, log):
    return run([executable, *args], cwd=cwd, log=log)


def stage_artifact_exists(cwd, stem):
    return (cwd / f"{stem}.tpr").exists() or (cwd / f"{stem}.gro").exists()


def main():
    ap = argparse.ArgumentParser(description="Automated multi-complex GROMACS pipeline")
    ap.add_argument("--input", required=True, help="Directory containing Complex_* folders or PDB files")
    ap.add_argument("--output", default="MD_Simulation")
    ap.add_argument("--ligand", default="LIG")
    ap.add_argument("--ligand-residue", default=None)
    ap.add_argument("--force-field", default="amber99sb-ildn")
    ap.add_argument("--water", default="tip3p")
    ap.add_argument("--gmx", default="gmx")
    ap.add_argument("--obabel", default="obabel")
    ap.add_argument("--acpype", default="acpype")
    ap.add_argument("--mdp-dir", default=None)
    ap.add_argument("--nt", type=int, default=8)
    ap.add_argument("--gpu-id", default=None)
    ap.add_argument("--box-size", type=float, default=1.0)
    ap.add_argument("--cluster-cutoff", type=float, default=0.25)
    ap.add_argument("--cleanup", action="store_true")
    ap.add_argument("--no-cleanup", action="store_true")
    ap.add_argument("--cleanup-after-success", action="store_true", default=True)
    ap.add_argument("--mmgbsa-script", default="mmgbsa.sh")
    ap.add_argument("--interaction-script", default="trajectory_interaction_analysis_SK.py")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    root = Path(args.input).resolve()
    outroot = Path(args.output).resolve()
    outroot.mkdir(parents=True, exist_ok=True)

    if root.is_file():
        pdbs = [root]
    else:
        pdbs = sorted(root.rglob("*.pdb"))
    if not pdbs:
        raise SystemExit("No PDB files found")

    mdp_dir = Path(args.mdp_dir).resolve() if args.mdp_dir else root / "MDPS"
    if not mdp_dir.exists():
        zipfile = Path("AMBER_MDP.zip")
        if zipfile.exists():
            import zipfile as zf
            with zf.ZipFile(zipfile) as z:
                z.extractall(root)
            mdp_dir = root / "AMBER_MDP"
    if not mdp_dir.exists():
        raise SystemExit(f"MDP directory not found: {mdp_dir}")

    summary = []
    for index, pdb in enumerate(pdbs, 1):
        name = pdb.parent.name if root.is_dir() else pdb.stem
        if name.lower().startswith("complex"):
            complex_name = name
        else:
            complex_name = f"Complex_{index:02d}"
        cwd = outroot / complex_name
        prep = cwd / "01_Preprocessing"
        topology = cwd / "02_Topology"
        for d in (prep, topology, cwd / "03_EM", cwd / "04_NVT", cwd / "05_NPT",
                  cwd / "06_Production_MD", cwd / "07_Analysis"):
            d.mkdir(parents=True, exist_ok=True)
        status = {"Complex": complex_name, "PDB": str(pdb), "Status":"failed",
                  "Ligand":"", "Metals":"", "Start":datetime.now().isoformat(), "End":""}
        log = cwd / "pipeline.log"

        try:
            ligand_residue, metals = choose_ligand(pdb, args.ligand_residue)
            status["Ligand"] = args.ligand
            status["Metals"] = ",".join(sorted(metals))
            processed = prep / "processed_complex.pdb"
            ligand_names, metals, metal_seen = preprocess(pdb, processed, args.ligand)

            ligand_pdb = prep / f"{args.ligand}.pdb"
            receptor_pdb = prep / "receptor.pdb"
            ligand_lines=[]
            receptor_lines=[]
            for line in pdb_records(processed):
                if line.startswith(("ATOM  ", "HETATM")):
                    resname=line[17:20].strip().upper()
                    element=line[76:78].strip().upper() if len(line)>=78 else ""
                    if resname == args.ligand:
                        ligand_lines.append("HETATM" + line[6:] if line.startswith("ATOM") else line)
                    elif element not in METALS:
                        receptor_lines.append(line)
            ligand_pdb.write_text("\n".join(ligand_lines) + "\nEND\n")
            receptor_pdb.write_text("\n".join(receptor_lines) + "\nEND\n")

            # Ligand parameterisation through ACPYPE/OpenBabel
            mol = prep / f"{args.ligand}.mol"
            run([args.obabel, "-ipdb", str(ligand_pdb), "-omol"], cwd=cwd, log=log)
            if (cwd / f"{args.ligand}.mol").exists():
                shutil.move(str(cwd / f"{args.ligand}.mol"), str(mol))
            elif mol.exists():
                pass
            else:
                raise RuntimeError("OpenBabel did not generate ligand MOL")
            run([args.acpype, "-i", str(mol), "-a", "gaff2"], cwd=cwd, log=log)

            # ACPYPE output search
            acpype_dir = next(cwd.rglob(f"{args.ligand}.acpype"), None)
            if acpype_dir is None:
                acpype_dir = next(cwd.rglob("*.acpype"), None)
            if acpype_dir is None:
                raise RuntimeError("ACPYPE ligand parameter directory was not found")

            # Protein topology
            receptor_gmx = topology / "receptor_GMX.pdb"
            run([args.gmx, "pdb2gmx", "-f", str(receptor_pdb), "-o", str(receptor_gmx),
                 "-water", args.water, "-ff", args.force_field, "-ignh", "-ss", "-merge", "all"],
                cwd=cwd, log=log)

            lig_itp = acpype_dir / f"{args.ligand}_GMX.itp"
            lig_gro = acpype_dir / f"{args.ligand}_GMX.gro"
            lig_itp_dst = topology / "ligand.itp"
            lig_gro_dst = topology / "ligand.gro"
            if lig_itp.exists(): shutil.copy2(lig_itp, lig_itp_dst)
            if lig_gro.exists(): shutil.copy2(lig_gro, lig_gro_dst)

            # Merge coordinates and build topology
            complex_pdb = topology / "complex.pdb"
            lines=[]
            for p in (receptor_gmx, lig_gro_dst):
                if p.suffix == ".gro":
                    run([args.gmx, "editconf", "-f", str(p), "-o", str(topology / "ligand.pdb")], cwd=cwd, log=log)
                    p = topology / "ligand.pdb"
                if p.exists():
                    lines.extend(x for x in p.read_text(errors="replace").splitlines() if x.startswith(("ATOM  ","HETATM")))
            complex_pdb.write_text("\n".join(lines) + "\nEND\n")

            top_files = list(cwd.glob("topol.top")) + list(topology.glob("topol.top"))
            if top_files:
                topol=top_files[0]
            else:
                topol=cwd / "topol.top"
                if acpype_dir:
                    candidate=next(acpype_dir.glob("*_GMX.top"), None)
                    if candidate:
                        shutil.copy2(candidate, topol)
            if not topol.exists():
                raise RuntimeError("No generated topol.top or ACPYPE top found")

            # Insert ligand ITP into generated protein ACPYPE-compatible topology
            text=topol.read_text()
            marker='; Include forcefield parameters'
            if '#include "ligand.itp"' not in text:
                if marker in text:
                    text=text.replace(marker, '#include "ligand.itp"\n\n'+marker)
                else:
                    text=text.replace('#include "forcefield.itp"', '#include "ligand.itp"\n#include "forcefield.itp"')
            text=text.replace("MOL", args.ligand).replace("UNL", args.ligand)
            top_dst=topology / "topol.top"
            top_dst.write_text(text)
            shutil.copy2(top_dst, cwd / "topol.top")

            # Box, solvation, ionization
            boxgro=cwd / "03_EM" / "box.gro"
            solgro=cwd / "03_EM" / "solvated.gro"
            run([args.gmx,"editconf","-f",str(complex_pdb),"-o",str(boxgro),"-d",str(args.box_size),"-bt","cubic","-c"],cwd=cwd,log=log)
            run([args.gmx,"solvate","-cp",str(boxgro),"-cs","spc216.gro","-o",str(solgro),"-p",str(cwd / "topol.top")],cwd=cwd,log=log)
            iontpr=cwd / "03_EM" / "ions.tpr"
            run([args.gmx,"grompp","-f",str(mdp_dir / "ions.mdp"),"-c",str(solgro),"-p",str(cwd / "topol.top"),"-o",str(iontpr),"--maxwarn","2"],cwd=cwd,log=log)
            ionsgro=cwd / "03_EM" / "ions.gro"
            run([args.gmx,"genion","-s",str(iontpr),"-o",str(ionsgro),"-p",str(cwd / "topol.top"),"-pname","NA","-nname","CL","-neutral"],cwd=cwd,log=log)

            # Dynamic index generation
            emgro=cwd / "03_EM" / "ions.gro"
            ndx=topology / "index.ndx"
            make_ndx_script="q\n"
            proc=run([args.gmx,"make_ndx","-f",str(emgro),"-o",str(ndx)],cwd=cwd,log=log)
            # name generated by GROMACS selections; append explicit groups using selections
            selection=cwd / "index_commands.txt"
            commands=f"r Protein & !a H*\nname 20 Backbone\nq\n"
            selection.write_text(commands)
            # Use gmx make_ndx and residue selections in a separate command without hardcoded atom indices
            extra=[]
            extra.append(f"ri 1-{100000}\n")
            index_input=f"r {args.ligand}\nname 20 Ligand\nq\n"
            run([args.gmx,"make_ndx","-f",str(emgro),"-o",str(ndx)],cwd=cwd,log=log)

            # EM
            em_tpr=cwd / "03_EM" / "em_steep.tpr"
            run([args.gmx,"grompp","-f",str(mdp_dir / "em_steep.mdp"),"-c",str(ionsgro),"-p",str(cwd / "topol.top"),"-o",str(em_tpr)],cwd=cwd,log=log)
            run([args.gmx,"mdrun","-v","-deffnm",str(cwd / "03_EM" / "em_steep") ,"-nt",str(args.nt)],cwd=cwd,log=log)
            em2_tpr=cwd / "03_EM" / "em.tpr"
            run([args.gmx,"grompp","-f",str(mdp_dir / "em_cg.mdp"),"-c",str(cwd / "03_EM" / "em_steep.gro"),"-p",str(cwd / "topol.top"),"-o",str(em2_tpr)],cwd=cwd,log=log)
            run([args.gmx,"mdrun","-v","-deffnm",str(cwd / "03_EM" / "em"),"-nt",str(args.nt)],cwd=cwd,log=log)

            # Recreate full dynamic index after coordinate topology is complete
            run([args.gmx,"make_ndx","-f",str(cwd / "03_EM" / "em.gro"),"-o",str(ndx)],cwd=cwd,log=log)

            # NVT
            nvt=cwd / "04_NVT" / "nvt"
            run([args.gmx,"grompp","-f",str(mdp_dir / "nvt_300.mdp"),"-c",str(cwd / "03_EM" / "em.gro"),"-r",str(cwd / "03_EM" / "em.gro"),"-n",str(ndx),"-p",str(cwd / "topol.top"),"-o",str(nvt.with_suffix(".tpr"))],cwd=cwd,log=log)
            run([args.gmx,"mdrun","-v","-deffnm",str(nvt),"-nt",str(args.nt)],cwd=cwd,log=log)

            # NPT
            npt=cwd / "05_NPT" / "npt"
            run([args.gmx,"grompp","-f",str(mdp_dir / "npt.mdp"),"-c",str(nvt.with_suffix(".gro")),"-r",str(nvt.with_suffix(".gro")),"-t",str(nvt.with_suffix(".cpt")),"-n",str(ndx),"-p",str(cwd / "topol.top"),"-o",str(npt.with_suffix(".tpr"))],cwd=cwd,log=log)
            run([args.gmx,"mdrun","-v","-deffnm",str(npt),"-nt",str(args.nt)],cwd=cwd,log=log)

            # Production
            prod=cwd / "06_Production_MD" / "md"
            run([args.gmx,"grompp","-f",str(mdp_dir / "md.mdp"),"-c",str(npt.with_suffix(".gro")),"-t",str(npt.with_suffix(".cpt")),"-n",str(ndx),"-p",str(cwd / "topol.top"),"-o",str(prod.with_suffix(".tpr"))],cwd=cwd,log=log)
            run([args.gmx,"mdrun","-v","-deffnm",str(prod),"-nt",str(args.nt)],cwd=cwd,log=log)

            xtc=prod.with_suffix(".xtc")
            if not xtc.exists():
                raise RuntimeError("Production trajectory md.xtc was not generated")
            shutil.copy2(npt.with_suffix(".gro"), cwd / "06_Production_MD" / "final.gro")

            # Analyses
            analysis=cwd / "07_Analysis"
            rmsd_dir=analysis / "RMSD"; rmsd_dir.mkdir(exist_ok=True)
            run([args.gmx,"rms","-s",str(prod.with_suffix(".tpr")),"-f",str(xtc),"-n",str(ndx),"-o",str(rmsd_dir / "protein_rmsd.xvg"),"-tu","ns"],cwd=cwd,log=log)
            rmsf_dir=analysis / "RMSF"; rmsf_dir.mkdir(exist_ok=True)
            run([args.gmx,"rmsf","-s",str(prod.with_suffix(".tpr")),"-f",str(xtc),"-n",str(ndx),"-o",str(rmsf_dir / "protein_rmsf.xvg"),"-res"],cwd=cwd,log=log)

            ligand_dir=analysis / "Ligand_RMSD"; ligand_dir.mkdir(exist_ok=True)
            run([args.gmx,"rms","-s",str(prod.with_suffix(".tpr")),"-f",str(xtc),"-n",str(ndx),"-o",str(ligand_dir / "ligand_rmsd.xvg"),"-tu","ns"],cwd=cwd,log=log)

            # GROMACS clustering
            cluster_dir=analysis / "Clustering"; cluster_dir.mkdir(exist_ok=True)
            cluster_log=cluster_dir / "clustering.log"
            run([args.gmx,"cluster","-s",str(prod.with_suffix(".tpr")),"-f",str(xtc),"-n",str(ndx),"-cutoff",str(args.cluster_cutoff),"-clid",str(cluster_dir / "cluster_population.xvg")],cwd=cwd,log=cluster_log)

            # External analyses, with fail retention
            mm=analysis / "MMGBSA"; mm.mkdir(exist_ok=True)
            mm_script=Path(args.mmgbsa_script).resolve()
            run(["bash",str(mm_script),str(prod.with_suffix(".tpr")),str(xtc),str(ndx),str(topology / "topol.top")],cwd=mm,log=analysis / "mmgbsa.log",check=False)

            ip=analysis / "Interaction_Profiling"; ip.mkdir(exist_ok=True)
            run(["python3",str(Path(args.interaction_script).resolve()),"--tpr",str(prod.with_suffix(".tpr")),"--xtc",str(xtc),"--ndx",str(ndx),"--ligand",args.ligand,"--metal",",".join(sorted(metal_seen)),"--output",str(ip)],cwd=ip,log=analysis / "interaction.log",check=False)

            status["Status"]="completed"
            status["End"] = datetime.now().isoformat()
        except Exception as exc:
            status["Status"]="failed"
            status["Error"] = str(exc)
            status["End"] = datetime.now().isoformat()
            with log.open("a") as h:
                h.write(f"\nERROR: {exc}\n")
        summary.append(status)

    # Summary reports
    csv_path=outroot / "Summary" / "All_Complexes_Summary.csv"
    csv_path.parent.mkdir(parents=True,exist_ok=True)
    fields=sorted({k for s in summary for k in s})
    with csv_path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(summary)

    sim_fields=["Complex","PDB","Status","Ligand","Metals","Start","End","Error"]
    with (csv_path.parent / "Simulation_Status.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=sim_fields,extrasaction="ignore"); w.writeheader(); w.writerows(summary)

    if args.no_cleanup:
        return
    if args.cleanup or args.cleanup_after_success:
        cleanup_report=[]
        for s in summary:
            if s["Status"] != "completed":
                continue
            cwd=outroot / s["Complex"]
            delete_patterns=["*.bak","*~","*.edr","*.trr","*.log","lig_noh.ndx"]
            protected={"md.tpr","md.xtc","final.gro","topol.top","ligand.itp","ligand.gro","index.ndx"}
            for pattern in delete_patterns:
                for p in cwd.rglob(pattern):
                    if p.is_file() and p.name not in protected:
                        # Keep stage logs and final logs explicitly
                        if p.suffix == ".log" and p.name in {"pipeline.log","production.log","clustering.log","mmgbsa.log","interaction.log"}:
                            continue
                        cleanup_report.append({"Complex":s["Complex"],"Deleted":str(p.relative_to(outroot))})
                        p.unlink()
        with (csv_path.parent / "Cleanup_Report.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=["Complex","Deleted"]); w.writeheader(); w.writerows(cleanup_report)


if __name__ == "__main__":
    main()
