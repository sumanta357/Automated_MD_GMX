#!/usr/bin/env python3
"""Protein-ligand preprocessing: ligand/metal/cofactor detection, altloc handling,
ligand and receptor PDB extraction, and a machine-readable report.
"""
from __future__ import annotations
import argparse
import csv
from pathlib import Path

METALS={"LI","NA","MG","K","CA","MN","FE","CO","NI","CU","ZN","SR","MO","PD","AG","CD","SN","BA","PT","AU","HG","PB","U"}
WATER={"HOH","WAT","TIP","TIP3","SOL","H2O"}
COFACTORS={"ATP","ADP","AMP","GTP","GDP","FMN","FAD","NAD","NDP","HEM","HEME","OXY","BME","EDO","SO4","PO4","ACT"}

def atoms(pdb):
    for line in pdb.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ","HETATM")):
            yield line

def infer_element(line):
    element=line[76:78].strip().upper() if len(line)>=78 else ""
    if element:
        return element
    atom=line[12:16].strip()
    if atom and atom[0].isdigit(): atom=atom[1:].strip()
    if len(atom)>=2 and atom[:2].upper() in {"MG","MN","FE","CO","NI","CU","ZN","CD","HG","PB","BR","CL","NA","CA","ZN"}: return atom[:2].upper()
    return atom[0].upper()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--input",required=True)
    ap.add_argument("--output",required=True)
    ap.add_argument("--ligand-residue",default="")
    ap.add_argument("--ligand-name",default="LIG")
    args=ap.parse_args()
    source=Path(args.input).resolve(); out=Path(args.output).resolve(); out.mkdir(parents=True,exist_ok=True)
    ligands=set(); metals=set(); cofactors=set(); residues={}
    kept=[]
    for line in atoms(source):
        alt=line[16:17]
        if alt not in (" ","A"):
            continue
        resname=line[17:20].strip().upper()
        element=infer_element(line)
        residues[(line[21:22],line[22:26].strip(),resname)]=element
        if element in METALS:
            metals.add(resname)
        elif resname in COFACTORS:
            cofactors.add(resname)
        elif resname not in WATER:
            ligands.add(resname)
    candidates=[args.ligand_residue.upper()] if args.ligand_residue else sorted(ligands)
    chosen=candidates[0] if candidates and candidates[0] in ligands else (sorted(ligands,key=lambda x:(len(x),x))[0] if ligands else "")
    if not chosen:
        raise SystemExit("No ligand candidate detected")

    processed=[]; ligand=[]; receptor=[]
    for line in atoms(source):
        alt=line[16:17]
        if alt not in (" ","A"): continue
        resname=line[17:20].strip().upper(); element=infer_element(line)
        if resname==chosen:
            line="ATOM  "+line[6:17]+args.ligand_name.ljust(3)+line[20:] if line.startswith("HETATM") else line[:17]+args.ligand_name.ljust(3)+line[20:]
            ligand.append(line)
        elif element in METALS:
            line=line[:17]+element.rjust(3)+line[20:]
            line=line[:21]+"M"+line[22:] if len(line)>22 else line
            receptor.append(line)
            processed.append(line)
            continue
        elif resname not in WATER:
            receptor.append(line)
        processed.append(line)
    (out/"processed_complex.pdb").write_text("\n".join(processed)+"\nEND\n")
    (out/f"{args.ligand_name}.pdb").write_text("\n".join(ligand)+"\nEND\n")
    (out/"receptor.pdb").write_text("\n".join(receptor)+"\nEND\n")
    report=out/"preprocessing_report.txt"
    report.write_text("Source: %s\nLigand residue: %s -> %s\nLigands detected: %s\nMetals detected: %s\nCofactors detected: %s\n"%(source,chosen,args.ligand_name,",".join(sorted(ligands)),",".join(sorted(metals)),",".join(sorted(cofactors))))
    with (out/"preprocessing_summary.csv").open("w",newline="") as f:
        csv.writer(f).writerows([["source",str(source)],["ligand_source",chosen],["ligand_standard",args.ligand_name],["metals",",".join(sorted(metals))],["cofactors",",".join(sorted(cofactors))]])

if __name__=="__main__": main()
