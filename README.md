# Automated MD GROMACS pipeline

## Run

```bash
python3 run_multi_complex.py --input input --output MD_Simulation --ligand LIG
```

Input may be a directory containing PDB files or `Complex_*` directories. The existing MDP files are read from `MDPS/` or extracted from `AMBER_MDP.zip`.

## Backup

The original setup and analysis scripts are preserved under `bkp/`.

## Safety

- Existing MDP parameters are not changed automatically.
- Successful stages are reused on restart.
- A failed complex does not stop other complexes.
- Metal parameters and ligand bond orders require validated external chemical references when PDB data is insufficient.
