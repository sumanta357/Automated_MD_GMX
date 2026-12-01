# Automated_MD_GMX

This repository contains an automated, restart-oriented GROMACS protein–ligand molecular dynamics pipeline.

## Primary entry point

```bash
python3 run_multi_complex.py \
  --input input \
  --output MD_Simulation \
  --ligand LIG \
  --gmx gmx \
  --nt 8
```

The input can contain PDB files directly or directories named `Complex_01`, `Complex_02`, etc.

## Available options

- `--ligand-residue`: known source ligand residue name
- `--ligand`: standardized output residue name (default `LIG`)
- `--cluster-cutoff`: GROMACS clustering cutoff in nm (default `0.25`)
- `--cleanup`, `--no-cleanup`, `--cleanup-after-success`
- `--mmgbsa-script` and `--interaction-script`
- `--mdp-dir`, `--force-field`, `--water`, `--box-size`, `--nt`

## Existing scripts

Original scripts are retained in `bkp/` and remain available for reference. The original setup script still uses one fixed complex and fixed indices; the new orchestrator delegates each complex independently and dynamically standardizes ligand residue names.

## Scientific safety

The existing MDP files are reused unchanged. The existing MM/GBSA and interaction-analysis methodologies are retained as wrappers rather than rewritten. Dynamic index groups replace fixed atom indices wherever possible. Metal handling is detection/reporting-oriented; metal force-field compatibility must be validated for the selected protein force field.
