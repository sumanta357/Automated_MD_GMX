# Automated protein–ligand GROMACS pipeline

## Implemented modules

- `run_multi_complex.py` — independent multi-complex orchestration and stage restart
- `preprocess_complex.py` — ligand/metal/cofactor detection and PDB preprocessing
- `analysis_pipeline.py` — RMSD/RMSF/ligand-RMSD and GROMACS clustering entry points
- `cleanup_pipeline.py` — validation-gated intermediate cleanup
- `trajectory_interaction_analysis_SK.py` — supplied interaction workflow CLI wrapper
- `mmgbsa.sh` — supplied MM/GBSA workflow with positional arguments

## Usage

```bash
python3 run_multi_complex.py --input input --output MD_Simulation --ligand LIG --ligand-residue UNL
```

## Scientific constraints

- Existing MDP parameters are used unchanged.
- Ligand bond orders are not guessed from PDB coordinates. Supply a validated SDF/MOL2/CCD reference and parameterisation workflow for full chemistry validation.
- Metal force-field parameters and coordination restraints are complex-specific and must be supplied/validated.
- The pipeline does not claim successful MM/GBSA or interaction profiling unless the tool runs and records completion.
- Representative-pose extraction and plotting require a complete GROMACS run and are intentionally not fabricated when artifacts are absent.

Original files and the audit are retained under `bkp/` and `docs/`.
