# Automated protein–ligand GROMACS pipeline

Classical MD of protein–ligand complexes with a validated, restartable
orchestration layer:

PDB → classification/preprocessing → topology (pdb2gmx + ACPYPE/GAFF2) →
solvation/ions → dynamic index groups → EM → NVT → NPT → production MD → PBC
treatment → RMSD/RMSF/ligand RMSD → clustering + representative poses →
MM/GBSA → trajectory interaction profiling → validation-gated cleanup.

The simulation methodology is the repository's original one
(`MD_Setup_Protein-Ligand_SK_MOD.sh`, kept unchanged as the reference, see
`bkp/` for the pre-upgrade copies). The MDP parameters in `AMBER_MDP.zip` are
used unmodified. What changed is everything around the physics: detection,
validation, indexing, analysis, restart and bookkeeping.

## Requirements

| Component | Needed for | Notes |
| --- | --- | --- |
| GROMACS ≥ 2023 (`gmx`) | everything except preprocessing | `gmx cluster -clndx`, `gmx rms` selections |
| Open Babel (`obabel`) | ligand parameterisation | MOL/SDF conversion |
| ACPYPE + AmberTools | ligand topology | GAFF2 charges |
| `gmx_MMPBSA` | MM/GBSA stage | skippable with `--no-mmgbsa` |
| Python 3.9+ | all Python modules | standard library only for core control |
| MDAnalysis | interaction profiling | `pip install MDAnalysis` |
| matplotlib | plots and interaction bars | optional; skipped cleanly if absent |

The pipeline reports exactly which of these were found in
`Summary/reproducibility/dependency_versions.{json,txt}`.

## Quick start

```bash
# one directory per complex, each containing one PDB
python3 run_multi_complex.py --input input --output MD_Simulation \
    --ligand LIG --ligand-residue UNL

# inspect the plan without touching GROMACS
python3 run_multi_complex.py --input input --output MD_Simulation --dry-run

# re-run only the analyses that failed (production MD is not repeated)
python3 run_multi_complex.py --input input --force interaction_profiling

# also supported: a single PDB, a config file, custom resource settings
python3 run_multi_complex.py --input complex.pdb --output run1 --nt 16 --gpu-id 0
python3 run_multi_complex.py --input input --config pipeline.json
```

Ligand selection is deliberately unambiguous: when more than one hetero residue
qualifies, preprocessing stops and lists the candidates. Name the intended one
with `--ligand-residue UNL` (or `UNL:A:501`, `UNL,NAG` for multi-residue
ligands). A silent guess would change the chemistry of the simulated system.

## Modules

| File | Responsibility |
| --- | --- |
| `run_multi_complex.py` | controller: discovery, per-complex state, restart, summary |
| `preprocess_complex.py` | residue classification, altlocs, ligand/metal/cofactor separation, reports |
| `topology_manager.py` | pdb2gmx, ACPYPE/GAFF2, topology integration and grompp validation |
| `index_manager.py` | one central dynamic `index.ndx` with semantic groups, cross-checked against `gmx make_ndx` |
| `md_execution.sh` | parameterised simulation stages (the reference workflow) |
| `md_execution.py` | stage invocation plus artifact validation (`mdrun` completion, production structure) |
| `analysis_pipeline.py` | RMSD/RMSF/ligand RMSD, clustering, representative poses, plots |
| `mmgbsa.sh` | MM/GBSA with groups resolved by name and validated results |
| `interaction_analysis.py` | per-frame H-bonds, hydrophobic, salt bridges, π-stacking, metal coordination |
| `trajectory_interaction_analysis_SK.py` | compatibility wrapper delegating to the profiler |
| `cleanup_pipeline.py` | validation-gated removal of intermediates |
| `pipeline_utils.py` | command runner, `.gro`/`.ndx`/`.xvg` parsing, state, version report |

## Stage state and restarts

Every complex directory holds `pipeline_state.json`:

```json
{
  "complex": "Complex_01",
  "stages": {
    "preprocessing":   {"status": "completed"},
    "topology":        {"status": "completed"},
    "system_setup":    {"status": "completed"},
    "em":              {"status": "completed"},
    "nvt":             {"status": "completed"},
    "npt":             {"status": "completed"},
    "production":      {"status": "completed"},
    "postprocess":     {"status": "completed"},
    "analysis_rmsd":   {"status": "completed"},
    "analysis_clustering": {"status": "completed"},
    "mmgbsa":          {"status": "failed", "error": "gmx_MMPBSA not installed"},
    "interaction_profiling": {"status": "completed"},
    "cleanup":         {"status": "pending"}
  }
}
```

A stage is skipped only when the state says `completed` **and** its artifacts
still validate. A failed MM/GBSA or interaction profile therefore restarts just
that stage. Useful controls: `--only`, `--force`, `--no-resume`.

## Index groups (one file, every consumer)

`index_manager.py` writes `index.ndx` plus `index_groups.json` after ions are
added, from real atom indices in `complex_solv_ions.gro`:

| Group | Contents |
| --- | --- |
| `Protein`, `Protein-H` | protein heavy atoms (with/without hydrogens) |
| `Backbone`, `Protein-CA` | N/CA/C/O and C-alpha atoms |
| `Ligand`, `Ligand-H` | ligand atoms, ligand heavy atoms |
| `Protein_Ligand` | complex without metals (trjconv centre, clustering) |
| `Metal`, `Protein_Ligand_Metal` | only when a coordinating metal is present |
| `Solvent`, `Ions` | water and counter ions (never part of a complex group) |

Sodium/chloride from `genion` are counter ions, not coordinating metals, so they
never enter `Metal`. Group sizes are optionally cross-checked against
`gmx make_ndx`; a mismatch fails loudly instead of skewing every analysis.

## Analysis definitions

* **Protein backbone RMSD** – fit `Backbone`, measure `Backbone`.
* **C-alpha RMSD** – fit `Backbone`, measure `Protein-CA`.
* **Ligand RMSD, protein-aligned** – fit `Backbone`, measure `Ligand`; the
  ligand is *not* independently fitted, so the value reports displacement in the
  protein frame.
* **Internal ligand RMSD** – fit `Ligand`, measure `Ligand`.
* **RMSF** – per-residue `Protein-CA`.
* **Clustering** – `gmx cluster` on `Protein_Ligand` (or
  `Protein_Ligand_Metal` when metals are present). For each cluster, the
  *central structure* (the frame with the smallest average RMSD to the other
  members) is extracted as **one combined PDB** containing protein + ligand
  (+ metal). Averaged or synthetic poses are never written.

All five columns are exported as CSV with mean/std/min/max, and plotted when
matplotlib is available.

## MM/GBSA

`mmgbsa.sh` resolves receptor and ligand groups **by name** from the shared index
(the old script hardcoded `-cg 1 13`, which silently changes meaning between
systems), configures frames/salt/GB model/decomposition, and checks that
`FINAL_RESULTS_MMGBSA.dat` exists and contains `DELTA TOTAL` before reporting
success. Intermediates are kept when the calculation fails.

Force fields are stated explicitly rather than silently mixed: the default
mapping for `amber99sb-ildn` + GAFF2 is
`leaprc.protein.ff99SBildn,leaprc.gaff2`. Metal-containing systems require
`--allow-metal`, because GB end-point estimates are sensitive to the treatment
of ions.

## Interaction profiling

`interaction_analysis.py` walks the production trajectory and reports, per
frame: hydrogen bonds (D–H···A distance and angle when hydrogens exist),
hydrophobic C–C contacts, salt bridges (protein charged side chains against
ligand partial charges from `ligand.itp`), aromatic/π-stacking contacts
(protein ring templates against rings detected in the ligand bond graph) and
metal coordination. Outputs:

```
07_Analysis/Interaction_Profiling/
├── interactions_summary.csv     # Interaction_Signature, Frames_Occurred, Percentage
├── <LIG>_md_interactions.csv    # same layout as the original notebook expects
├── interaction_pairs.csv        # distances, atom names, ring angles
├── interaction_occupancy.csv    # per residue and interaction type
├── frame_interactions.csv       # per-frame counts
├── interaction_report.{json,txt}
└── interaction_occupancy.png
```

Occupancies are descriptive geometric measurements, not binding free energies.
The original PLIP/PyMOL notebook (`interaction_check.ipynb`) is untouched and
its tables are compatible with this output.

## Cleanup policy

Cleanup runs only if production, post-processing, RMSD, clustering, MM/GBSA and
interaction results all validate **at file level** (an empty results directory is
a failure, not evidence). Then:

| Kept | Deleted |
| --- | --- |
| `md.tpr`, `md.xtc`, `md.cpt`, `md_fit.xtc`, `md.gro`, `final.gro`, `md.log` | `em_*`, `nvt.*`, `npt.*`, `ions.*` |
| `topol.top`, `ligand.itp/gro`, `posre_ligand.itp`, `index.ndx` | `complex_newbox.gro`, `complex_solv*.gro` |
| `01_Preprocessing/`, `02_Topology/`, `07_Analysis/` | `*.trr`, `*.edr`, `*.bak`, `*.tmp`, `*~` |
| representative complexes, MM/GBSA and interaction results | ACPYPE/Open Babel intermediates, `__pycache__` |
| `pipeline_state.json`, reports, manifests | stage logs other than the production log |

`final.gro` is the **production** structure (`md.gro`), never the preceding NPT
frame. Use `--dry-run` to preview the deletion list.

## Scientific boundaries

* Ligand bond orders come from a validated SDF/MOL2/CCD reference when supplied
  (`--ligand-reference`), otherwise from deposited `CONECT` records; the
  preprocessing report states which was used. Coordinates alone never determine
  bond orders.
* Metal parameters come from the force-field ion database; force-field-specific
  coordination restraints are system-specific and are not invented here. Supply
  them if your system needs them.
* MM/GBSA and interaction occupancies are only reported when the tool actually
  ran and its output files validate.
* MDP parameters are not modified by the orchestrator.

## Testing

```bash
python3 -m unittest discover -s tests -v
```

The suite needs no third-party packages for the core tests. It covers
classification and altloc resolution (including the regression that the ligand is
present in `processed_complex.pdb`, and that counter ions stay out of
`metals.pdb`/`processed_complex.pdb`), ligand ambiguity handling, index group
composition and metal boundaries, topology integration and idempotency,
state/restart logic, analysis wiring against a stub `gmx` (explicit selections,
clustering group, representative extraction) and cleanup validation, including
the empty-results case.

When MDAnalysis is importable (for example in a virtual environment), six more
tests run instead of being skipped:

```bash
python3 -m venv .venv
.venv/bin/pip install MDAnalysis matplotlib
.venv/bin/python -m unittest discover -s tests -v
```

Those tests cover the geometric interaction profiler on a real synthetic
`protein + ligand + zinc + water + sodium` trajectory (all five interaction
types, explicit CLI errors, stride/frame limits) and a full orchestrator run on
that complex with `tests/stub_tools.py` standing in for GROMACS, Open Babel,
ACPYPE and `gmx_MMPBSA`. The stubs derive every file - coordinates, `.gro`/
`.xtc`, topology, index, RMSD/RMSF tables, representatives and the MM/GBSA
results file - from the real input structure, so the wiring, restart and
validation paths are genuinely exercised. The interaction profile in that run is
computed by MDAnalysis, not stubbed.

**Not tested here:** no real GROMACS, Open Babel, ACPYPE or `gmx_MMPBSA` run is
performed, so the MD, MM/GBSA and clustering numbers from the stub test are
placeholder artifacts, not molecular results. A production run still needs to be
performed and reviewed on a machine with those tools installed.
