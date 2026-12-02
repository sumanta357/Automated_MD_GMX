# Workflow, validation and audit

This document describes what the pipeline executes, what each stage must prove
before it is considered done, and the scientific boundaries inherited from the
original scripts.

## 1. Original workflow (retained as the reference)

`MD_Setup_Protein-Ligand_SK_MOD.sh` and `bkp/` preserve the pre-upgrade
methodology: ligand extraction from `HETATM`/`CONECT`, Open Babel conversion,
ACPYPE/GAFF2 parameterisation, `pdb2gmx` with `amber99sb-ildn`, merging protein
and ligand coordinates, cubic solvation, neutralisation, steepest-descent and
conjugate-gradient minimisation, NVT at 300 K, NPT, production MD, then PBC
treatment and backbone/ligand RMSD/RMSF.

The shell file is kept unchanged so the methodology stays auditable. The
parameterised stage runner `md_execution.sh` reproduces those command sequences
with explicit arguments, and the Python modules never re-implement them.

## 2. Stage flow

| Stage | Runs | Must leave behind |
| --- | --- | --- |
| `preprocessing` | `preprocess_complex.py` | `01_Preprocessing/processed_complex.pdb` (protein + ligand + metals), `receptor.pdb`, `ligand.pdb` (CONECT remapped), `metals.pdb` (metals only), `counter_ions.pdb` (removed here, re-added by `genion`), `structure_report.json`, `ligand_atom_map.csv` |
| `topology` | `topology_manager.py` | `topol.top`, `complex.pdb`, `complex.gro`, `ligand.itp`, `ligand.gro`, `02_Topology/topology_report.json`, `topology_check.tpr` from grompp |
| `system_setup` | `md_execution.sh --stage system` + `index_manager.py` | `complex_solv_ions.gro`, `ions.tpr`, `index.ndx`, `index_groups.json` |
| `em` | `md_execution.sh --stage em` | `em_steep.gro`, `em.gro`, logs ending in a completed `mdrun` |
| `nvt` | `--stage nvt` | `nvt.tpr/gro/cpt/xtc` |
| `npt` | `--stage npt` | `npt.tpr/gro/cpt/xtc` |
| `production` | `--stage production` | `md.tpr`, `md.xtc`, `md.gro`, `md.cpt`, `final.gro` (identical to `md.gro`) |
| `postprocess` | `--stage postprocess` | `md_fit.xtc` (centred, `-pbc mol -ur compact`, fitted `rot+trans`) |
| `analysis_rmsd` | `analysis_pipeline.py --only rmsd` | RMSD/RMSF/ligand RMSD CSVs with statistics, plots |
| `analysis_clustering` | `analysis_pipeline.py --only clustering` | `Clustering/representatives/cluster_NN.pdb`, `representatives.json`, cluster ids/sizes |
| `mmgbsa` | `mmgbsa.sh` | `MMGBSA/FINAL_RESULTS_MMGBSA.dat` containing `DELTA TOTAL` |
| `interaction_profiling` | `interaction_analysis.py` | `Interaction_Profiling/interactions_summary.csv` and companions |
| `cleanup` | `cleanup_pipeline.py` | `cleanup_report.{json,csv}` |

## 3. Validation gates

Every gate is file-based; directory presence proves nothing.

1. **Preprocessing** – the ligand atom count in `processed_complex.pdb` must
   equal the count reported in `structure_report.json`; the ligand must appear in
   both the complex and `ligand.pdb`. Ambiguous or unmatched ligand selections
   fail with the candidate list.
2. **Topology** – ligand topology atom count equals the ligand coordinate count;
   summed ligand charge matches the requested charge when one is given; the
   `[ molecules ]` atom total equals the `complex.gro` atom total; `gmx grompp`
   with `-maxwarn 0` (default) must accept the system.
3. **Index** – every index is within `1..n_atoms`, groups are disjoint where they
   must be, the ligand heavy-atom count matches preprocessing, and (unless
   `--skip-gmx-verify`) `Protein`/`Protein-H` sizes agree with `gmx make_ndx`.
4. **Simulation stages** – required artifacts exist and are non-empty *and* the
   `mdrun` log shows a completed run without a fatal error. For production,
   `final.gro` must be byte-identical to the production `md.gro`.
5. **Analysis** – every CSV must contain at least one data row; representative
   structures are counted; the analysis manifest is written.
6. **MM/GBSA** – output file exists and contains `DELTA TOTAL`.
7. **Interactions** – summary/pair tables exist and are non-empty.
8. **Cleanup** – refuses unless all required stages are `completed` *and* all of
   the above checks pass.

## 4. Restart semantics

`pipeline_state.json` records stage status, timestamps, artifacts and errors.
On every run, a stage is skipped only if its status is `completed` **and** its
artifacts re-validate. Consequences:

* a failed MM/GBSA or interaction profile re-runs only that stage;
* a deleted intermediate (for example `npt.gro` after cleanup) makes the
  corresponding state entry stale, so re-running the pipeline would redo only
  the affected stage rather than trusting a stale flag;
* `--only <stages>` restricts the run, `--force <stage|all>` re-runs regardless,
  `--no-resume` ignores the state entirely.

## 5. Audit: original defects and their disposition

| Original defect | Disposition |
| --- | --- |
| Ligand atoms missing from `processed_complex.pdb` | fixed; regression test asserts ligand presence |
| Ligand chosen as shortest/lexicographically first residue | ambiguous selections now fail with the candidate list |
| All non-water heteroatoms treated as ligand | classification into protein, nucleic, water, metal, counter ion, cofactor, additive, ligand |
| Element inferred loosely from atom names | PDB element columns preferred; name-based inference only when empty, with residue context |
| Metals given chain `M` regardless of conflicts | original chain kept; no fabricated chain IDs |
| Hardcoded `complex_4LWT.pdb`, `UNL`, `1 | 13`, `Protein_LIG System` | all parameterised; groups generated from real atom indices |
| `make_ndx` fed only `q`, so no custom groups existed | `index_manager.py` writes named groups and documents them in JSON |
| `gmx rms`/`rmsf` without explicit selections | every call pipes an explicit selection from the shared index |
| C-alpha RMSD was a copy of backbone RMSD | separate `Backbone` fit + `Protein-CA` calculation |
| Ligand RMSD only fitted the ligand | two workflows: protein-aligned displacement and internal ligand RMSD |
| Clustering wrote no representative poses | central structure per cluster extracted as one combined PDB (protein + ligand + metal) |
| `final.gro` copied from NPT | production `md.gro` is retained as `final.gro`; validated byte-equal |
| `spc216.gro` used for any water model | solvent box derived from the water model; tip4p/5p require an explicit box |
| Automatic `--maxwarn 2` | default `-maxwarn 0`; suppression must be requested and is logged |
| Fixed `-cg 1 13` in MM/GBSA | group names resolved to numbers from the shared index |
| MM/GBSA force fields unrelated to the simulation | explicit `leaprc.protein.ff99SBildn,leaprc.gaff2` default, configurable |
| MM/GBSA reported success unconditionally | result file validated for `DELTA TOTAL`; intermediates kept on failure |
| Interaction profiling was a PyMOL import check that always exited | real per-frame geometric profiler with occupancy tables and plots |
| Cleanup trusted directory existence | file-level validation of every required result |
| No restart state | `pipeline_state.json` with artefact re-validation |
| No version capture | `Summary/reproducibility/dependency_versions.{json,txt}` |

## 6. Scientific boundaries

* **Bond orders** are never inferred from coordinates. Use
  `--ligand-reference ligand.sdf|mol2` for reliable chemistry; otherwise the
  deposited `CONECT` records are used and the report says so.
* **Metals** rely on force-field ion parameters. Coordination restraints and
  non-standard metal parameter sets are system-specific and must be supplied;
  the pipeline detects and reports metals rather than inventing parameters.
* **Cofactors and additives** are excluded from the simulated system but listed
  in the report, because silently dropping or silently keeping them both change
  the system. `--strict` refuses such structures instead.
* **MM/GBSA** end-point estimates are reported as computed by `gmx_MMPBSA`; they
  are not free energies of binding.
* **Interaction occupancies** are geometric descriptors of a classical
  trajectory, not experimental affinities.
* **MDP parameters** are used unchanged.

## 7. Verification status

The test suite (`python3 -m unittest discover -s tests`) covers preprocessing,
index generation, topology integration, state handling, analysis wiring against a
stub `gmx`, and cleanup validation. With MDAnalysis installed it additionally
profiles a real synthetic protein-ligand-zinc trajectory and runs the whole
orchestrator end to end on that complex, with `tests/stub_tools.py` standing in
for GROMACS, Open Babel, ACPYPE and `gmx_MMPBSA` (every artifact is derived
from the real input structure). No real GROMACS or `gmx_MMPBSA` run is performed,
so the MD, clustering and MM/GBSA numbers in that test are placeholder
artifacts, not molecular results; a production run must still be reviewed on a
machine with those tools installed.
