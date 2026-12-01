# Workflow audit and upgrade guide

## Existing workflow

The original setup script is sequential for one PDB: extract ligand HETATM/CONECT records, convert through Open Babel, parameterize with ACPYPE/GAFF2, build the amber99sb-ildn protein topology, merge protein and ligand coordinates, solvate, neutralize, perform steepest-descent and conjugate-gradient minimization, NVT and NPT equilibration, and production MD. RMSD/RMSF were run with fixed index groups.

## Known defects addressed

- fixed `complex_4LWT.pdb`, `UNL`, and `1 | 13` selections;
- no independent complex directories or status reporting;
- no alternate-location or metal/cofactor-aware preprocessing;
- no ligand connectivity/bond-order validation against SDF/MOL2/CCD;
- no restart checkpoint or stage verification;
- no production PBC treatment/fit validation;
- no clustering representative-PDB extraction;
- MM/GBSA uses fixed group masks and fixed frame values;
- interaction profiling uses prompts and hardcoded frame count;
- cleanup is absent and some original commands delete temporary files internally.

## Scientific boundaries

Metal parameters and coordination restraints are system-specific. The upgraded orchestrator does not invent metal parameters: it detects metals and requires compatible ligand/metal parameter files or explicit user restraints. Bond-order correction is only reliable with a ligand SDF/MOL2/CCD reference; PDB coordinates alone do not provide reliable bond orders. Existing MDP parameters are not modified by the orchestrator.
