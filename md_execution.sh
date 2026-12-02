#!/usr/bin/env bash
# Parameterised GROMACS execution stages.
#
# This is the stage-selectable form of MD_Setup_Protein-Ligand_SK_MOD.sh, which
# remains in the repository unchanged as the methodology reference. The command
# sequences (editconf/solvate/genion, steepest-descent + conjugate-gradient
# minimisation, NVT 300 K, NPT, production MD, PBC treatment and fit) are the
# same; only the hardcoded paths, filenames, index masks and group selections
# have become explicit arguments.
#
# Stages: system | em | nvt | npt | production | postprocess
# Every stage validates its inputs first and its outputs afterwards, so the
# orchestrator can rely on artifact presence instead of a zero exit code alone.

set -euo pipefail

die() { echo "md_execution: $*" >&2; exit 2; }
need_file() { [[ -s "$1" ]] || die "missing or empty required file: $1"; }

STAGE=""
WORK=""
GMX="${GMX:-gmx}"
MDP=""
NT="${NT:-8}"
NTMPI=""
GPU=""
BOX="1.0"
BOXTYPE="cubic"
SOLVENT_BOX="spc216.gro"
MAXWARN="0"
SOLVENT_GROUP="SOL"
CENTER_GROUP="System"
OUTPUT_GROUP="System"
INDEX="index.ndx"
TOPOL="topol.top"
COMPLEX="complex.pdb"
PNAME="NA"
NNAME="CL"
MDRUN_EXTRA=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --stage) STAGE="$2"; shift 2 ;;
    --work-dir) WORK="$2"; shift 2 ;;
    --gmx) GMX="$2"; shift 2 ;;
    --mdp) MDP="$2"; shift 2 ;;
    --nt) NT="$2"; shift 2 ;;
    --ntmpi) NTMPI="$2"; shift 2 ;;
    --gpu-id) GPU="$2"; shift 2 ;;
    --box-size) BOX="$2"; shift 2 ;;
    --box-type) BOXTYPE="$2"; shift 2 ;;
    --solvent-box) SOLVENT_BOX="$2"; shift 2 ;;
    --maxwarn) MAXWARN="$2"; shift 2 ;;
    --solvent-group) SOLVENT_GROUP="$2"; shift 2 ;;
    --center-group) CENTER_GROUP="$2"; shift 2 ;;
    --output-group) OUTPUT_GROUP="$2"; shift 2 ;;
    --index) INDEX="$2"; shift 2 ;;
    --topology) TOPOL="$2"; shift 2 ;;
    --complex) COMPLEX="$2"; shift 2 ;;
    --positive-ion) PNAME="$2"; shift 2 ;;
    --negative-ion) NNAME="$2"; shift 2 ;;
    --mdrun-extra) MDRUN_EXTRA="$2"; shift 2 ;;
    *) die "unknown argument: $1" ;;
  esac
done

[[ -n "$STAGE" ]] || die "--stage is required"
[[ -n "$WORK" ]] || die "--work-dir is required"
[[ -n "$MDP" ]] || die "--mdp (MDP directory) is required"
[[ -d "$MDP" ]] || die "MDP directory not found: $MDP"
cd "$WORK" || die "cannot enter work directory: $WORK"

# ``command`` bypasses this shell function, so ``--gmx gmx`` resolves the
# executable on PATH instead of calling the function recursively.
gmx() { command "$GMX" "$@"; }

MDRUN_ARGS=(-nt "$NT")
[[ -n "$NTMPI" ]] && MDRUN_ARGS+=(-ntmpi "$NTMPI")
[[ -n "$GPU" ]] && MDRUN_ARGS+=(-gpu_id "$GPU")
# shellcheck disable=SC2206
[[ -n "$MDRUN_EXTRA" ]] && MDRUN_ARGS+=($MDRUN_EXTRA)

case "$STAGE" in
  system)
    need_file "$COMPLEX"
    need_file "$TOPOL"
    gmx editconf -f "$COMPLEX" -o complex_newbox.gro -d "$BOX" -bt "$BOXTYPE" -c
    gmx solvate -cp complex_newbox.gro -cs "$SOLVENT_BOX" -o complex_solv.gro -p "$TOPOL"
    gmx grompp -f "$MDP/ions.mdp" -c complex_solv.gro -p "$TOPOL" -o ions.tpr -maxwarn "$MAXWARN"
    echo "$SOLVENT_GROUP" | gmx genion -s ions.tpr -o complex_solv_ions.gro -p "$TOPOL" \
      -pname "$PNAME" -nname "$NNAME" -neutral
    need_file complex_solv_ions.gro
    ;;

  em)
    need_file complex_solv_ions.gro
    need_file "$TOPOL"
    gmx grompp -f "$MDP/em_steep.mdp" -c complex_solv_ions.gro -p "$TOPOL" -o em_steep.tpr -maxwarn "$MAXWARN"
    gmx mdrun -v -deffnm em_steep "${MDRUN_ARGS[@]}"
    gmx grompp -f "$MDP/em_cg.mdp" -c em_steep.gro -p "$TOPOL" -o em.tpr -maxwarn "$MAXWARN"
    gmx mdrun -v -deffnm em "${MDRUN_ARGS[@]}"
    need_file em.gro
    ;;

  nvt)
    need_file em.gro
    need_file "$INDEX"
    gmx grompp -f "$MDP/nvt_300.mdp" -c em.gro -r em.gro -n "$INDEX" -p "$TOPOL" -o nvt.tpr -maxwarn "$MAXWARN"
    gmx mdrun -v -deffnm nvt "${MDRUN_ARGS[@]}"
    need_file nvt.gro
    need_file nvt.cpt
    ;;

  npt)
    need_file nvt.gro
    need_file nvt.cpt
    need_file "$INDEX"
    gmx grompp -f "$MDP/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -n "$INDEX" -p "$TOPOL" -o npt.tpr -maxwarn "$MAXWARN"
    gmx mdrun -v -deffnm npt "${MDRUN_ARGS[@]}"
    need_file npt.gro
    need_file npt.cpt
    ;;

  production)
    need_file npt.gro
    need_file npt.cpt
    need_file "$INDEX"
    gmx grompp -f "$MDP/md.mdp" -c npt.gro -t npt.cpt -n "$INDEX" -p "$TOPOL" -o md.tpr -maxwarn "$MAXWARN"
    gmx mdrun -v -deffnm md "${MDRUN_ARGS[@]}"
    need_file md.tpr
    need_file md.xtc
    need_file md.gro
    # The production structure is the MD output, never the preceding NPT frame.
    cp -f md.gro final.gro
    ;;

  postprocess)
    need_file md.tpr
    need_file md.xtc
    need_file "$INDEX"
    printf '%s\n%s\n' "$CENTER_GROUP" "$OUTPUT_GROUP" | \
      gmx trjconv -s md.tpr -f md.xtc -center -pbc mol -ur compact -o md_noPBC.xtc -n "$INDEX"
    printf '%s\n%s\n' "$CENTER_GROUP" "$OUTPUT_GROUP" | \
      gmx trjconv -s md.tpr -f md_noPBC.xtc -fit rot+trans -o md_fit.xtc -n "$INDEX"
    rm -f md_noPBC.xtc
    need_file md_fit.xtc
    ;;

  *)
    die "unknown stage: $STAGE"
    ;;
esac

echo "md_execution: stage '$STAGE' finished successfully in $WORK"
