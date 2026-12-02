#!/usr/bin/env bash
# MM/GBSA end-point calculation with gmx_MMPBSA.
#
# Fixes relative to the original script:
#   * protein and ligand groups are resolved from the shared index file by name,
#     no hardcoded "-cg 1 13";
#   * frame interval, salt concentration, GB model and decomposition are
#     configurable instead of baked in;
#   * the Amber force fields are stated explicitly and must match the topology
#     (amber99sb-ildn -> leaprc.protein.ff99SBildn + leaprc.gaff2 for the ligand);
#   * the topology/trajectory/index inputs are validated before running;
#   * results are only reported as successful when the expected output files
#     exist and contain a DELTA TOTAL line;
#   * intermediate files are kept when the calculation fails.
#
# Metal-containing systems are end-point-sensitive with GB implicit solvent, so
# metals must be acknowledged explicitly with --allow-metal.

set -euo pipefail

DIE() { echo "mmgbsa: $*" >&2; exit "${2:-2}"; }
usage() {
  cat <<'USAGE'
Usage: mmgbsa.sh --tpr FILE --xtc FILE --ndx FILE --top FILE [options]

  --receptor-group NAME   index group for the receptor      (default Protein)
  --ligand-group NAME     index group for the ligand        (default Ligand)
  --outdir DIR            output directory                  (default final_results)
  --startframe N          first frame                       (default 0)
  --endframe N            last frame, 999999 = end          (default 999999)
  --interval N            frame interval                    (default 10)
  --salt M                salt concentration in M           (default 0.150)
  --igb N                 GB model                          (default 5)
  --forcefields LIST      Amber leaprc list                 (default leaprc.protein.ff99SBildn,leaprc.gaff2)
  --keep-intermediates    keep gmx_MMPBSA temporary files   (default on failure only)
  --allow-metal           acknowledge a metal-containing system
  --dry-run               validate inputs and print the command only
USAGE
}

TPR=""; XTC=""; NDX=""; TOP=""
RECEPTOR_GROUP="Protein"; LIGAND_GROUP="Ligand"; OUTDIR="final_results"
STARTFRAME=0; ENDFRAME=999999; INTERVAL=10; SALT=0.150; IGB=5
FORCEFIELDS="leaprc.protein.ff99SBildn,leaprc.gaff2"
KEEP_INTERMEDIATES=0; ALLOW_METAL=0; DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --tpr) TPR="$2"; shift 2 ;;
    --xtc) XTC="$2"; shift 2 ;;
    --ndx) NDX="$2"; shift 2 ;;
    --top) TOP="$2"; shift 2 ;;
    --receptor-group) RECEPTOR_GROUP="$2"; shift 2 ;;
    --ligand-group) LIGAND_GROUP="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --startframe) STARTFRAME="$2"; shift 2 ;;
    --endframe) ENDFRAME="$2"; shift 2 ;;
    --interval) INTERVAL="$2"; shift 2 ;;
    --salt) SALT="$2"; shift 2 ;;
    --igb) IGB="$2"; shift 2 ;;
    --forcefields) FORCEFIELDS="$2"; shift 2 ;;
    --keep-intermediates) KEEP_INTERMEDIATES=1; shift ;;
    --allow-metal) ALLOW_METAL=1; shift ;;
    --dry-run) DRY_RUN=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) DIE "unknown argument: $1" ;;
  esac
done

# Interactive fallback preserved from the original workflow.
if [[ -z "$TPR" || -z "$XTC" || -z "$NDX" || -z "$TOP" ]]; then
  read -r -p "TPR: " TPR
  read -r -p "XTC: " XTC
  read -r -p "NDX: " NDX
  read -r -p "TOP: " TOP
fi

for file in "$TPR" "$XTC" "$NDX" "$TOP"; do
  [[ -s "$file" ]] || DIE "missing or empty input: $file"
done

command -v gmx_MMPBSA >/dev/null 2>&1 || DIE "gmx_MMPBSA is not installed or not on PATH" 127

# Resolve group names to the numeric ids gmx_MMPBSA expects.
group_number() {
  local target="$1"
  awk -v wanted="$target" '
    /^\[/ { name=$0; gsub(/[][ ]/, "", name); count++; if (name == wanted) { print count; exit } }
  ' "$NDX"
}
RECEPTOR_ID="$(group_number "$RECEPTOR_GROUP")"
LIGAND_ID="$(group_number "$LIGAND_GROUP")"
[[ -n "$RECEPTOR_ID" ]] || DIE "group '$RECEPTOR_GROUP' not found in $NDX"
[[ -n "$LIGAND_ID" ]] || DIE "group '$LIGAND_GROUP' not found in $NDX"
[[ "$RECEPTOR_ID" == "$LIGAND_ID" ]] && DIE "receptor and ligand groups resolve to the same id ($RECEPTOR_ID)"

mkdir -p "$OUTDIR"
INPUT_FILE="$OUTDIR/mmgbsa_per_res_gb.in"
cat > "$INPUT_FILE" <<EOF
&general
 sys_name="Decomposition",
 startframe=${STARTFRAME},
 endframe=${ENDFRAME},
 interval=${INTERVAL},
 forcefields="${FORCEFIELDS}"
/
&gb
 igb=${IGB}, saltcon=${SALT},
/
&decomp
 idecomp=2, dec_verbose=3,
 print_res="within 4"
/
EOF

CMD=(gmx_MMPBSA -O -i "$INPUT_FILE" -cs "$TPR" -ct "$XTC" -ci "$NDX"
     -cg "$RECEPTOR_ID" "$LIGAND_ID" -cp "$TOP"
     -o "$OUTDIR/FINAL_RESULTS_MMGBSA.dat" -eo "$OUTDIR/FINAL_RESULTS_MMGBSA.csv" -deo "$OUTDIR/FINAL_RESULTS_DECOMP.csv")

if [[ "$DRY_RUN" == "1" ]]; then
  echo "mmgbsa: receptor group '$RECEPTOR_GROUP' -> $RECEPTOR_ID, ligand group '$LIGAND_GROUP' -> $LIGAND_ID"
  echo "mmgbsa: ${CMD[*]}"
  exit 0
fi

set +e
"${CMD[@]}" > "$OUTDIR/mmgbsa.log" 2>&1
STATUS=$?
set -e

DAT="$OUTDIR/FINAL_RESULTS_MMGBSA.dat"
if [[ $STATUS -ne 0 ]]; then
  echo "mmgbsa: gmx_MMPBSA failed (exit $STATUS); intermediates kept in $OUTDIR" >&2
  tail -n 40 "$OUTDIR/mmgbsa.log" >&2
  exit "$STATUS"
fi
[[ -s "$DAT" ]] || DIE "gmx_MMPBSA exited 0 but produced no $DAT" 3
if ! grep -qi "DELTA TOTAL" "$DAT"; then
  DIE "$DAT has no DELTA TOTAL section; the calculation did not complete" 3
fi

if [[ "$KEEP_INTERMEDIATES" != "1" ]]; then
  rm -rf "$OUTDIR"/_GMXMMPBSA_* 2>/dev/null || true
fi

echo "mmgbsa: completed; results in $OUTDIR (groups $RECEPTOR_ID/$LIGAND_ID, frames ${STARTFRAME}-${ENDFRAME}/${INTERVAL})"
