#!/bin/bash
set -euo pipefail

# Backward-compatible wrapper. Positional arguments are optional.
# 1=TPR 2=XTC 3=NDX 4=TOP
TPR_FILE="${1:-}"
XTC_FILE="${2:-}"
INDEX_FILE="${3:-}"
TOPOLOGY_FILE="${4:-}"

if [[ -z "$TPR_FILE" || -z "$XTC_FILE" || -z "$INDEX_FILE" || -z "$TOPOLOGY_FILE" ]]; then
  read -r -p "Enter the path to the TPR file: " TPR_FILE
  read -r -p "Enter the path to the XTC file: " XTC_FILE
  read -r -p "Enter the path to the index file: " INDEX_FILE
  read -r -p "Enter the path to the topology file: " TOPOLOGY_FILE
fi

mkdir -p MMGBSA
cd MMGBSA
cat > mmgbsa_per_res_gb.in <<'EOF'
&general
 sys_name="Decomposition",
 startframe=0,
 endframe=999999,
 interval=10,
 forcefields="leaprc.protein.ff14SB"
/
&gb
 igb=5, saltcon=0.150,
/
&decomp
 idecomp=2, dec_verbose=3,
 print_res="within 4"
/
EOF

gmx_MMPBSA -O -i mmgbsa_per_res_gb.in \
  -cs "$TPR_FILE" -ct "$XTC_FILE" -ci "$INDEX_FILE" \
  -cg 1 13 -cp "$TOPOLOGY_FILE" \
  -o FINAL_RESULTS_MMGBSA.dat \
  -eo FINAL_RESULTS_MMGBSA.csv
