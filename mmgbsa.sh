#!/bin/bash
set -euo pipefail
TPR_FILE="${1:-}"; XTC_FILE="${2:-}"; INDEX_FILE="${3:-}"; TOPOLOGY_FILE="${4:-}"
if [[ -z "$TPR_FILE" || -z "$XTC_FILE" || -z "$INDEX_FILE" || -z "$TOPOLOGY_FILE" ]]; then
  read -r -p "TPR: " TPR_FILE; read -r -p "XTC: " XTC_FILE; read -r -p "NDX: " INDEX_FILE; read -r -p "TOP: " TOPOLOGY_FILE
fi
mkdir -p final_results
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
if command -v gmx_MMPBSA >/dev/null 2>&1; then
  gmx_MMPBSA -O -i mmgbsa_per_res_gb.in -cs "$TPR_FILE" -ct "$XTC_FILE" -ci "$INDEX_FILE" -cg 1 13 -cp "$TOPOLOGY_FILE" -o final_results/FINAL_RESULTS_MMGBSA.dat -eo final_results/FINAL_RESULTS_MMGBSA.csv
else
  echo "gmx_MMPBSA not installed or not on PATH" >&2
  exit 127
fi
