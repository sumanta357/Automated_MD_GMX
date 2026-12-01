#!/bin/bash
# Original MM/GBSA script preserved for audit/reference.
source ~/anaconda3/etc/profile.d/conda.sh
conda activate gmx_MMPBSA
source /home/apps/gromacs-2023-3/bin/GMXRC
read -p "Enter the path to the TPR file: " TPR_FILE
read -p "Enter the path to the XTC file: " XTC_FILE
read -p "Enter the path to the index file: " INDEX_FILE
read -p "Enter the path to the topology file: " TOPOLOGY_FILE
mkdir -p MMGBSA
cd MMGBSA || exit
INPUT_FILE="mmgbsa_per_res_gb.in"
cat <<EOF > "$INPUT_FILE"
&general
sys_name="Decomposition",
startframe=3000,
endframe=10000,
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
gmx_MMPBSA -O -i "$INPUT_FILE" -cs "$TPR_FILE" -ct "$XTC_FILE" -ci "$INDEX_FILE" -cg 1 13 -cp "$TOPOLOGY_FILE" -o FINAL_RESULTS_MMGBSA.dat -eo FINAL_RESULTS_MMGBSA.csv
