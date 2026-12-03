#!/bin/bash
#SBATCH --job-name=analyze_prods
#SBATCH --output=analyze_prods_%A_%a.out
#SBATCH --error=analyze_prods_%A_%a.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --export=ALL
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --array=1-3
#
# Usage:
#   sbatch analyze_prods.sh
#     -> submits a 3-task array; task 1/2/3 handle prod_1/prod_2/prod_3
#        in parallel as separate SLURM jobs.
#   sbatch analyze_prods.sh prod_2
#     -> bypasses the array and just runs prod_2 directly.

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }

PRODS=(prod_1 prod_2 prod_3)

if [ -n "$1" ]; then
    PROD="$1"
else
    PROD="${PRODS[$((SLURM_ARRAY_TASK_ID - 1))]}"
fi

echo "========================================"
echo "GROMACS Analysis for $PROD"
echo "Started at: $(date)"
echo "========================================"

if [ ! -d "$PROD" ]; then
    echo "ERROR: $PROD directory not found -- aborting"
    exit 1
fi

TPR="$PROD/md_0_1.tpr"
XTC="$PROD/md_0_1.xtc"
ANALYSIS_DIR="$PROD/analysis"

if [ ! -f "$TPR" ] || [ ! -f "$XTC" ]; then
    echo "ERROR: md_0_1.tpr or md_0_1.xtc not found in $PROD -- aborting"
    exit 1
fi

mkdir -p "$ANALYSIS_DIR"

# ── Match .tpr atom count to the .xtc (trajectory is "non-Water" only) ────
# gmx gyrate/sasa need a .tpr whose atom count matches the .xtc exactly, or
# they fail with "Molecule in topology has atom numbers below and above
# natoms". Group 20 "non-Water" (6141 atoms) is what the trajectory was
# stripped to, so we regenerate a matching .tpr once per prod and use that
# for every analysis below instead of the original full-system .tpr.
MATCHED_TPR="$ANALYSIS_DIR/md_0_1_matched.tpr"
if [ ! -f "$MATCHED_TPR" ]; then
    echo "-> generating atom-matched .tpr (non-Water, 6141 atoms)..."
    echo "non-Water" | gmx convert-tpr -s "$TPR" -o "$MATCHED_TPR" \
        2>> "$ANALYSIS_DIR/convert_tpr.log"
    if [ $? -ne 0 ] || [ ! -f "$MATCHED_TPR" ]; then
        echo "ERROR: convert-tpr failed for $PROD -- see $ANALYSIS_DIR/convert_tpr.log -- aborting"
        exit 1
    fi
fi
TPR="$MATCHED_TPR"
echo "-> using matched .tpr: $TPR"

# All five analyses below only read $TPR/$XTC and write to distinct
# output files, so they're independent of each other -- run them
# concurrently in the background instead of one after another. Each
# checks its own exit code and reports success/failure explicitly
# rather than assuming success.

run_rmsd_backbone() {
    echo "-> RMSD (backbone)..."
    echo -e "Backbone\nBackbone" | gmx rms -s "$TPR" -f "$XTC" -o "$ANALYSIS_DIR/rmsd_backbone.xvg" -tu ns \
        2>> "$ANALYSIS_DIR/rmsd_backbone.log"
    if [ $? -eq 0 ] && [ -f "$ANALYSIS_DIR/rmsd_backbone.xvg" ]; then
        echo "✓ rmsd_backbone.xvg"
    else
        echo "✗ RMSD (backbone) FAILED for $PROD -- see $ANALYSIS_DIR/rmsd_backbone.log"
    fi
}

run_rmsd_calpha() {
    echo "-> RMSD (C-alpha)..."
    echo -e "C-alpha\nC-alpha" | gmx rms -s "$TPR" -f "$XTC" -o "$ANALYSIS_DIR/rmsd_calpha.xvg" -tu ns \
        2>> "$ANALYSIS_DIR/rmsd_calpha.log"
    if [ $? -eq 0 ] && [ -f "$ANALYSIS_DIR/rmsd_calpha.xvg" ]; then
        echo "✓ rmsd_calpha.xvg"
    else
        echo "✗ RMSD (C-alpha) FAILED for $PROD -- see $ANALYSIS_DIR/rmsd_calpha.log"
    fi
}

run_rmsf() {
    echo "-> RMSF (C-alpha)..."
    echo "C-alpha" | gmx rmsf -s "$TPR" -f "$XTC" -o "$ANALYSIS_DIR/rmsf_calpha.xvg" -res \
        2>> "$ANALYSIS_DIR/rmsf_calpha.log"
    if [ $? -eq 0 ] && [ -f "$ANALYSIS_DIR/rmsf_calpha.xvg" ]; then
        echo "✓ rmsf_calpha.xvg"
    else
        echo "✗ RMSF FAILED for $PROD -- see $ANALYSIS_DIR/rmsf_calpha.log"
    fi
}

run_gyrate() {
    echo "-> Radius of gyration..."
    echo "Protein" | gmx gyrate -s "$TPR" -f "$XTC" -o "$ANALYSIS_DIR/gyrate.xvg" -tu ns \
        2>> "$ANALYSIS_DIR/gyrate.log"
    if [ $? -eq 0 ] && [ -f "$ANALYSIS_DIR/gyrate.xvg" ]; then
        echo "✓ gyrate.xvg"
    else
        echo "✗ Gyrate FAILED for $PROD -- see $ANALYSIS_DIR/gyrate.log"
    fi
}

run_sasa() {
    echo "-> SASA..."
    echo "Protein" | gmx sasa -s "$TPR" -f "$XTC" -o "$ANALYSIS_DIR/sasa.xvg" -tu ns \
        2>> "$ANALYSIS_DIR/sasa.log"
    if [ $? -eq 0 ] && [ -f "$ANALYSIS_DIR/sasa.xvg" ]; then
        echo "✓ sasa.xvg"
    else
        echo "✗ SASA FAILED for $PROD -- see $ANALYSIS_DIR/sasa.log"
    fi
}

run_rmsd_backbone &
run_rmsd_calpha &
run_rmsf &
run_gyrate &
run_sasa &
wait

echo ""
echo "========================================"
echo "Analysis complete for $PROD"
echo "Finished at: $(date)"
echo "Results (and per-tool .log files) in $ANALYSIS_DIR/"
echo "========================================"
