#!/bin/bash
#SBATCH --job-name=gmx_distance_arg
#SBATCH --output=gmx_distance_arg_%A_%a.out
#SBATCH --error=gmx_distance_arg_%A_%a.err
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
# Computes two residue-residue distances (CA-CA by default):
#   d1: R136 -- R221
#   d2: R273 -- R257
#
# Usage:
#   sbatch run_distances_arg.sh
#     -> submits a 3-task array; task 1/2/3 handle prod_1/prod_2/prod_3
#        in parallel as separate SLURM jobs.
#   sbatch run_distances_arg.sh prod_2
#     -> bypasses the array and just runs prod_2 directly.
#
# NOTE: uses CA atoms (backbone alpha-carbon) as the residue-proximity
# metric. If you want the guanidinium side chain instead (e.g. for a
# salt-bridge / side-chain contact analysis), change "a CA" to "a CZ"
# below for the relevant residues.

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

ANALYSIS_DIR="$PROD/analysis"
mkdir -p "$ANALYSIS_DIR"
TPR=$(ls "$PROD"/*.tpr 2>/dev/null | head -1)
XTC=$(ls "$PROD"/*.xtc 2>/dev/null | head -1)
if [ -z "$TPR" ] || [ -z "$XTC" ]; then
    echo "ERROR: Missing .tpr or .xtc in $PROD"
    exit 1
fi
NDX="$ANALYSIS_DIR/distance_pairs_arg.ndx"
echo "=============================="
echo "PROD: $PROD"
echo "TPR:  $TPR"
echo "XTC:  $XTC"
echo "=============================="

# ── Determine base group index dynamically ─────────────────────────────
# (Hardcoding group numbers breaks across systems with different default
# group counts -- see earlier fix for the His/PAPS/GlcA script. Same
# approach applied here.)
echo "→ determining base group index..."
BASE_IDX=$(echo "q" | gmx make_ndx -f "$TPR" -o "$ANALYSIS_DIR/.base_check_arg.ndx" 2>&1 \
    | grep -E "^ *[0-9]+ " | tail -1 | awk '{print $1}')
rm -f "$ANALYSIS_DIR/.base_check_arg.ndx"
if [ -z "$BASE_IDX" ]; then
    echo "ERROR: could not determine base group index for $PROD -- aborting"
    exit 1
fi
IDX1=$((BASE_IDX + 1))
IDX2=$((BASE_IDX + 2))
IDX3=$((BASE_IDX + 3))
IDX4=$((BASE_IDX + 4))
echo "→ base index: $BASE_IDX (new groups will be $IDX1, $IDX2, $IDX3, $IDX4)"

# ── Make index file (always rebuilt, no skip-if-exists check) ─────────────
echo "→ creating index file..."
gmx make_ndx -f "$TPR" -o "$NDX" 2>> "$ANALYSIS_DIR/make_ndx_arg.log" << NDXEOF
a CA & r 136
name $IDX1 R136_CA
a CA & r 221
name $IDX2 R221_CA
a CA & r 273
name $IDX3 R273_CA
a CA & r 257
name $IDX4 R257_CA
q
NDXEOF

# Verify the groups actually exist before trusting them
for g in R136_CA R221_CA R273_CA R257_CA; do
    if ! grep -q "\[ $g \]" "$NDX"; then
        echo "ERROR: group $g was not created correctly in $NDX -- aborting $PROD"
        exit 1
    fi
done
echo "✓ $NDX"

# ── d1/d2 are independent -> run concurrently ──────────────────────────
run_d1() {
    OUT_D1="$ANALYSIS_DIR/distance_d1_R136_CA__R221_CA.xvg"
    echo "→ d1: R136(CA) — R221(CA)"
    gmx distance \
        -f "$XTC" \
        -n "$NDX" \
        -select 'cog of group "R136_CA" plus cog of group "R221_CA"' \
        -oall "$OUT_D1" \
        -tu ns \
        -dt 1 \
        2>> "$ANALYSIS_DIR/distance_d1_arg.log"
    if [ $? -eq 0 ] && [ -f "$OUT_D1" ]; then
        echo "✓ $OUT_D1"
    else
        echo "✗ d1 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d1_arg.log"
    fi
}

run_d2() {
    OUT_D2="$ANALYSIS_DIR/distance_d2_R273_CA__R257_CA.xvg"
    echo "→ d2: R273(CA) — R257(CA)"
    gmx distance \
        -f "$XTC" \
        -n "$NDX" \
        -select 'cog of group "R273_CA" plus cog of group "R257_CA"' \
        -oall "$OUT_D2" \
        -tu ns \
        -dt 1 \
        2>> "$ANALYSIS_DIR/distance_d2_arg.log"
    if [ $? -eq 0 ] && [ -f "$OUT_D2" ]; then
        echo "✓ $OUT_D2"
    else
        echo "✗ d2 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d2_arg.log"
    fi
}

run_d1 &
run_d2 &
wait

echo "Done: $PROD"
