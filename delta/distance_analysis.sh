#!/bin/bash
#SBATCH --job-name=gmx_distance
#SBATCH --output=gmx_distance_%A_%a.out
#SBATCH --error=gmx_distance_%A_%a.err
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
#   sbatch run_distances.sh
#     -> submits a 3-task array; task 1/2/3 handle prod_1/prod_2/prod_3
#        in parallel as separate SLURM jobs.
#   sbatch run_distances.sh prod_2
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

ANALYSIS_DIR="$PROD/analysis"
mkdir -p "$ANALYSIS_DIR"
TPR=$(ls "$PROD"/*.tpr 2>/dev/null | head -1)
XTC=$(ls "$PROD"/*.xtc 2>/dev/null | head -1)
if [ -z "$TPR" ] || [ -z "$XTC" ]; then
    echo "ERROR: Missing .tpr or .xtc in $PROD"
    exit 1
fi
NDX="$ANALYSIS_DIR/distance_pairs.ndx"
echo "=============================="
echo "PROD: $PROD"
echo "TPR:  $TPR"
echo "XTC:  $XTC"
echo "=============================="

# ── Make index file (always rebuilt, no skip-if-exists check) ─────────────
# WT + CSA (chondroitin sulfate, glucuronic acid chemistry): the two
# closest GlcA residues to the catalytic site are BGLCA4 and BGLCA6.
#
# d1 = His181(NE2) -- PAPS(S)          : general-base positioning
# d2 = His181(NE2) -- BGLCA4(O2)       : general-base positioning
# d3 = His181(NE2) -- BGLCA6(O2)       : general-base positioning
# d4 = PAPS(S)     -- BGLCA4(O2) [NEW] : reactive/bond-forming distance
# d5 = PAPS(S)     -- BGLCA6(O2) [NEW] : reactive/bond-forming distance
#
# d4/d5 are the actual nucleophile(sugar-O)-to-sulfur distances -- the
# literal SN2-like bond-forming coordinate, as opposed to d1/d2/d3 which
# only track whether His is positioned to deprotonate the sugar oxygen.
# Both BGLCA4 and BGLCA6 are included since it isn't yet confirmed which
# residue is the true sulfation acceptor position for this substrate --
# once you know, you can drop whichever isn't relevant.
#
# IMPORTANT: group indices for "name N ..." are NOT hardcoded. Different
# .tpr files (e.g. WT vs M9) can have a different number of pre-existing
# default groups, which shifts where newly-created groups land. Hardcoding
# 23/24/25 silently renamed the wrong group on some systems, leaving no
# group actually named HSD181_NE2/BGLCA4_O2/BGLCA6_O2/UNK409_S (the "Cannot
# match group" error). Instead, we query the real starting index first.
echo "→ determining base group index..."
BASE_IDX=$(echo "q" | gmx make_ndx -f "$TPR" -o "$ANALYSIS_DIR/.base_check.ndx" 2>&1 \
    | grep -E "^ *[0-9]+ " | tail -1 | awk '{print $1}')
rm -f "$ANALYSIS_DIR/.base_check.ndx"
if [ -z "$BASE_IDX" ]; then
    echo "ERROR: could not determine base group index for $PROD -- aborting"
    exit 1
fi
IDX1=$((BASE_IDX + 1))
IDX2=$((BASE_IDX + 2))
IDX3=$((BASE_IDX + 3))
IDX4=$((BASE_IDX + 4))
echo "→ base index: $BASE_IDX (new groups will be $IDX1, $IDX2, $IDX3, $IDX4)"

echo "→ creating index file..."
gmx make_ndx -f "$TPR" -o "$NDX" 2>> "$ANALYSIS_DIR/make_ndx.log" << NDXEOF
a O2 & r 4 & r BGLCA
name $IDX1 BGLCA4_O2
a S & r 409 & r UNK
name $IDX2 UNK409_S
a NE2 & r 181 & r HSD
name $IDX3 HSD181_NE2
a O2 & r 6 & r BGLCA
name $IDX4 BGLCA6_O2
q
NDXEOF

# Verify the groups actually exist in the resulting .ndx before trusting it
for g in BGLCA4_O2 UNK409_S HSD181_NE2 BGLCA6_O2; do
    if ! grep -q "\[ $g \]" "$NDX"; then
        echo "ERROR: group $g was not created correctly in $NDX -- aborting $PROD"
        exit 1
    fi
done
echo "✓ $NDX"

# ── d1-d5 are independent -> run concurrently ──────────────────────────
run_d1() {
    OUT_D1="$ANALYSIS_DIR/distance_d1_HSD181_NE2__UNK409_S.xvg"
    if [ -f "$OUT_D1" ]; then
        echo "→ d1: skipping (exists)"
    else
        echo "→ d1: HSD\`181/NE2 — UNK\`409/S (His — PAPS)"
        gmx distance \
            -f "$XTC" \
            -n "$NDX" \
            -select 'cog of group "HSD181_NE2" plus cog of group "UNK409_S"' \
            -oall "$OUT_D1" \
            -tu ns \
            -dt 1 \
            2>> "$ANALYSIS_DIR/distance_d1.log"
        if [ $? -eq 0 ] && [ -f "$OUT_D1" ]; then
            echo "✓ $OUT_D1"
        else
            echo "✗ d1 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d1.log"
        fi
    fi
}

run_d2() {
    OUT_D2="$ANALYSIS_DIR/distance_d2_HSD181_NE2__BGLCA4_O2.xvg"
    if [ -f "$OUT_D2" ]; then
        echo "→ d2: skipping (exists)"
    else
        echo "→ d2: HSD\`181/NE2 — BGLCA\`4/O2 (His — GlcA res 4)"
        gmx distance \
            -f "$XTC" \
            -n "$NDX" \
            -select 'cog of group "HSD181_NE2" plus cog of group "BGLCA4_O2"' \
            -oall "$OUT_D2" \
            -tu ns \
            -dt 1 \
            2>> "$ANALYSIS_DIR/distance_d2.log"
        if [ $? -eq 0 ] && [ -f "$OUT_D2" ]; then
            echo "✓ $OUT_D2"
        else
            echo "✗ d2 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d2.log"
        fi
    fi
}

run_d3() {
    OUT_D3="$ANALYSIS_DIR/distance_d3_HSD181_NE2__BGLCA6_O2.xvg"
    if [ -f "$OUT_D3" ]; then
        echo "→ d3: skipping (exists)"
    else
        echo "→ d3: HSD\`181/NE2 — BGLCA\`6/O2 (His — GlcA res 6)"
        gmx distance \
            -f "$XTC" \
            -n "$NDX" \
            -select 'cog of group "HSD181_NE2" plus cog of group "BGLCA6_O2"' \
            -oall "$OUT_D3" \
            -tu ns \
            -dt 1 \
            2>> "$ANALYSIS_DIR/distance_d3.log"
        if [ $? -eq 0 ] && [ -f "$OUT_D3" ]; then
            echo "✓ $OUT_D3"
        else
            echo "✗ d3 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d3.log"
        fi
    fi
}

run_d4() {
    OUT_D4="$ANALYSIS_DIR/distance_d4_UNK409_S__BGLCA4_O2.xvg"
    if [ -f "$OUT_D4" ]; then
        echo "→ d4: skipping (exists)"
    else
        echo "→ d4: UNK\`409/S — BGLCA\`4/O2 (PAPS — GlcA res 4, reactive distance)"
        gmx distance \
            -f "$XTC" \
            -n "$NDX" \
            -select 'cog of group "UNK409_S" plus cog of group "BGLCA4_O2"' \
            -oall "$OUT_D4" \
            -tu ns \
            -dt 1 \
            2>> "$ANALYSIS_DIR/distance_d4.log"
        if [ $? -eq 0 ] && [ -f "$OUT_D4" ]; then
            echo "✓ $OUT_D4"
        else
            echo "✗ d4 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d4.log"
        fi
    fi
}

run_d5() {
    OUT_D5="$ANALYSIS_DIR/distance_d5_UNK409_S__BGLCA6_O2.xvg"
    if [ -f "$OUT_D5" ]; then
        echo "→ d5: skipping (exists)"
    else
        echo "→ d5: UNK\`409/S — BGLCA\`6/O2 (PAPS — GlcA res 6, reactive distance)"
        gmx distance \
            -f "$XTC" \
            -n "$NDX" \
            -select 'cog of group "UNK409_S" plus cog of group "BGLCA6_O2"' \
            -oall "$OUT_D5" \
            -tu ns \
            -dt 1 \
            2>> "$ANALYSIS_DIR/distance_d5.log"
        if [ $? -eq 0 ] && [ -f "$OUT_D5" ]; then
            echo "✓ $OUT_D5"
        else
            echo "✗ d5 FAILED for $PROD -- see $ANALYSIS_DIR/distance_d5.log"
        fi
    fi
}

run_d1 &
run_d2 &
run_d3 &
run_d4 &
run_d5 &
wait

echo "Done: $PROD"
