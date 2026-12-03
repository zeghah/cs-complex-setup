#!/bin/bash
#SBATCH --job-name=cs_dist
#SBATCH --output=cs_dist_%A_%a.out
#SBATCH --error=cs_dist_%A_%a.err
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

###############################################################################
#  CS-residue distance analysis -- one node per prod (SLURM array job)
#
#  Submit with:
#      sbatch cs_residue_distances.sh
#
#  Each array task handles one prod in parallel:
#      task 1 -> prod_1
#      task 2 -> prod_2
#      task 3 -> prod_3
#
#  Per residue outputs:
#      dist_min_res<N>_CS.xvg   minimum atomic distance vs time
#      dist_con_res<N>_CS.xvg   number of contacts within cutoff vs time
#
#  Outputs: prod_X/analysis/cs_distances/
###############################################################################

set -uo pipefail

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }

# ── Map array task to prod ────────────────────────────────────────────────────
PRODS=(prod_1 prod_2 prod_3)
PROD=${PRODS[$((SLURM_ARRAY_TASK_ID - 1))]}

echo "=============================================="
echo "Array task : $SLURM_ARRAY_TASK_ID"
echo "Prod       : $PROD"
echo "Node       : $(hostname)"
echo "Started    : $(date)"
echo "=============================================="

# ── Configuration ─────────────────────────────────────────────────────────────
RESIDUES=(112 166 167 168 109 203 206 221 321)
CONTACT_CUTOFF=0.6   # nm

# ── Setup ─────────────────────────────────────────────────────────────────────
if [ ! -d "$PROD" ]; then
    echo "ERROR: $PROD directory not found in $(pwd)"
    exit 1
fi

TPR=$(ls "$PROD"/*.tpr 2>/dev/null | head -1)
XTC="$PROD/md_0_1.xtc"

if [ -z "$TPR" ]; then echo "ERROR: no .tpr in $PROD"; exit 1; fi
if [ ! -f "$XTC" ]; then echo "ERROR: $XTC not found"; exit 1; fi

ANA="$PROD/analysis/cs_distances"
mkdir -p "$ANA"
LOG="$ANA/cs_residue_dist.log"
NDX="$ANA/cs_residue_dist.ndx"
: > "$LOG"

echo "TPR : $TPR"
echo "XTC : $XTC"
echo ""

# ── Detect first free group number ───────────────────────────────────────────
TMP_NDX=$(mktemp /tmp/_probe.ndx.XXXXXX)
DEFAULT_NGRP=$(printf "q\n" | gmx make_ndx -f "$TPR" -o "$TMP_NDX" 2>&1 \
               | grep -E '^[[:space:]]*[0-9]+[[:space:]]' \
               | awk '{print $1}' | tail -1)
rm -f "$TMP_NDX"

if [[ -z "$DEFAULT_NGRP" || ! "$DEFAULT_NGRP" =~ ^[0-9]+$ ]]; then
    echo "WARN: could not detect default group count, defaulting to 15"
    DEFAULT_NGRP=15
fi
NEXT=$((DEFAULT_NGRP + 1))
echo "Default groups: 0..$DEFAULT_NGRP -> our groups start at $NEXT"

# ── Build index ───────────────────────────────────────────────────────────────
echo "-> Building index $NDX"

{
    printf "r BGLCA BGALNA\n"
    printf "name %d CS\n" "$NEXT"
    G=$((NEXT + 1))
    for R in "${RESIDUES[@]}"; do
        printf "r %d\n" "$R"
        printf "name %d RES%d\n" "$G" "$R"
        G=$((G + 1))
    done
    printf "q\n"
} | gmx make_ndx -f "$TPR" -o "$NDX" >> "$LOG" 2>&1

if [ $? -ne 0 ]; then
    echo "ERROR: make_ndx failed -- check $LOG"
    exit 1
fi
echo "✓ Index built"

# ── Get group numbers for CS and each residue ─────────────────────────────────
# Use numbers instead of names to avoid carriage-return/prompt issues
CS_GRP=$NEXT
echo "CS group number: $CS_GRP"

# ── Per-residue distances ─────────────────────────────────────────────────────
FAILED_RES=()
RES_GRP=$((NEXT + 1))

for R in "${RESIDUES[@]}"; do
    OUT_MIN="$ANA/dist_min_res${R}_CS.xvg"
    OUT_CON="$ANA/dist_con_res${R}_CS.xvg"
    echo "-> Residue $R (group $RES_GRP) vs CS (group $CS_GRP)"

    # Use group numbers -- proven to work
    echo -e "${RES_GRP}\n${CS_GRP}" | gmx mindist \
        -f "$XTC" \
        -s "$TPR" \
        -n "$NDX" \
        -od "$OUT_MIN" \
        -on "$OUT_CON" \
        -d  "$CONTACT_CUTOFF" \
        -tu ns \
        >> "$LOG" 2>&1

    if [ $? -eq 0 ]; then
        echo "   ✓ min dist -> $OUT_MIN"
        echo "   ✓ contacts -> $OUT_CON (cutoff ${CONTACT_CUTOFF} nm)"
    else
        echo "   WARN: mindist failed for RES$R -- check $LOG"
        FAILED_RES+=("$R")
    fi

    RES_GRP=$((RES_GRP + 1))
done

# ── Summary ───────────────────────────────────────────────────────────────────
echo ""
echo "=============================================="
echo "$PROD complete at: $(date)"
echo ""
echo "Output files:"
ls -1 "$ANA"/dist_*_CS.xvg 2>/dev/null || echo "  (none found)"

if [ ${#FAILED_RES[@]} -gt 0 ]; then
    echo ""
    echo "WARN: failed residues: ${FAILED_RES[*]}"
    echo "      check $LOG for details"
else
    echo ""
    echo "All residues completed successfully"
fi
echo "=============================================="
