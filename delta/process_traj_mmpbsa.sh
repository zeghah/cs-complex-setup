#!/bin/bash
#SBATCH --job-name=process_traj_WT
#SBATCH --output=process_traj_WT-%j.out
#SBATCH --error=process_traj_WT-%j.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --export=ALL
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=END,FAIL

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }

###############################################################################
#  WT trajectory processing for MM-PBSA — prod_1, prod_2, prod_3
#
#  System: complex_full.tpr (6379 atoms)
#  Groups: Protein=1, UNK/PAPS=13, BGALNA=14, BGLCA=15
#          Protein_BGALNA_BGLCA=19, BGALNA_BGLCA=20
#
#  CS output:   prod_X/processed_cs/  (fit.xtc, complex_noPAPS.tpr/pdb)
#  PAPS output: prod_X/processed_paps/ (fit.xtc, complex_PAPS.tpr/pdb)
###############################################################################

PRODS=(prod_1 prod_2 prod_3)
FAILED_CS=()
FAILED_PAPS=()

# ── CS processing ─────────────────────────────────────────────────────────────
process_cs() {
    local PROD=$1
    local TPR="$PROD/complex_full.tpr"
    local XTC="$PROD/md_0_1.xtc"
    local OUT="$PROD/processed_cs"
    local NDX="$PROD/cs.ndx"
    local STRIP_TPR="$OUT/complex_noPAPS.tpr"

    echo ""
    echo "--- CS: $PROD ---"
    mkdir -p "$OUT"

    # Step 0: Build index
    echo "Step 0: Building CS index..."
    cat > /tmp/cs_ndx_${PROD}.txt << 'EOF'
1 | 14 | 15
14 | 15
q
EOF
    gmx make_ndx -f "$TPR" -o "$NDX" < /tmp/cs_ndx_${PROD}.txt > /dev/null 2>&1
    rm -f /tmp/cs_ndx_${PROD}.txt
    if [ ! -s "$NDX" ]; then echo "ERROR: make_ndx failed"; return 1; fi
    echo "✓ Index built  (groups: $(grep -c '^\[' $NDX) total)"

    # Step 1: Make molecules whole
    echo "Step 1: Making molecules whole..."
    echo "System" | gmx trjconv -s "$TPR" -f "$XTC" \
        -o "$OUT/whole.xtc" -pbc mol -skip 10 > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 1 failed"; return 1; fi

    # Step 2: Center on protein (1), output system (0)
    echo "Step 2: Centering..."
    printf "1\n0\n" | gmx trjconv -s "$TPR" -f "$OUT/whole.xtc" \
        -o "$OUT/center.xtc" -center -pbc mol > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 2 failed"; return 1; fi

    # Step 3: Fit to protein (1), output system (0)
    echo "Step 3: Fitting..."
    printf "1\n0\n" | gmx trjconv -s "$TPR" -f "$OUT/center.xtc" \
        -o "$OUT/fit_full.xtc" -fit rot+trans > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 3 failed"; return 1; fi

    # Step 4: Strip to Protein_BGALNA_BGLCA (group 19)
    echo "Step 4: Stripping to Protein+CS..."
    printf "19\n" | gmx trjconv -s "$TPR" -f "$OUT/fit_full.xtc" \
        -n "$NDX" -o "$OUT/fit.xtc" > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 4 failed"; return 1; fi

    # Step 5: Build stripped tpr FIRST (needed for PDB dump)
    echo "Step 5: Building stripped tpr (5646 atoms)..."
    printf "19\n" | gmx convert-tpr -s "$TPR" -n "$NDX" \
        -o "$STRIP_TPR" > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 5 failed"; return 1; fi
    local N
    N=$(gmx dump -s "$STRIP_TPR" 2>/dev/null | grep "natoms" | awk '{print $3}')
    echo "✓ Stripped tpr: $N atoms"

    # Step 6: Extract first frame PDB using stripped tpr
    echo "Step 6: Extracting first frame PDB..."
    printf "0\n" | gmx trjconv -s "$STRIP_TPR" -f "$OUT/fit.xtc" \
        -dump 0 -o "$OUT/complex_noPAPS.pdb" > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 6 failed"; return 1; fi

    # Sanity checks
    local FRAMES PAPS DOTS
    FRAMES=$(gmx check -f "$OUT/fit.xtc" 2>&1 | grep "Last frame" | awk '{print $3}')
    PAPS=$(grep -c "UNK\|PAPS" "$OUT/complex_noPAPS.pdb" 2>/dev/null || echo 0)
    DOTS=$(grep "BGAL\|BGLC" "$OUT/complex_noPAPS.pdb" | grep -c "\*\*\*\|\.\.\." 2>/dev/null || echo 0)
    [ "$PAPS" -gt 0 ] && echo "WARNING: $PAPS PAPS/UNK lines in PDB"
    [ "$DOTS" -gt 0 ] && echo "WARNING: $DOTS overflow lines"
    echo "First BGAL: $(grep -m1 'BGAL' $OUT/complex_noPAPS.pdb || echo NOT FOUND)"
    echo "✓ CS $PROD done — $FRAMES frames  (gmx_MMPBSA: -cg 1 20)"

    rm -f "$OUT/whole.xtc" "$OUT/center.xtc" "$OUT/fit_full.xtc"
}

# ── PAPS processing ───────────────────────────────────────────────────────────
process_paps() {
    local PROD=$1
    local TPR="$PROD/complex_full.tpr"
    local XTC="$PROD/md_0_1.xtc"
    local OUT="$PROD/processed_paps"
    local NDX="$PROD/paps.ndx"
    local STRIP_TPR="$OUT/complex_PAPS.tpr"

    echo ""
    echo "--- PAPS: $PROD ---"
    mkdir -p "$OUT"

    # Step 0: Build index — Protein(1) + UNK(13) = group 19
    echo "Step 0: Building PAPS index..."
    cat > /tmp/paps_ndx_${PROD}.txt << 'EOF'
1 | 13
q
EOF
    gmx make_ndx -f "$TPR" -o "$NDX" < /tmp/paps_ndx_${PROD}.txt > /dev/null 2>&1
    rm -f /tmp/paps_ndx_${PROD}.txt
    if [ ! -s "$NDX" ]; then echo "ERROR: make_ndx failed"; return 1; fi

    # Protein_UNK is the last group
    local PROT_PAPS_GRP
    PROT_PAPS_GRP=$(grep -c "^\[" "$NDX")
    PROT_PAPS_GRP=$((PROT_PAPS_GRP - 1))
    echo "✓ Index built  (Protein_PAPS = group $PROT_PAPS_GRP)"

    # Step 1: whole
    echo "Step 1: Making molecules whole..."
    echo "System" | gmx trjconv -s "$TPR" -f "$XTC" \
        -o "$OUT/whole.xtc" -pbc mol -skip 10 > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 1 failed"; return 1; fi

    # Step 2: center
    echo "Step 2: Centering..."
    printf "1\n0\n" | gmx trjconv -s "$TPR" -f "$OUT/whole.xtc" \
        -o "$OUT/center.xtc" -center -pbc mol > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 2 failed"; return 1; fi

    # Step 3: fit
    echo "Step 3: Fitting..."
    printf "1\n0\n" | gmx trjconv -s "$TPR" -f "$OUT/center.xtc" \
        -o "$OUT/fit_full.xtc" -fit rot+trans > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 3 failed"; return 1; fi

    # Step 4: strip to Protein_UNK
    echo "Step 4: Stripping to Protein+PAPS..."
    printf "%d\n" "$PROT_PAPS_GRP" | gmx trjconv -s "$TPR" -f "$OUT/fit_full.xtc" \
        -n "$NDX" -o "$OUT/fit.xtc" > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 4 failed"; return 1; fi

    # Step 5: Build stripped tpr FIRST
    echo "Step 5: Building stripped tpr..."
    printf "%d\n" "$PROT_PAPS_GRP" | gmx convert-tpr -s "$TPR" -n "$NDX" \
        -o "$STRIP_TPR" > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 5 failed"; return 1; fi
    local N
    N=$(gmx dump -s "$STRIP_TPR" 2>/dev/null | grep "natoms" | awk '{print $3}')
    echo "✓ Stripped tpr: $N atoms"

    # Step 6: Extract first frame PDB using stripped tpr
    echo "Step 6: Extracting first frame PDB..."
    printf "0\n" | gmx trjconv -s "$STRIP_TPR" -f "$OUT/fit.xtc" \
        -dump 0 -o "$OUT/complex_PAPS.pdb" > /dev/null 2>&1
    if [ $? -ne 0 ]; then echo "ERROR: Step 6 failed"; return 1; fi

    local FRAMES
    FRAMES=$(gmx check -f "$OUT/fit.xtc" 2>&1 | grep "Last frame" | awk '{print $3}')
    echo "First UNK: $(grep -m1 'UNK' $OUT/complex_PAPS.pdb || echo NOT FOUND)"
    echo "✓ PAPS $PROD done — $FRAMES frames  (gmx_MMPBSA: -cg 1 13)"

    rm -f "$OUT/whole.xtc" "$OUT/center.xtc" "$OUT/fit_full.xtc"
}

# ── Loop ──────────────────────────────────────────────────────────────────────
for PROD in "${PRODS[@]}"; do
    process_cs   "$PROD" || FAILED_CS+=("$PROD")
    process_paps "$PROD" || FAILED_PAPS+=("$PROD")
done

# ── Transfer summary ──────────────────────────────────────────────────────────
echo ""
echo "##############################################"
echo "#         WT — TRANSFER TO DELTA             #"
echo "##############################################"

echo ""
echo "=== CS files ==="
for PROD in "${PRODS[@]}"; do
    echo "--- $PROD ---"
    for f in \
        "$PROD/processed_cs/fit.xtc" \
        "$PROD/processed_cs/complex_noPAPS.tpr" \
        "$PROD/processed_cs/complex_noPAPS.pdb" \
        "$PROD/cs.ndx"; do
        if [ -f "$f" ]; then
            echo "  ✓ $f  ($(du -sh $f 2>/dev/null | cut -f1))"
        else
            echo "  ✗ $f  (MISSING)"
        fi
    done
done

echo ""
echo "=== PAPS files ==="
for PROD in "${PRODS[@]}"; do
    echo "--- $PROD ---"
    for f in \
        "$PROD/processed_paps/fit.xtc" \
        "$PROD/processed_paps/complex_PAPS.tpr" \
        "$PROD/processed_paps/complex_PAPS.pdb" \
        "$PROD/paps.ndx"; do
        if [ -f "$f" ]; then
            echo "  ✓ $f  ($(du -sh $f 2>/dev/null | cut -f1))"
        else
            echo "  ✗ $f  (MISSING)"
        fi
    done
done

DELTA_USER="hzeghal"
DELTA_HOST="login.delta.ncsa.illinois.edu"
DELTA_BASE="/projects/bews/hzeghal/C2ST"

echo ""
echo "Rsync CS:"
echo "  rsync -avz --progress \\"
for PROD in "${PRODS[@]}"; do
    echo "    $PROD/processed_cs/ \\"
    echo "    $PROD/cs.ndx \\"
done
echo "    topol_proc.top mmpbsa.in \\"
echo "    ${DELTA_USER}@${DELTA_HOST}:${DELTA_BASE}/mmpbsa_cs_WT/"

echo ""
echo "Rsync PAPS:"
echo "  rsync -avz --progress \\"
for PROD in "${PRODS[@]}"; do
    echo "    $PROD/processed_paps/ \\"
    echo "    $PROD/paps.ndx \\"
done
echo "    topol_proc.top mmpbsa.in \\"
echo "    ${DELTA_USER}@${DELTA_HOST}:${DELTA_BASE}/mmpbsa_paps_WT/"

echo ""
echo "=== gmx_MMPBSA CS ==="
for PROD in "${PRODS[@]}"; do
    echo ""
    echo "  # $PROD"
    echo "  gmx_MMPBSA -O -i mmpbsa.in \\"
    echo "    -cs $PROD/processed_cs/complex_noPAPS.tpr \\"
    echo "    -ci $PROD/cs.ndx \\"
    echo "    -cg 1 20 \\"
    echo "    -ct $PROD/processed_cs/fit.xtc \\"
    echo "    -cp topol_proc.top \\"
    echo "    -o $PROD/FINAL_RESULTS_CS.dat \\"
    echo "    -eo $PROD/FINAL_RESULTS_CS.csv \\"
    echo "    -do $PROD/FINAL_DECOMP_CS.dat \\"
    echo "    -deo $PROD/FINAL_DECOMP_CS.csv"
done

echo ""
echo "=== gmx_MMPBSA PAPS ==="
for PROD in "${PRODS[@]}"; do
    echo ""
    echo "  # $PROD"
    echo "  gmx_MMPBSA -O -i mmpbsa.in \\"
    echo "    -cs $PROD/processed_paps/complex_PAPS.tpr \\"
    echo "    -ci $PROD/paps.ndx \\"
    echo "    -cg 1 13 \\"
    echo "    -ct $PROD/processed_paps/fit.xtc \\"
    echo "    -cp topol_proc.top \\"
    echo "    -o $PROD/FINAL_RESULTS_PAPS.dat \\"
    echo "    -eo $PROD/FINAL_RESULTS_PAPS.csv \\"
    echo "    -do $PROD/FINAL_DECOMP_PAPS.dat \\"
    echo "    -deo $PROD/FINAL_DECOMP_PAPS.csv"
done

echo ""
echo "##############################################"
[ ${#FAILED_CS[@]}   -gt 0 ] && echo "FAILED CS:   ${FAILED_CS[*]}"
[ ${#FAILED_PAPS[@]} -gt 0 ] && echo "FAILED PAPS: ${FAILED_PAPS[*]}"
[ ${#FAILED_CS[@]} -eq 0 ] && [ ${#FAILED_PAPS[@]} -eq 0 ] && echo "All done at: $(date)"
echo "##############################################"
