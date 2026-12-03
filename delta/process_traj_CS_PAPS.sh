#!/bin/bash
#SBATCH --job-name=process_traj_CS_PAPS
#SBATCH --output=process_traj_CS_PAPS-%j.out
#SBATCH --error=process_traj_CS_PAPS-%j.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=05:59:00
#SBATCH --export=ALL
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=END,FAIL

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }

###############################################################################
#  Trajectory processing for MM-PBSA, split into TWO separate complexes:
#     Protein + CS   (PAPS removed)
#     Protein + PAPS (CS removed)
#
#  Design notes (per lab conventions):
#   - whole/center/fit (the expensive trjconv steps) are run ONCE per prod
#     and shared between the CS and PAPS branches.
#   - Group numbers for merges are auto-detected by residue name (WT vs M9
#     tprs number groups differently).
#   - Handles the case where md_0_1.xtc is ALREADY stripped of water/solvent
#     while md_0_1.tpr still describes the full solvated system (this is the
#     case for at least some prods here: xtc has 6141 atoms, tpr's
#     "non-Water" group also has 6141 atoms). If the whole/center/fit step
#     fails with an atom-count mismatch, the script automatically builds a
#     stripped tpr from the tpr's "non-Water" group to match the xtc, then
#     re-detects/re-merges groups against that new compact atom numbering,
#     and uses that stripped tpr for everything downstream.
#   - The index file actually used for gmx_MMPBSA (-ci / -cg) is built FRESH
#     from the final stripped-to-complex tpr (complex_CS.tpr / complex_PAPS.tpr),
#     not from the full/original system tpr, since atom numbering changes
#     after convert-tpr and a mismatched ndx will not line up.
#
#  Output per prod (everything MMPBSA needs, consolidated per substrate):
#    prod_X/processed/mmpbsa/CS/complex_CS.tpr, fit.xtc, complex_CS.pdb, mmpbsa_CS.ndx
#    prod_X/processed/mmpbsa/PAPS/complex_PAPS.tpr, fit.xtc, complex_PAPS.pdb, mmpbsa_PAPS.ndx
#
#  At the end: prints a summary + gmx_MMPBSA commands for both substrates,
#  for every prod, ready to copy to Delta.
###############################################################################

PRODS=(prod_1 prod_2 prod_3)

# ---- EDIT THESE IF YOUR TOPOLOGY USES DIFFERENT RESIDUE NAMES -------------
# Check by running once interactively:  gmx make_ndx -f prod_1/md_0_1.tpr
# and looking at the printed group list for the CS sugar and PAPS entries.
CS_RESNAME_1="BGALNA"
CS_RESNAME_2="BGLCA"
# gmx make_ndx reads the residue name baked into the .tpr's coordinate/structure
# section (i.e. whatever the .gro used), NOT the moleculetype name in topol.top.
# Your topol.top calls it "PAPS" but the .gro labels the residue "UNK" — so that's
# what will actually show up in the group listing. If you have more than one
# ligand/unknown residue named UNK in the system, this will match the wrong one;
# check the group-detection log for the atom count (PAPS should be ~31-42 atoms) if so.
PAPS_RESNAME="UNK"
# ----------------------------------------------------------------------------

FAILED=()
RESULTS_MANIFEST="$(pwd)/mmpbsa_manifest_$$.txt"
> "$RESULTS_MANIFEST"

# Return the group number matching an exact residue/group name from a
# `gmx make_ndx ... "q"` listing dump.
get_group_num() {
    local listfile=$1
    local name=$2
    awk -v n="$name" '$2==n {print $1; exit}' "$listfile"
}

process_prod() {
    local PROD=$1
    echo ""
    echo "=============================================="
    echo "Processing: $PROD"
    echo "Started:    $(date)"
    echo "=============================================="

    if [ ! -d "$PROD" ]; then
        echo "ERROR: $PROD not found — skipping"
        return 1
    fi

    local TPR="$PROD/md_0_1.tpr"
    local XTC="$PROD/md_0_1.xtc"
    if [ ! -f "$TPR" ]; then echo "ERROR: $TPR not found — skipping"; return 1; fi
    if [ ! -f "$XTC" ]; then echo "ERROR: $XTC not found — skipping"; return 1; fi

    local OUT="$PROD/processed"
    mkdir -p "$OUT"

    # WORK_TPR is the tpr actually used for all downstream trjconv/convert-tpr
    # calls. It starts as the original tpr, but may get swapped to a stripped
    # (non-Water) tpr below if we detect an atom-count mismatch with the xtc.
    local WORK_TPR="$TPR"

    # Detect Protein/CS/PAPS group numbers on a given tpr, and build the two
    # merge groups (Protein+CS, Protein+PAPS) needed for stripping. Sets the
    # (non-local, process_prod-scoped) variables: PROT CS1 CS2 PAPSG
    # CS_MERGE_NAME PAPS_MERGE_NAME NDX_STRIP_CS NDX_STRIP_PAPS
    detect_and_merge() {
        local tpr_in=$1
        local tag=$2

        local LIST="$OUT/groups_${tag}.txt"
        echo "q" | gmx make_ndx -f "$tpr_in" -o "$OUT/default_${tag}.ndx" > "$LIST" 2>&1

        PROT=$(get_group_num "$LIST" "Protein")
        CS1=$(get_group_num "$LIST" "$CS_RESNAME_1")
        CS2=$(get_group_num "$LIST" "$CS_RESNAME_2")
        PAPSG=$(get_group_num "$LIST" "$PAPS_RESNAME")

        for pair in "Protein:$PROT" "${CS_RESNAME_1}:$CS1" "${CS_RESNAME_2}:$CS2" "${PAPS_RESNAME}:$PAPSG"; do
            local nm="${pair%%:*}" val="${pair##*:}"
            if [ -z "$val" ]; then
                echo "ERROR: could not auto-detect group '$nm' in $LIST"
                echo "  Inspect $LIST manually and fix CS_RESNAME_1/2 or PAPS_RESNAME at top of script."
                return 1
            fi
        done
        echo "  [$tag] Protein=$PROT  ${CS_RESNAME_1}=$CS1  ${CS_RESNAME_2}=$CS2  ${PAPS_RESNAME}=$PAPSG"

        NDX_STRIP_CS="$OUT/strip_CS_${tag}.ndx"
        echo -e "${PROT} | ${CS1} | ${CS2}\nq" | \
            gmx make_ndx -f "$tpr_in" -o "$NDX_STRIP_CS" > /dev/null 2>&1
        CS_MERGE_NAME=$(grep -o '^\[.*\]' "$NDX_STRIP_CS" | tail -1 | tr -d '[]' | xargs)

        NDX_STRIP_PAPS="$OUT/strip_PAPS_${tag}.ndx"
        echo -e "${PROT} | ${PAPSG}\nq" | \
            gmx make_ndx -f "$tpr_in" -o "$NDX_STRIP_PAPS" > /dev/null 2>&1
        PAPS_MERGE_NAME=$(grep -o '^\[.*\]' "$NDX_STRIP_PAPS" | tail -1 | tr -d '[]' | xargs)

        if [ -z "$CS_MERGE_NAME" ] || [ -z "$PAPS_MERGE_NAME" ]; then
            echo "ERROR: merge group creation failed on [$tag] tpr"
            return 1
        fi
        echo "  [$tag] Merge names — CS: $CS_MERGE_NAME   PAPS: $PAPS_MERGE_NAME"
        return 0
    }

    echo "Step A: Detecting groups on original tpr..."
    detect_and_merge "$TPR" "orig" || return 1

    # ---- Stage C: expensive trjconv steps, run ONCE and shared -------------
    echo "Step C: whole -> center -> fit (shared, run once)..."
    echo "System" | gmx trjconv \
        -s "$WORK_TPR" -f "$XTC" -o "$OUT/whole.xtc" -pbc mol -skip 10 > "$OUT/whole.log" 2>&1
    if [ $? -ne 0 ]; then
        if grep -qi "larger than the number of atoms\|number of coordinates" "$OUT/whole.log"; then
            echo "  Detected atom-count mismatch: $XTC appears to already be stripped of water/solvent"
            echo "  relative to $TPR. Building a matching stripped tpr from the 'non-Water' group..."

            local STRIPPED_TPR="$OUT/complex_full_stripped.tpr"
            echo "non-Water" | gmx convert-tpr -s "$TPR" -o "$STRIPPED_TPR" > "$OUT/stripfull.log" 2>&1
            if [ $? -ne 0 ]; then
                echo "ERROR: could not build stripped tpr from 'non-Water' group for $PROD — last 30 lines:"
                tail -30 "$OUT/stripfull.log"
                return 1
            fi

            WORK_TPR="$STRIPPED_TPR"
            echo "Step A2: Re-detecting groups on stripped (non-Water) tpr..."
            detect_and_merge "$WORK_TPR" "stripped" || return 1

            echo "System" | gmx trjconv \
                -s "$WORK_TPR" -f "$XTC" -o "$OUT/whole.xtc" -pbc mol -skip 10 > "$OUT/whole.log" 2>&1
            if [ $? -ne 0 ]; then
                echo "ERROR: whole step still failed for $PROD after using stripped tpr — last 30 lines:"
                tail -30 "$OUT/whole.log"
                return 1
            fi
        else
            echo "ERROR: whole step failed for $PROD — last 30 lines of $OUT/whole.log:"
            tail -30 "$OUT/whole.log"
            return 1
        fi
    fi

    echo -e "Protein\nSystem" | gmx trjconv \
        -s "$WORK_TPR" -f "$OUT/whole.xtc" -o "$OUT/center.xtc" -center -pbc mol > "$OUT/center.log" 2>&1
    if [ $? -ne 0 ]; then
        echo "ERROR: center step failed for $PROD — last 30 lines of $OUT/center.log:"
        tail -30 "$OUT/center.log"
        return 1
    fi

    echo -e "Protein\nSystem" | gmx trjconv \
        -s "$WORK_TPR" -f "$OUT/center.xtc" -o "$OUT/fit_full.xtc" -fit rot+trans > "$OUT/fit.log" 2>&1
    if [ $? -ne 0 ]; then
        echo "ERROR: fit step failed for $PROD — last 30 lines of $OUT/fit.log:"
        tail -30 "$OUT/fit.log"
        return 1
    fi

    # ---- Stage D/E: strip per substrate + build stripped-tpr-based MMPBSA ndx
    # Everything MMPBSA needs (tpr, xtc, pdb, ndx) is consolidated under a
    # single folder per substrate: prod_X/processed/mmpbsa/CS/ and .../PAPS/
    strip_one() {
        local TAG=$1 NDXFILE=$2 GROUPNAME=$3
        local SUBOUT="$OUT/mmpbsa/$TAG"
        mkdir -p "$SUBOUT"

        echo "  [$TAG] Stripping trajectory..."
        echo "$GROUPNAME" | gmx trjconv \
            -s "$WORK_TPR" -f "$OUT/fit_full.xtc" -n "$NDXFILE" \
            -o "$SUBOUT/fit.xtc" > "$SUBOUT/strip.log" 2>&1
        if [ $? -ne 0 ]; then
            echo "ERROR: [$TAG] strip trjconv failed for $PROD — last 30 lines of $SUBOUT/strip.log:"
            tail -30 "$SUBOUT/strip.log"
            return 1
        fi

        echo "  [$TAG] Building stripped tpr..."
        echo "$GROUPNAME" | gmx convert-tpr \
            -s "$WORK_TPR" -n "$NDXFILE" \
            -o "$SUBOUT/complex_${TAG}.tpr" > "$SUBOUT/converttpr.log" 2>&1
        if [ $? -ne 0 ]; then
            echo "ERROR: [$TAG] convert-tpr failed for $PROD — last 30 lines of $SUBOUT/converttpr.log:"
            tail -30 "$SUBOUT/converttpr.log"
            return 1
        fi

        # Frame extraction: fit.xtc has ALREADY been stripped down to just this
        # substrate's atoms, so we must use the matching SMALL tpr here (not
        # WORK_TPR, which still has the full non-Water atom count) — otherwise
        # trjconv tries to re-select a subset from a trajectory that's already
        # the subset, and the atom counts won't line up.
        echo "  [$TAG] Extracting first frame..."
        echo "System" | gmx trjconv \
            -s "$SUBOUT/complex_${TAG}.tpr" -f "$SUBOUT/fit.xtc" -dump 0 \
            -o "$SUBOUT/complex_${TAG}.pdb" > "$SUBOUT/frame.log" 2>&1
        if [ $? -ne 0 ]; then
            echo "ERROR: [$TAG] frame extraction failed for $PROD — last 30 lines of $SUBOUT/frame.log:"
            tail -30 "$SUBOUT/frame.log"
            return 1
        fi

        # --- fresh index built FROM THE STRIPPED TPR (correct atom numbering) ---
        echo "  [$TAG] Building MMPBSA index from stripped tpr..."
        local SMALL_LIST="$SUBOUT/small_groups.txt"
        echo "q" | gmx make_ndx -f "$SUBOUT/complex_${TAG}.tpr" \
            -o "$SUBOUT/mmpbsa_base.ndx" > "$SMALL_LIST" 2>&1

        local SPROT S1 S2 MMPBSA_NDX LIG_NUM
        SPROT=$(get_group_num "$SMALL_LIST" "Protein")
        MMPBSA_NDX="$SUBOUT/mmpbsa_${TAG}.ndx"

        if [ "$TAG" = "CS" ]; then
            S1=$(get_group_num "$SMALL_LIST" "$CS_RESNAME_1")
            S2=$(get_group_num "$SMALL_LIST" "$CS_RESNAME_2")
            if [ -z "$S1" ] || [ -z "$S2" ]; then
                echo "ERROR: could not find CS residue groups in stripped tpr for $PROD"; return 1
            fi
            echo -e "${S1} | ${S2}\nq" | \
                gmx make_ndx -f "$SUBOUT/complex_${TAG}.tpr" -o "$MMPBSA_NDX" > /dev/null 2>&1
            LIG_NUM=$(( $(grep -c '^\[' "$MMPBSA_NDX") - 1 ))
        else
            S1=$(get_group_num "$SMALL_LIST" "$PAPS_RESNAME")
            if [ -z "$S1" ]; then
                echo "ERROR: could not find PAPS group in stripped tpr for $PROD"; return 1
            fi
            cp "$SUBOUT/mmpbsa_base.ndx" "$MMPBSA_NDX"
            LIG_NUM=$S1
        fi

        if [ -z "$SPROT" ]; then
            echo "ERROR: could not find Protein group in stripped tpr for $PROD"; return 1
        fi

        echo "  [$TAG] MMPBSA groups -> receptor=$SPROT  ligand=$LIG_NUM  (ndx: $MMPBSA_NDX)"
        echo "${PROD}|${TAG}|${SPROT}|${LIG_NUM}|${MMPBSA_NDX}|${SUBOUT}/complex_${TAG}.tpr|${SUBOUT}/fit.xtc|${SUBOUT}/complex_${TAG}.pdb" >> "$RESULTS_MANIFEST"
    }

    strip_one "CS"   "$NDX_STRIP_CS"   "$CS_MERGE_NAME"   || return 1
    strip_one "PAPS" "$NDX_STRIP_PAPS" "$PAPS_MERGE_NAME" || return 1

    echo "✓ $PROD done"

    # Clean up shared intermediates (keep per-substrate outputs)
    rm -f "$OUT/whole.xtc" "$OUT/center.xtc" "$OUT/fit_full.xtc"
}

# ── Loop through all prods ────────────────────────────────────────────────────
for PROD in "${PRODS[@]}"; do
    process_prod "$PROD" || FAILED+=("$PROD")
done

# ── Transfer + gmx_MMPBSA command summary ─────────────────────────────────────
echo ""
echo "##############################################"
echo "#           TRANSFER TO DELTA                #"
echo "##############################################"
echo ""

DELTA_USER="hzeghal"
DELTA_HOST="login.delta.ncsa.illinois.edu"
DELTA_PATH="/projects/bews/hzeghal/C2ST/mmpbsa"

if [ ! -s "$RESULTS_MANIFEST" ]; then
    echo "No successful prods to summarize."
else
    echo "Rsync command (run from AiMOS):"
    echo ""
    echo "  rsync -avz --progress \\"
    while IFS='|' read -r PROD TAG SPROT LIG NDX TPRF XTCF PDBF; do
        echo "    $NDX \\"
        echo "    $TPRF \\"
        echo "    $XTCF \\"
        echo "    $PDBF \\"
    done < "$RESULTS_MANIFEST"
    echo "    topol_proc.top mmpbsa.in \\"
    echo "    ${DELTA_USER}@${DELTA_HOST}:${DELTA_PATH}/"

    echo ""
    echo "gmx_MMPBSA commands to run on Delta (one per prod, per substrate):"
    while IFS='|' read -r PROD TAG SPROT LIG NDX TPRF XTCF PDBF; do
        echo ""
        echo "  # $PROD — $TAG"
        echo "  cd $DELTA_PATH && gmx_MMPBSA -O -i mmpbsa.in \\"
        echo "    -cs $TPRF \\"
        echo "    -ci $NDX \\"
        echo "    -cg $SPROT $LIG \\"
        echo "    -ct $XTCF \\"
        echo "    -cp topol_proc.top \\"
        echo "    -o ${PROD}_${TAG}_FINAL_RESULTS_MMPBSA.dat \\"
        echo "    -eo ${PROD}_${TAG}_FINAL_RESULTS_MMPBSA.csv \\"
        echo "    -do ${PROD}_${TAG}_FINAL_DECOMP_MMPBSA.dat \\"
        echo "    -deo ${PROD}_${TAG}_FINAL_DECOMP_MMPBSA.csv"
    done < "$RESULTS_MANIFEST"
fi

echo ""
echo "##############################################"
if [ ${#FAILED[@]} -gt 0 ]; then
    echo "FAILED prods: ${FAILED[*]}"
    exit 1
else
    echo "All prods completed successfully at: $(date)"
fi
echo "##############################################"
