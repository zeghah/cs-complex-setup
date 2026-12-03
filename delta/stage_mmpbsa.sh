#!/bin/bash
###############################################################################
#  Stage topology files for gmx_MMPBSA — NCSA Delta
#
#  For each prod_X and each substrate (CS, PAPS), copies PAPS_REDD.itp,
#  CARA.itp, and topol_proc.top from the prod's working trajectory directory
#  into prod_X/processed/mmpbsa/{CS,PAPS}/, then edits the COPY of
#  topol_proc.top so its [ molecules ] block only lists the ligand that
#  actually matches that branch's stripped structure:
#    - CS branch:   keep CARA,  remove PAPS
#    - PAPS branch: keep PAPS,  remove CARA
#
#  Run this ONCE before submitting the MMPBSA array job. Safe to re-run —
#  it always re-copies from the source and re-derives the edited copy.
#
#  Usage: bash stage_mmpbsa_topologies.sh
###############################################################################

set -uo pipefail

PRODS=(prod_1 prod_2 prod_3)
SUBSTRATES=(CS PAPS)

MMPBSA_IN_SRC="mmpbsa.in"       # shared — top level, same dir this script runs from
TOPOL_SRC="topol_proc.top"      # shared — top level, one level above prod_1/2/3

if [ ! -f "$MMPBSA_IN_SRC" ]; then
    echo "ERROR: '$MMPBSA_IN_SRC' not found in $(pwd)"
    echo "Place your mmpbsa.in here (it's shared across all prods/substrates), then re-run."
    exit 1
fi
if [ ! -f "$TOPOL_SRC" ]; then
    echo "ERROR: '$TOPOL_SRC' not found in $(pwd)"
    echo "Place your topol_proc.top here (it's shared across all prods/substrates), then re-run."
    exit 1
fi

FAILED=()

for PROD in "${PRODS[@]}"; do
    SRC_DIR="$PROD"   # per-prod dir — where PAPS_REDD_GMX.itp / CARA.itp live

    for SUB in "${SUBSTRATES[@]}"; do
        TARGET_DIR="$PROD/processed/mmpbsa/$SUB"

        echo "--- $PROD / $SUB ---"

        if [ ! -d "$TARGET_DIR" ]; then
            echo "  ERROR: $TARGET_DIR does not exist — run trajectory processing first"
            FAILED+=("$PROD/$SUB")
            continue
        fi

        # Check source files exist before copying.
        # topol_proc.top and mmpbsa.in are shared (checked above, top level);
        # the itps and the forcefield directory are per-prod, sourced from
        # this prod's own directory.
        MISSING=0
        for f in PAPS_REDD_GMX.itp CARA.itp; do
            if [ ! -f "$SRC_DIR/$f" ]; then
                echo "  ERROR: source file '$SRC_DIR/$f' not found"
                MISSING=1
            fi
        done
        if [ ! -d "$SRC_DIR/charmm36-jul2022.ff" ]; then
            echo "  ERROR: forcefield directory '$SRC_DIR/charmm36-jul2022.ff' not found"
            MISSING=1
        fi
        if [ "$MISSING" -eq 1 ]; then
            FAILED+=("$PROD/$SUB")
            continue
        fi

        # Copy itps, forcefield dir (per-prod) and the shared topology/settings
        # files — filenames preserved exactly, since topol_proc.top's #include
        # statements reference these exact itp/forcefield paths
        cp "$SRC_DIR/PAPS_REDD_GMX.itp" "$TARGET_DIR/PAPS_REDD_GMX.itp"
        cp "$SRC_DIR/CARA.itp"          "$TARGET_DIR/CARA.itp"
        cp -r "$SRC_DIR/charmm36-jul2022.ff" "$TARGET_DIR/charmm36-jul2022.ff"
        cp "$TOPOL_SRC"                 "$TARGET_DIR/topol_proc.top"
        cp "$MMPBSA_IN_SRC"             "$TARGET_DIR/mmpbsa.in"
        echo "  Copied PAPS_REDD_GMX.itp, CARA.itp, charmm36-jul2022.ff/ (from $SRC_DIR), topol_proc.top, mmpbsa.in (shared)"

        # Edit the COPY's [ molecules ] block to remove the ligand that
        # doesn't belong to this branch. Pattern matches only the molecule
        # count line (name at start of line, whitespace, count) — not any
        # #include statements that might also mention these names.
        if [ "$SUB" == "CS" ]; then
            REMOVE="PAPS"
        else
            REMOVE="CARA"
        fi

        if grep -qE "^${REMOVE}[[:space:]]" "$TARGET_DIR/topol_proc.top"; then
            sed -i "/^${REMOVE}[[:space:]]/d" "$TARGET_DIR/topol_proc.top"
            echo "  Removed '$REMOVE' line from [ molecules ] in this branch's topol_proc.top"
        else
            echo "  WARNING: no '$REMOVE' line found in [ molecules ] — check topol_proc.top manually"
        fi

        # Sanity check: confirm the branch's own ligand is still present
        KEEP=$([ "$SUB" == "CS" ] && echo "CARA" || echo "PAPS")
        if ! grep -qE "^${KEEP}[[:space:]]" "$TARGET_DIR/topol_proc.top"; then
            echo "  ERROR: expected '$KEEP' line missing after edit — topology may be broken"
            FAILED+=("$PROD/$SUB")
            continue
        fi

        echo "  [ molecules ] now:"
        awk '/^\[ molecules \]/{f=1; next} f' "$TARGET_DIR/topol_proc.top" | sed 's/^/    /'
    done
done

echo ""
echo "##############################################"
if [ ${#FAILED[@]} -gt 0 ]; then
    echo "FAILED: ${FAILED[*]}"
    echo "Fix these before submitting the MMPBSA array job."
    exit 1
else
    echo "All prod/substrate topologies staged successfully."
fi
echo "##############################################"
