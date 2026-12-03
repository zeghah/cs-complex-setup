#!/bin/bash
#SBATCH --job-name=mmpbsa_delta
#SBATCH --output=mmpbsa_delta_%A_%a.out
#SBATCH --error=mmpbsa_delta_%A_%a.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=40
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-5
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=END,FAIL

set -uo pipefail

###############################################################################
#  gmx_MMPBSA array job — NCSA Delta, MPI mode (validated on CCNI -- re-check once on Delta)
#
#  Array index -> (prod, substrate) mapping:
#    0: prod_1/DS      1: prod_1/PAPS
#    2: prod_2/DS      3: prod_2/PAPS
#    4: prod_3/DS      5: prod_3/PAPS
#
#  Each array task is an independent SLURM job (own job ID via %A_%a),
#  runs in its own prod_X/processed/mmpbsa/{DS,PAPS}/ directory, using
#  4 MPI ranks to parallelize across frames.
#
#  Prereqs: run stage_mmpbsa_topologies.sh first — this expects
#  topol_proc.top, PAPS_REDD_GMX.itp (RB->periodic fixed), CARA.itp
#  already staged and edited in each target directory.
###############################################################################

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }

# ---- Conda: gmxMMPBSA env ---------------------------------------------------
# conda's own activate/deactivate scripts reference variables that may be
# unset (e.g. libxml2_deactivate.sh) — incompatible with `set -u` above.
# Relax nounset just around the conda calls, then restore it.
set +u
source "$CONDA_SH"
conda activate gmxMMPBSA
set -u
if [ "${CONDA_DEFAULT_ENV:-}" != "gmxMMPBSA" ]; then
    echo "ERROR: failed to activate gmxMMPBSA conda environment"
    exit 1
fi
# Force the env's bin to the very front of PATH, defensively — a stale
# ~/python3/bin entry has been observed shadowing this env's python3 even
# with the env "active" (inherited shell PATH ordering).
export PATH="$CONDA_PREFIX/bin:$PATH"

# ---- Pre-flight: confirm mpi4py is importable via THIS env's python -------
GMXMMPBSA_PYTHON="$CONDA_PREFIX/bin/python3"
"$GMXMMPBSA_PYTHON" -c "import mpi4py" || {
    echo "ERROR: mpi4py not importable via $GMXMMPBSA_PYTHON — cannot run MPI mode"
    exit 1
}

# ---- Array index -> (prod, substrate) --------------------------------------
PRODS=(prod_1 prod_1 prod_2 prod_2 prod_3 prod_3)
SUBSTRATES=(DS PAPS DS PAPS DS PAPS)

PROD="${PRODS[$SLURM_ARRAY_TASK_ID]}"
SUB="${SUBSTRATES[$SLURM_ARRAY_TASK_ID]}"
RUNDIR="$PROD/processed/mmpbsa/$SUB"

echo "=============================================="
echo "Array task $SLURM_ARRAY_TASK_ID: $PROD / $SUB"
echo "Directory: $RUNDIR"
echo "Started: $(date)"
echo "=============================================="

if [ ! -d "$RUNDIR" ]; then
    echo "ERROR: $RUNDIR does not exist"
    exit 1
fi
cd "$RUNDIR" || exit 1

TPR="complex_${SUB}.tpr"
NDX="mmpbsa_${SUB}.ndx"
XTC="fit.xtc"

for f in "$TPR" "$NDX" "$XTC" topol_proc.top mmpbsa.in PAPS_REDD_GMX.itp CARA.itp; do
    if [ ! -f "$f" ]; then
        echo "ERROR: required file '$f' not found in $(pwd)"
        exit 1
    fi
done
if [ ! -d "charmm36-jul2022.ff" ]; then
    echo "ERROR: forcefield directory 'charmm36-jul2022.ff' not found in $(pwd)"
    echo "Did you run the latest stage_mmpbsa_topologies.sh (with forcefield copying)?"
    exit 1
fi

# ---- Generate a chain-labeled reference structure for gmx_MMPBSA's -cr ----
# gmx_MMPBSA requires every residue in the reference structure to have a
# chain ID (protein vs ligand) or it fails with "reference structure is
# inconsistent" / IndexErrors trying to auto-detect boundaries.
#
# IMPORTANT: generate this FRESH from $TPR itself every run, rather than
# trusting any pre-existing complex_${SUB}.pdb left over from trajectory
# processing -- a stale pdb (from before a since-fixed processing bug)
# caused a residue-count mismatch (316 vs 310) against the current tpr.
# Generating directly from $TPR guarantees they can never disagree.
FRESH_PDB="complex_${SUB}_fresh.pdb"
gmx editconf -f "$TPR" -o "$FRESH_PDB" > editconf.log 2>&1
if [ $? -ne 0 ] || [ ! -s "$FRESH_PDB" ]; then
    echo "ERROR: gmx editconf failed to generate $FRESH_PDB from $TPR — see editconf.log"
    exit 1
fi

CHAIN_SCRIPT="$SLURM_SUBMIT_DIR/add_chain_ids.py"
REF_PDB="complex_${SUB}_ref.pdb"

if [ ! -f "$CHAIN_SCRIPT" ]; then
    echo "ERROR: '$CHAIN_SCRIPT' not found. Place add_chain_ids.py in the"
    echo "submission directory ($SLURM_SUBMIT_DIR)."
    exit 1
fi

"$GMXMMPBSA_PYTHON" "$CHAIN_SCRIPT" "$FRESH_PDB" "$REF_PDB" || {
    echo "ERROR: add_chain_ids.py failed on $FRESH_PDB"
    exit 1
}
if [ ! -s "$REF_PDB" ]; then
    echo "ERROR: $REF_PDB was not created or is empty"
    exit 1
fi
echo "✓ Chain-labeled reference structure: $REF_PDB (generated fresh from $TPR)"

# Sanity check: REF_PDB's atom count must match TPR exactly, since it was
# generated directly from it -- catches any future editconf/chain-id-script
# inconsistency immediately, rather than deep inside gmx_MMPBSA.
TPR_NATOMS_CHECK=$(gmx dump -s "$TPR" 2>&1 | grep -m1 "natoms" | awk '{print $3}' || true)
REF_NATOMS=$(grep -c "^ATOM\|^HETATM" "$REF_PDB" || true)
if [ -z "$TPR_NATOMS_CHECK" ] || [ -z "$REF_NATOMS" ] || [ "$TPR_NATOMS_CHECK" -ne "$REF_NATOMS" ]; then
    echo "ERROR: atom count mismatch between $TPR ($TPR_NATOMS_CHECK) and $REF_PDB ($REF_NATOMS)"
    echo "This should be impossible since REF_PDB was generated from TPR directly — investigate editconf/add_chain_ids.py"
    exit 1
fi
echo "✓ $REF_PDB atom count matches $TPR exactly: $REF_NATOMS"
echo ""

# ---- Auto-detect receptor/ligand group numbers (never hardcode) -----------
# .ndx group headers are "[ Name ]" with no number attached — the group
# number is the 0-indexed position among headers.
PROT_GRP=$(awk '
/^\[/{
    gsub(/\[|\]/,"");
    gsub(/^[ \t]+|[ \t]+$/,"");
    if ($0 == "Protein") { print idx; exit }
    idx++
}' "$NDX")
LIG_GRP=$(( $(grep -c '^\[' "$NDX") - 1 ))

if [ -z "$PROT_GRP" ] || ! [[ "$PROT_GRP" =~ ^[0-9]+$ ]] || ! [[ "$LIG_GRP" =~ ^[0-9]+$ ]]; then
    echo "ERROR: could not auto-detect valid group numbers. Groups in $NDX:"
    grep '^\[' "$NDX"
    exit 1
fi

echo "Detected groups in $NDX:"
grep '^\[' "$NDX"
echo ""
echo "Using -cg $PROT_GRP $LIG_GRP"
echo ""

# ---- Atom-count cross-check: tpr vs ndx must describe the same system -----
TPR_ATOMS=$(gmx dump -s "$TPR" 2>&1 | grep -m1 "natoms" | awk '{print $3}' || true)
NDX_ATOMS=$(grep -v '^\[' "$NDX" | tr -s ' ' '\n' | grep -E '^[0-9]+$' | sort -n | tail -1 || true)

if [ -z "$TPR_ATOMS" ] || [ -z "$NDX_ATOMS" ] || [ "$TPR_ATOMS" -ne "$NDX_ATOMS" ]; then
    echo "ERROR: atom count mismatch or undetermined (tpr=$TPR_ATOMS, ndx max=$NDX_ATOMS)"
    exit 1
fi
echo "✓ Atom counts match: $TPR_ATOMS"
echo ""

# ---- Confirm topol_proc.top has been correctly edited for this branch -----
EXPECTED=$([ "$SUB" == "DS" ] && echo "CARA" || echo "PAPS")
UNEXPECTED=$([ "$SUB" == "DS" ] && echo "PAPS" || echo "CARA")

if ! grep -qE "^${EXPECTED}[[:space:]]" topol_proc.top; then
    echo "ERROR: topol_proc.top is missing expected '$EXPECTED' molecule line for $SUB branch"
    echo "Did you run stage_mmpbsa_topologies.sh?"
    exit 1
fi
if grep -qE "^${UNEXPECTED}[[:space:]]" topol_proc.top; then
    echo "ERROR: topol_proc.top still lists '$UNEXPECTED' — wrong branch's ligand not removed"
    echo "This will cause the same atom-count mismatch error as before. Re-run staging."
    exit 1
fi
echo "✓ topol_proc.top correctly scoped to $SUB branch (has $EXPECTED, not $UNEXPECTED)"
echo ""

# ---- PAPS-specific: confirm RB->periodic dihedral fix is actually in place -
if [ "$SUB" == "PAPS" ]; then
    if grep -qE '^\s*[0-9]+\s+[0-9]+\s+[0-9]+\s+[0-9]+\s+3\s' PAPS_REDD_GMX.itp; then
        echo "ERROR: PAPS_REDD_GMX.itp still has funct=3 (RB) dihedrals."
        echo "Did you swap in the fixed itp BEFORE running stage_mmpbsa_topologies.sh?"
        exit 1
    fi
    echo "✓ PAPS_REDD_GMX.itp has no remaining funct=3 dihedrals"
    echo ""
fi

# ---- Run gmx_MMPBSA (MPI mode — validated on CCNI -- re-check once on Delta) ---
export OMP_NUM_THREADS=1

mpirun -np 40 gmx_MMPBSA MPI -O -i mmpbsa.in \
    -cs "$TPR" \
    -ci "$NDX" \
    -cg "$PROT_GRP" "$LIG_GRP" \
    -ct "$XTC" \
    -cp topol_proc.top \
    -cr "$REF_PDB" \
    -o "FINAL_RESULTS_${SUB}_${PROD}.dat" \
    -eo "FINAL_RESULTS_${SUB}_${PROD}.csv" \
    -do "FINAL_DECOMP_${SUB}_${PROD}.dat" \
    -deo "FINAL_DECOMP_${SUB}_${PROD}.csv"

STATUS=$?
echo ""
echo "=============================================="
echo "$PROD / $SUB finished with exit code $STATUS at $(date)"
echo "=============================================="
exit $STATUS
