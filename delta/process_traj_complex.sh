#!/bin/bash
#SBATCH --job-name=process_trajs
#SBATCH --output=process_trajs-%j.out
#SBATCH --error=process_trajs-%j.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=3
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=00:20:00
# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }


echo "========================================"
echo "GROMACS Trajectory Processing"
echo "Started at: $(date)"
echo "========================================"

# Loop through prod folders
for prod in prod_1 prod_2 prod_3; do

    if [ ! -d "$prod" ]; then
        echo "Skipping $prod - directory not found"
        continue
    fi

    echo ""
    echo "========================================"
    echo "Processing $prod..."
    echo "========================================"
    cd $prod

    # Check if trajectory exists
    if [ ! -f "md_0_1.xtc" ]; then
        echo "ERROR: md_0_1.xtc not found in $prod"
        cd ..
        continue
    fi

    # Create processed directory
    mkdir -p processed

    echo ""
    echo "Step 0: Building analysis.ndx (23 = Protein_Complex, 24 = Complex)..."
    rm -f analysis.ndx
    printf '1|13|14|15|16|17\nname 23 Protein_Complex\n1|13|14|15\nname 24 Complex\nq\n' | \
        gmx make_ndx -f md_0_1.tpr -o analysis.ndx
    if ! grep -q "\[ Complex \]" analysis.ndx 2>/dev/null; then
        echo "ERROR: make_ndx failed in $prod (check default group numbers)"
        cd ..
        continue
    fi

    echo ""
    echo "Step 1: Extracting Complex (protein + CS + PAPS), every 10th frame..."
    echo 24 | gmx trjconv -f md_0_1.xtc \
        -s md_0_1.tpr \
        -o processed/subset.xtc \
        -n analysis.ndx \
        -skip 10

    echo "Making Complex-only tpr to match the subset trajectory..."
    echo 24 | gmx convert-tpr -s md_0_1.tpr \
        -n analysis.ndx \
        -o processed/complex.tpr

    # From here on, processed/complex.tpr contains ONLY the Complex,
    # so group 0 (System) = Complex. No index file needed.
    echo ""
    echo "Step 2: Making molecules whole..."
    echo 0 | gmx trjconv -f processed/subset.xtc \
        -s processed/complex.tpr \
        -o processed/whole.xtc \
        -pbc mol

    echo ""
    echo "Step 3: Fixing periodic boundary jumps..."
    echo 0 | gmx trjconv -f processed/whole.xtc \
        -s processed/complex.tpr \
        -o processed/nojump.xtc \
        -pbc nojump

    echo ""
    echo "Step 4: Clustering complex (keeping protein+CS+PAPS together)..."
    echo 0 0 | gmx trjconv -f processed/nojump.xtc \
        -s processed/complex.tpr \
        -o processed/cluster.xtc \
        -pbc cluster

    echo ""
    echo "Step 5: Fitting trajectory (rot+trans)..."
    echo 0 0 | gmx trjconv -f processed/cluster.xtc \
        -s processed/complex.tpr \
        -o processed/fit.xtc \
        -fit rot+trans

    echo ""
    echo "Step 6: Creating snapshot from first frame..."
    echo 0 | gmx trjconv -f processed/fit.xtc \
        -s processed/complex.tpr \
        -dump 0 \
        -o processed/complex.pdb

    echo ""
    echo "Cleaning up intermediates..."
    rm -f processed/whole.xtc processed/nojump.xtc processed/cluster.xtc

    echo ""
    echo "Processing complete for $prod"
    echo "Processed files saved in $prod/processed/"

    cd ..
done

echo ""
echo "========================================"
echo "All trajectory processing complete!"
echo "Finished at: $(date)"
echo "========================================"
echo ""
echo "Output files in each prod_*/processed/:"
echo "  - subset.xtc      (decimated trajectory, every 10th frame)"
echo "  - fit.xtc         (final: whole -> nojump -> cluster -> fit)"
echo "  - complex.pdb     (first frame snapshot)"
echo "  - complex.tpr     (Complex-only tpr, use with fit.xtc)"
