#!/bin/bash

#SBATCH --job-name=prepMD-%j
#SBATCH --output=prepMD-%j.out
#SBATCH --error=prepMD-%j.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --export=ALL
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=BEGIN,END,FAIL

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }


# Set OpenMP threads
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Error handling
set -e
set -u

# Get directories
dir=$(pwd)
script_dir="$dir"
inputs="$dir/input"

echo "Preparing production MD runs..."
echo "Working directory: $dir"
echo "Input directory: $inputs"
echo "Job ID: $SLURM_JOB_ID"

# Check if required files exist
required_files=("npt.gro" "topol_ions.top" "index.ndx" "$inputs/md_300.mdp")
for file in "${required_files[@]}"; do
    if [[ ! -f "$file" ]]; then
        echo "ERROR: Required file $file not found"
        if [[ "$file" == "$inputs/md_300.mdp" ]]; then
            echo "Make sure you have md_300.mdp in your input/ directory"
        fi
        exit 1
    fi
done

# Create production directories and prepare TPR files
for j in 1 2 3; do
    prod_dir="$dir/prod_$j"
    
    echo "Setting up production run $j in $prod_dir"
    
    # Create directory
    mkdir -p "$prod_dir"
    cd "$prod_dir"
    
    # Copy required files
    cp "$inputs/md_300.mdp" .
    cp "$dir/npt.gro" .
    cp "$dir/topol_ions.top" .
    cp "$dir/index.ndx" .
    cp "$dir"/*.itp . 2>/dev/null || true
    
    # Copy force field if it exists
    if [[ -d "$dir/charmm36-jul2022.ff" ]]; then
        cp -r "$dir/charmm36-jul2022.ff" .
    fi
    
    # Generate TPR file with different random seeds for each replica
    sed "s/gen_seed.*/gen_seed = $((1000 + j))/g" md_300.mdp > md_300_replica.mdp
    
    echo "Generating TPR file for replica $j"
    srun gmx grompp -f md_300_replica.mdp -c npt.gro -p topol_ions.top -o md_0_1.tpr -n index.ndx
    
    if [[ ! -f "md_0_1.tpr" ]]; then
        echo "ERROR: Failed to generate TPR file for replica $j"
        exit 1
    fi
    
    echo "Successfully prepared replica $j"
    cd "$dir"
done

echo "All production runs prepared successfully"

# Submit all production MD jobs as dependent jobs
echo ""
echo "========================================"
echo "SUBMITTING PRODUCTION MD JOBS"
echo "========================================"
echo "Submitting production MD jobs for all replicas with dependency..."
if [[ -f "$script_dir/md_auto_fixed.sh" ]]; then
    job_ids=()
    for j in 1 2 3; do
        cd "$dir/prod_$j"
        # Submit with dependency on this preparation job
        job_id=$(sbatch --dependency=afterok:$SLURM_JOB_ID "$script_dir/md_auto_fixed.sh" | awk '{print $4}')
        job_ids+=("$job_id")
        echo "Submitted production MD job $job_id for replica $j"
        cd "$dir"
    done
    echo ""
    echo "All production MD jobs submitted: ${job_ids[*]}"
    echo "These jobs will run in parallel once equilibration completes"
    echo ""
    echo "========================================"
    echo "FULL WORKFLOW SUBMITTED!"
    echo "========================================"
    echo "Monitor with: squeue -u $USER"
    echo "Production MD will run for ~24-72 hours"
    echo "Final results in: prod_1/, prod_2/, prod_3/"
else
    echo "WARNING: md_auto_fixed.sh not found, cannot auto-submit production jobs"
fi
