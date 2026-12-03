#!/bin/bash

#SBATCH --job-name=prepNVT-%j
#SBATCH --output=prepNVT-%j.out
#SBATCH --error=prepNVT-%j.err
#SBATCH --partition=cpu
#SBATCH --account=bews-delta-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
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

echo "Preparing NVT equilibration..."
echo "Working directory: $dir"
echo "Input directory: $inputs"
echo "Job ID: $SLURM_JOB_ID"

# Check if required files exist
required_files=("em.gro" "topol_ions.top" "index.ndx" "$inputs/nvt.mdp")
for file in "${required_files[@]}"; do
    if [[ ! -f "$file" ]]; then
        echo "ERROR: Required file $file not found"
        if [[ "$file" == "$inputs/nvt.mdp" ]]; then
            echo "Make sure you have nvt.mdp in your input/ directory"
        else
            echo "Make sure system preparation completed successfully"
        fi
        exit 1
    fi
done

# Copy NVT parameters
cp "$inputs/nvt.mdp" .

# Generate NVT TPR file
echo "Generating NVT TPR file..."
srun gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol_ions.top -o nvt.tpr -n index.ndx

# Verify TPR file was created and submit NVT job with dependency
if [[ -f "nvt.tpr" ]]; then
    echo "NVT preparation completed successfully"
    
    # Submit NVT equilibration as dependent job
    echo "Submitting NVT equilibration job with dependency..."
    if [[ -f "$script_dir/nvt_auto_fixed.sh" ]]; then
        next_job_id=$(sbatch --dependency=afterok:$SLURM_JOB_ID "$script_dir/nvt_auto_fixed.sh" | awk '{print $4}')
        echo "NVT equilibration job submitted with ID: $next_job_id (depends on job $SLURM_JOB_ID)"
        echo "Automated workflow started!"
    else
        echo "WARNING: nvt_auto_fixed.sh not found, cannot auto-submit next job"
    fi
else
    echo "ERROR: Failed to generate nvt.tpr file"
    exit 1
fi
