#!/bin/bash

#SBATCH --job-name=prepNPT-%j
#SBATCH --output=prepNPT-%j.out
#SBATCH --error=prepNPT-%j.err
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

echo "Preparing NPT equilibration..."
echo "Working directory: $dir"
echo "Input directory: $inputs"
echo "Job ID: $SLURM_JOB_ID"

# Check if required files exist
required_files=("nvt.gro" "nvt.cpt" "topol_ions.top" "index.ndx" "$inputs/npt.mdp")
for file in "${required_files[@]}"; do
    if [[ ! -f "$file" ]]; then
        echo "ERROR: Required file $file not found"
        if [[ "$file" == "nvt.gro" || "$file" == "nvt.cpt" ]]; then
            echo "Run NVT equilibration first"
        elif [[ "$file" == "$inputs/npt.mdp" ]]; then
            echo "Make sure you have npt.mdp in your input/ directory"
        fi
        exit 1
    fi
done

# Copy NPT parameters
cp "$inputs/npt.mdp" .

# Generate NPT TPR file
echo "Generating NPT TPR file..."
srun gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_ions.top -o npt.tpr -n index.ndx

# Verify TPR file was created and submit NPT job with dependency
if [[ -f "npt.tpr" ]]; then
    echo "NPT preparation completed successfully"
    
    # Submit NPT equilibration as dependent job
    echo "Submitting NPT equilibration job with dependency..."
    if [[ -f "$script_dir/npt_auto_fixed.sh" ]]; then
        next_job_id=$(sbatch --dependency=afterok:$SLURM_JOB_ID "$script_dir/npt_auto_fixed.sh" | awk '{print $4}')
        echo "NPT equilibration job submitted with ID: $next_job_id (depends on job $SLURM_JOB_ID)"
    else
        echo "WARNING: npt_auto_fixed.sh not found, cannot auto-submit next job"
    fi
else
    echo "ERROR: Failed to generate npt.tpr file"
    exit 1
fi
