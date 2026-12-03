#!/bin/bash

#SBATCH --job-name=NPT-%j
#SBATCH --output=NPT-%j.out
#SBATCH --error=NPT-%j.err
#SBATCH --partition=gpuA40x4
#SBATCH --account=bews-delta-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus-per-node=1
#SBATCH --gpu-bind=closest
#SBATCH --mem=60G
#SBATCH --time=06:00:00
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

# Get current directory
dir=$(pwd)
script_dir="$dir"

echo "Starting NPT equilibration in $(pwd)"
echo "Using $SLURM_CPUS_PER_TASK OpenMP threads"
echo "GPU: 1"
echo "Job ID: $SLURM_JOB_ID"

# Check if required files exist
if [[ ! -f "npt.tpr" ]]; then
    echo "ERROR: npt.tpr file not found in $(pwd)"
    exit 1
fi

# Run NPT equilibration with GPU
srun gmx mdrun -deffnm npt -ntomp $SLURM_CPUS_PER_TASK -v

# Check if run completed successfully
echo "Checking NPT completion..."
if [[ -f "npt.gro" && -f "npt.cpt" ]]; then
    echo "✅ Output files found: npt.gro, npt.cpt"
    
    # Additional check - look for successful completion in log
    if grep -q "Finished mdrun" npt.log 2>/dev/null; then
        echo "✅ GROMACS reported successful completion"
    fi
    
    echo "NPT equilibration completed successfully"
    
    # Submit production MD preparation as dependent job
    echo "Submitting production MD preparation job with dependency..."
    if [[ -f "$script_dir/prep_md_with_input.sh" ]]; then
        next_job_id=$(sbatch --dependency=afterok:$SLURM_JOB_ID "$script_dir/prep_md_with_input.sh" | awk '{print $4}')
        echo "Production MD preparation job submitted with ID: $next_job_id (depends on job $SLURM_JOB_ID)"
    else
        echo "WARNING: prep_md_with_input.sh not found, cannot auto-submit next job"
    fi
else
    echo "ERROR: NPT equilibration failed - missing output files"
    exit 1
fi
