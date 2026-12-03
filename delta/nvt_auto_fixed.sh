#!/bin/bash

#SBATCH --job-name=NVT-%j
#SBATCH --output=NVT-%j.out
#SBATCH --error=NVT-%j.err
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

echo "Starting NVT equilibration in $(pwd)"
echo "Using $SLURM_CPUS_PER_TASK OpenMP threads"
echo "GPU: 1"
echo "Job ID: $SLURM_JOB_ID"

# Check if required files exist
if [[ ! -f "nvt.tpr" ]]; then
    echo "ERROR: nvt.tpr file not found in $(pwd)"
    exit 1
fi

# Run NVT equilibration with GPU
echo "Starting NVT equilibration..."

# Check if this is a continuation or fresh start
if [[ -f "nvt.cpt" ]]; then
    echo "Checkpoint found - continuing from nvt.cpt"
    srun gmx mdrun -deffnm nvt -ntomp $SLURM_CPUS_PER_TASK -v -cpi nvt.cpt
else
    echo "No checkpoint found - starting fresh simulation"
    srun gmx mdrun -deffnm nvt -ntomp $SLURM_CPUS_PER_TASK -v
fi

# Check if run completed successfully
echo "Checking NVT completion..."

if [[ -f "nvt.gro" ]]; then
    echo "✅ Essential output file found: nvt.gro"
    
    if [[ -f "nvt.cpt" ]]; then
        echo "✅ Checkpoint file found: nvt.cpt"
    else
        echo "⚠️  Checkpoint file nvt.cpt not found (but simulation completed)"
    fi
    
    # Additional check - look for successful completion in log
    if [[ -f "nvt.log" ]]; then
        if grep -q "Finished mdrun" nvt.log 2>/dev/null; then
            echo "✅ GROMACS reported successful completion"
        fi
    fi
    
    echo "NVT equilibration completed successfully"
    
    # Submit NPT preparation as dependent job
    echo "Submitting NPT preparation job with dependency..."
    
    if [[ -f "$script_dir/prep_npt_with_input.sh" ]]; then
        next_job_id=$(sbatch --dependency=afterok:$SLURM_JOB_ID "$script_dir/prep_npt_with_input.sh" | awk '{print $4}')
        echo "NPT preparation job submitted with ID: $next_job_id"
    else
        echo "WARNING: prep_npt_with_input.sh not found"
    fi
    
    echo ""
    echo "✅ NVT EQUILIBRATION COMPLETED SUCCESSFULLY"
else
    echo "❌ ERROR: NVT equilibration failed - missing output files"
    if [[ -f "nvt.log" ]]; then
        echo "Last 20 lines of nvt.log:"
        tail -20 nvt.log
    fi
    exit 1
fi
