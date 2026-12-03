#!/bin/bash

#SBATCH --job-name=EM-%j
#SBATCH --output=EM-%j.out
#SBATCH --error=EM-%j.err
#SBATCH --partition=gpuA40x4
#SBATCH --account=bews-delta-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus-per-node=1
#SBATCH --gpu-bind=closest
#SBATCH --mem=60G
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

echo "========================================"
echo "ENERGY MINIMIZATION"
echo "========================================"
echo "Working directory: $dir"
echo "Job ID: $SLURM_JOB_ID"
echo "Using $SLURM_CPUS_PER_TASK OpenMP threads"
echo "GPU: 1"
echo ""

# Check if required files exist
if [[ ! -f "em.tpr" ]]; then
    echo "ERROR: em.tpr not found"
    echo "Run the system preparation script first"
    exit 1
fi

# Run energy minimization with GPU
echo "Starting energy minimization..."
srun gmx mdrun -deffnm em -ntomp $SLURM_CPUS_PER_TASK -nb gpu -v

# Check if minimization completed successfully
echo ""
echo "Checking minimization completion..."

if [[ -f "em.gro" ]]; then
    echo "✅ Output file found: em.gro"
    
    # Check log file for completion
    if [[ -f "em.log" ]]; then
        if grep -q "Steepest Descents converged" em.log 2>/dev/null; then
            echo "✅ Energy minimization converged successfully"
        elif grep -q "Finished mdrun" em.log 2>/dev/null; then
            echo "✅ GROMACS reported successful completion"
        else
            echo "⚠️  Minimization completed but convergence status unclear"
            echo "Check em.log for details"
        fi
        
        # Extract final potential energy if available
        if grep -q "Potential Energy" em.log 2>/dev/null; then
            echo ""
            echo "Energy minimization statistics:"
            grep "Potential Energy" em.log | tail -1
        fi
    fi
    
    echo ""
    echo "========================================"
    echo "ENERGY MINIMIZATION COMPLETE"
    echo "========================================"
    
    # Submit NVT preparation as dependent job
    echo ""
    echo "Submitting NVT preparation job with dependency..."
    
    if [[ -f "$script_dir/prep_nvt_with_input.sh" ]]; then
        next_job_id=$(sbatch --dependency=afterok:$SLURM_JOB_ID "$script_dir/prep_nvt_with_input.sh" | awk '{print $4}')
        echo "NVT preparation job submitted with ID: $next_job_id"
        echo "Depends on current job: $SLURM_JOB_ID"
        echo ""
        echo "Workflow will continue automatically:"
        echo "  EM → NVT prep → NVT → NPT prep → NPT → MD prep → Production MD"
    else
        echo "WARNING: prep_nvt_with_input.sh not found"
        echo "You can manually submit the NVT preparation job after minimization completes"
    fi
else
    echo "❌ ERROR: Energy minimization failed - em.gro not found"
    echo ""
    echo "Checking for error details..."
    if [[ -f "em.log" ]]; then
        echo "Last 30 lines of em.log:"
        tail -30 em.log
    fi
    exit 1
fi
