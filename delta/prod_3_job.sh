#!/bin/bash
# md_job_single.sh - Single 6-hour MD run (no resubmission)

#SBATCH --job-name=prod_3
#SBATCH --output=prod_3-%j.out
#SBATCH --error=prod_3-%j.err
#SBATCH --partition=gpuA40x4
#SBATCH --account=bews-delta-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus-per-node=1
#SBATCH --gpu-bind=closest
#SBATCH --mem=60G
#SBATCH --time=24:00:00
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=FAIL

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

set -e
set -u

PROD_DIR="${PROD_DIR:-${SLURM_SUBMIT_DIR}/prod_3}"

echo "========================================"
echo "MD Run - $(basename $PROD_DIR)"
echo "========================================"
echo "Job ID: $SLURM_JOB_ID"
echo "Start: $(date)"
echo ""

cd "$PROD_DIR"

# Check if complete

# Run MD
cd "$PROD_DIR"

GPU="-nb gpu -bonded gpu -pme gpu -update gpu"

if [[ -f md_0_2.tpr ]]; then
    if [[ -f md_0_2.cpt ]]; then
        echo "Resuming md_0_2 from checkpoint..."
        srun gmx mdrun -deffnm md_0_2 -ntomp $SLURM_CPUS_PER_TASK -v -maxh 23.8 \
            -cpi md_0_2.cpt $GPU
    else
        echo "Starting md_0_2 (continuation from md_0_1.cpt state)..."
        srun gmx mdrun -deffnm md_0_2 -ntomp $SLURM_CPUS_PER_TASK -v -maxh 23.8 $GPU
    fi
elif [[ -f md_0_1.cpt ]]; then
    echo "Resuming md_0_1 from checkpoint..."
    srun gmx mdrun -deffnm md_0_1 -ntomp $SLURM_CPUS_PER_TASK -v -maxh 23.8 \
        -cpi md_0_1.cpt $GPU
else
    echo "Starting md_0_1 fresh..."
    srun gmx mdrun -deffnm md_0_1 -ntomp $SLURM_CPUS_PER_TASK -v -maxh 23.8 $GPU
fi
# Mark completion if done
if [[ -f "md_0_1.gro" ]]; then
    echo "COMPLETE" > .md_complete
    
    cat > make_index_commands.txt << EOF
1
q
EOF
    gmx make_ndx -f md_0_1.gro -o analysis.ndx < make_index_commands.txt 2>/dev/null
    rm -f make_index_commands.txt
fi

echo "Finished: $(date)"
