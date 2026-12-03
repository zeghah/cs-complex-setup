#!/bin/bash
#SBATCH --job-name=md_run
#SBATCH --output=md_run-%j.out
#SBATCH --error=md_run-%j.err
#SBATCH --partition=gpuA40x4
#SBATCH --account=bews-delta-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --gpus-per-node=1
#SBATCH --gpu-bind=closest
#SBATCH --time=24:00:00
#SBATCH --export=ALL
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=END,FAIL
# Set OpenMP threads

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Error handling
set -e
set -u

# Get current directory (should be a prod_X directory)
dir=$(pwd)
script_dir=$(dirname "$dir")  # Parent directory where scripts are located
replica_name=$(basename "$dir")

echo "Starting production MD for $replica_name"
echo "Working directory: $dir"
echo "Using $SLURM_CPUS_PER_TASK OpenMP threads"

# Check if TPR file exists
if [[ ! -f "md_0_1.tpr" ]]; then
    echo "ERROR: md_0_1.tpr file not found in $dir"
    exit 1
fi

# Run production MD
echo "Starting production MD run..."

srun gmx mdrun -deffnm md_0_1 -ntomp $SLURM_CPUS_PER_TASK -v

# Check if run completed successfully
if [[ -f "md_0_1.gro" && -f "md_0_1.xtc" ]]; then
    echo "Production MD for $replica_name completed successfully"
    
    # Log completion time and basic statistics
    echo "Simulation completed at: $(date)"
    if command -v gmx &> /dev/null; then
        echo "Final step information:"
        gmx check -f md_0_1.xtc 2>/dev/null || echo "Could not analyze trajectory"
    fi
    
    # Create analysis index file for trajectory processing (NON-INTERACTIVE)
    echo "Creating analysis index file..."
    
    # Method 1: Use predefined selections (most common)
    cat > make_index_commands.txt << EOF
1
q
EOF
    
    # Create index file with non-interactive input
    gmx make_ndx -f md_0_1.gro -o analysis.ndx < make_index_commands.txt
    
    # Alternative method if you need specific groups:
    # cat > make_index_commands.txt << EOF
    # 1 | 13
    # name 19 Protein_Ligand
    # q
    # EOF
    
    # Clean up
    rm -f make_index_commands.txt
    
    # Verify trajectory was created
    if [[ -f "analysis.ndx" ]]; then
        echo "Analysis index file created successfully"
        echo ""
        echo "========================================"
        echo "PRODUCTION MD COMPLETED!"
        echo "========================================"
        echo "Replica: $replica_name"
        echo "Simulation finished at: $(date)"
        echo "Trajectory file: md_0_1.xtc"
        echo "Final structure: md_0_1.gro" 
        echo "Index file: analysis.ndx"
        echo ""
        echo "Production MD completed successfully"
        echo "Ready for manual trajectory analysis if needed"
        echo ""
        echo "To analyze trajectory, run:"
        echo "sbatch ../process_traj_auto_fixed.sh"
    else
        echo "ERROR: Failed to create analysis index file"
        exit 1
    fi
else
    echo "ERROR: Production MD failed - missing output files"
    exit 1
fi
