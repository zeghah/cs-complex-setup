#!/bin/bash
# launch_extend.sh - Parallel 3-replica MD extension with auto-tpr-extend and resubmission
#SBATCH --job-name=c2st_extend
#SBATCH --output=c2st_extend-%j.out
#SBATCH --error=c2st_extend-%j.err
#SBATCH --partition=gpuA40x4
#SBATCH --account=bews-delta-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=3
#SBATCH --cpus-per-task=16
#SBATCH --gpus-per-node=3
#SBATCH --gpu-bind=closest
#SBATCH --mem=180G
#SBATCH --time=24:00:00
#SBATCH --mail-user=zeghah@rpi.edu
#SBATCH --mail-type=FAIL

# ---- NCSA Delta environment (GROMACS etc.) -- see delta_env.sh ------------
for _e in "${DELTA_ENV:-}" "${SLURM_SUBMIT_DIR:-$PWD}/delta_env.sh" "${SLURM_SUBMIT_DIR:-$PWD}/../delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then source "$_e"; break; fi
done
command -v gmx >/dev/null 2>&1 || { echo "ERROR: delta_env.sh not found / gmx not loaded"; exit 1; }
export OMP_NUM_THREADS=16

BASE_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
SCRIPT="$BASE_DIR/launch_extend.sh"   # $0 points to Slurm's spool copy; resubmit the real file
PROD_DIRS=(prod_1 prod_2 prod_3)
TOTAL_PS=200000    # TOTAL simulation length wanted, in ps (200000 ps = 200 ns). Set this.

cd "$BASE_DIR" || exit 1

# Step counts from tpr / checkpoint
tpr_steps() { gmx dump -s "$1" 2>/dev/null | awk '/^ *nsteps/{print $3; exit}'; }
cpt_steps() { gmx dump -cp "$1" 2>/dev/null | awk '/^ *step = /{print $3; exit}'; }

echo "========================================"
echo "MD Run - parallel replicas"
echo "Job ID: $SLURM_JOB_ID"
echo "Start: $(date)"
echo "========================================"

for i in "${!PROD_DIRS[@]}"; do
    dir="${PROD_DIRS[$i]}"
    (
        cd "$BASE_DIR/$dir" || exit 1

        if [[ ! -f md_0_1.tpr ]]; then
            echo "[$dir] ERROR: md_0_1.tpr missing, skipping."
            exit 1
        fi

        # --- Extend tpr to TOTAL_PS (idempotent: -until sets an absolute end time,
        #     so re-running never extends twice). Only replaces tpr if convert-tpr succeeds.
        gmx convert-tpr -s md_0_1.tpr -until $TOTAL_PS -o md_0_1_extended.tpr \
            && mv md_0_1_extended.tpr md_0_1.tpr \
            || { echo "[$dir] ERROR: convert-tpr failed, tpr left unchanged."; exit 1; }

        target=$(tpr_steps md_0_1.tpr)
        done_steps=$( [[ -f md_0_1.cpt ]] && cpt_steps md_0_1.cpt || echo 0 )
        echo "[$dir] target=$target steps, checkpoint=$done_steps steps"

        if [[ -n "$target" && "$done_steps" -ge "$target" ]]; then
            echo "[$dir] already complete, skipping."
            echo "COMPLETE" > .md_complete
            exit 0
        fi
        rm -f .md_complete

        echo "--- Starting $dir on GPU $i ---"
        CPI=""; [[ -f md_0_1.cpt ]] && CPI="-cpi md_0_1.cpt"
        srun --exclusive -n1 -c16 --gpus=1 \
            gmx mdrun -deffnm md_0_1 -ntomp 16 -v $CPI -maxh 23.8 \
            -nb gpu -bonded gpu -pme gpu -update gpu

        # Completion = checkpoint reached target (md_0_1.gro existing is NOT proof:
        # it's left over from the earlier run and is also written on -maxh stops)
        done_steps=$(cpt_steps md_0_1.cpt)
        if [[ -n "$target" && "$done_steps" -ge "$target" ]]; then
            echo "COMPLETE" > .md_complete
            printf "1\nq\n" | gmx make_ndx -f md_0_1.gro -o analysis.ndx 2>/dev/null
        fi
        echo "--- Finished $dir ($done_steps / $target steps): $(date) ---"
    ) &
done

wait

# Check whether all replicas are done
ALL_DONE=true
for dir in "${PROD_DIRS[@]}"; do
    [[ -f "$BASE_DIR/$dir/.md_complete" ]] || ALL_DONE=false
done

if [[ "$ALL_DONE" == false ]]; then
    echo "Not all replicas complete, resubmitting..."
    sbatch --dependency=afterany:$SLURM_JOB_ID "$SCRIPT"
else
    echo "All replicas complete."
fi

echo "Job finished: $(date)"
