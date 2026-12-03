# Delta versions of the GROMACS workflow

Same filenames as the CCNI scripts one folder up, so the auto-chaining
(EM -> NVT -> NPT -> MD) keeps working. Use these on Delta, the originals on AiMOS.

## One-time setup on Delta
1. `module spider gromacs` -> confirm the module name/version and that it is a GPU (CUDA) build.
2. Edit `delta_env.sh` (GROMACS module or your own build path, conda path for gmx_MMPBSA), then `cp delta_env.sh ~/`.
3. If your allocation is not `bews`, replace `bews-delta-gpu` / `bews-delta-cpu` in every script:
   `sed -i 's/bews-delta-/NEWCODE-delta-/' *.sh`   (check yours with `accounts`).

## What changed vs. CCNI
- Partition `dcs-2024` -> `gpuA40x4` (GPU jobs, half the SU charge of A100) or `cpu` (analysis, processing, MMPBSA); `--account` added.
- `--gres=gpu:N` -> `--gpus-per-node=N --gpu-bind=closest`; 16 cores + 60G per GPU (Delta 4-GPU nodes = 64 cores / ~256 GB).
- RPI `module use ... gcc/15 ... barn/gromacs-2024.3` block -> `source delta_env.sh`.
- Removed `-ntmpi N` / `-gpu_id 0` (break on MPI builds; one rank per GPU is right here).
- Production chunks 6 h -> 24 h (`-maxh 23.8`), so ~4x fewer resubmissions. Delta max is 48 h.
- `md_auto_fixed.sh`: 2 GPUs/40 cores -> 1 GPU/16 cores.
- `prod_N_job.sh`: hard-coded AiMOS scratch path -> `$SLURM_SUBMIT_DIR/prod_N` (or set `PROD_DIR`).
- `launch_extend.sh`: now resubmits itself (it pointed at a non-existent `md_job_parallel.sh`).
- gmx_MMPBSA scripts: conda path from `delta_env.sh`.

To use A100s instead: `sed -i 's/gpuA40x4/gpuA100x4/' *.sh`.
