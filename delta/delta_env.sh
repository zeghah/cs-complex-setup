#!/bin/bash
###############################################################################
#  delta_env.sh -- shared environment for every NCSA Delta job script here.
#  Replaces the RPI/CCNI "module use ... gcc/15 ... barn/gromacs-2024.3" block.
#
#  Every job script looks for this file in (first hit wins):
#     $DELTA_ENV, $SLURM_SUBMIT_DIR, $SLURM_SUBMIT_DIR/.., $HOME
#  Easiest: copy it to $HOME once:   cp delta_env.sh ~/
#
#  Check what Delta offers first:    module spider gromacs
###############################################################################

# ---- EDIT THESE ------------------------------------------------------------
DELTA_PROJECT="${DELTA_PROJECT:-bews}"            # allocation code (account = <code>-delta-gpu / -cpu)
GMX_MODULE="${GMX_MODULE:-gromacs/2025.2}"        # Delta-provided GROMACS module
GMX_BIN_DIR="${GMX_BIN_DIR:-}"                    # OR: your own build, e.g. /projects/bews/$USER/software/gromacs-2024.3/build/bin
                                                  #     (if set, the module is NOT loaded)
CONDA_SH="${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}"   # for gmx_MMPBSA scripts
# ----------------------------------------------------------------------------

# Lmod/conda scripts reference unset variables -> relax nounset while loading
case $- in *u*) _DELTA_HAD_U=1 ;; *) _DELTA_HAD_U=0 ;; esac
set +u

if [ -n "$GMX_BIN_DIR" ]; then
    export PATH="$GMX_BIN_DIR:$PATH"
else
    module load "$GMX_MODULE" || echo "WARNING: 'module load $GMX_MODULE' failed -- run 'module spider gromacs' and edit delta_env.sh"
fi

# Some Delta builds only ship gmx_mpi. Every script here calls 'gmx', so give
# it a 'gmx' name (a single-rank gmx_mpi behaves like gmx; works under srun too).
if ! command -v gmx >/dev/null 2>&1 && command -v gmx_mpi >/dev/null 2>&1; then
    _shim="$HOME/.gmx_shim"
    mkdir -p "$_shim"
    ln -sf "$(command -v gmx_mpi)" "$_shim/gmx"
    export PATH="$_shim:$PATH"
fi

[ "$_DELTA_HAD_U" = 1 ] && set -u
unset _DELTA_HAD_U

if ! command -v gmx >/dev/null 2>&1; then
    echo "ERROR: no gmx/gmx_mpi on PATH after delta_env.sh"
    return 1 2>/dev/null || exit 1
fi

# Report the build once per job so a CPU-only module is obvious in the .out
if [ -n "${SLURM_JOB_ID:-}" ]; then
    echo "GROMACS: $(command -v gmx)"
    gmx --version 2>/dev/null | grep -E "GROMACS version|GPU support|MPI library" | sed 's/^/  /'
fi
