#!/bin/bash
# install.sh -- one-time setup. Creates the conda environment, makes the
# scripts executable, locates the CHARMM36 force field, and self-tests.
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
echo "=== CS complex setup pipeline: install ==="

# 1. conda environment
if ! command -v conda >/dev/null; then
  echo "ERROR: conda not found. Install miniconda/anaconda first:" >&2
  echo "  https://docs.conda.io/en/latest/miniconda.html" >&2
  exit 1
fi
if conda env list | awk '{print $1}' | grep -qx cs-setup; then
  echo "[1/4] conda env 'cs-setup' already exists"
else
  echo "[1/4] creating conda env 'cs-setup' ..."
  conda env create -f environment.yml || { echo "ERROR: env create failed" >&2; exit 1; }
fi

# 2. executables
echo "[2/4] chmod +x"
chmod +x ./*.sh 2>/dev/null || true
for s in ./*.sh; do [[ -x "$s" ]] || echo "      WARNING: $s is still not executable" >&2; done

# 3. force field
FF=charmm36-jul2022.ff
if [[ -d $FF ]]; then
  echo "[3/4] $FF already present"
else
  FOUND=""
  for d in ../*_Setup/$FF ../*/$FF ../../*/$FF; do
    [[ -d $d ]] && FOUND=$d && break
  done
  if [[ -n "$FOUND" ]]; then
    cp -r "$FOUND" . && echo "[3/4] copied $FF from $FOUND"
  else
    echo "[3/4] $FF NOT FOUND."
    echo "      Copy it into this directory from an existing setup, or download"
    echo "      the CHARMM36 GROMACS port from the Lemkul lab:"
    echo "        http://mackerell.umaryland.edu/charmm_ff.shtml#gromacs"
    echo "      Alternatively set GMXLIB to a directory that contains it."
  fi
fi

# 4. self-test
echo "[4/4] self-test"
if conda run -n cs-setup python -c 'import numpy, networkx' 2>/dev/null; then
  echo "      python deps OK"
else
  echo "      ERROR: numpy/networkx missing in cs-setup" >&2; exit 1
fi
command -v gmx >/dev/null && echo "      gmx: $(command -v gmx)" \
  || echo "      NOTE: gmx not on PATH - needed for the GROMACS steps, not for remapping"

cat <<'EOM'

Install done. Next:

  conda activate cs-setup
  ./run_tests.sh                       # verify against the bundled structures
  ./setup_complex.sh <complex.pdb> <SUBSTRATE> --ter 0 1

Substrates available:
EOM
ls templates | sed 's/^/  /'
