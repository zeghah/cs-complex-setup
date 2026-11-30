# find_python.sh -- sourced by setup_complex.sh and batch_setup.sh.
# Sets PYBIN to an interpreter that has numpy and networkx.
# Honours $PYTHON, $CONDA_ENV, then probes conda envs and the usual paths.
_probe(){ "$1" -c 'import numpy, networkx' >/dev/null 2>&1; }
PYBIN=""; _REPORT=""
_CANDS=()
[[ -n "${PYTHON:-}" ]] && _CANDS+=("$PYTHON")
if [[ -n "${CONDA_ENV:-}" ]]; then
  _CB=$(conda info --base 2>/dev/null || echo "")
  if [[ -z "$_CB" ]]; then echo "ERROR: --conda-env given but conda not on PATH" >&2; return 1 2>/dev/null || exit 1; fi
  if [[ "$CONDA_ENV" == base ]]; then _CE="$_CB"; else _CE="$_CB/envs/$CONDA_ENV"; fi
  if [[ ! -x "$_CE/bin/python" ]]; then
    echo "ERROR: no python in conda env '$CONDA_ENV' ($_CE/bin/python)" >&2
    conda env list >&2; return 1 2>/dev/null || exit 1
  fi
  _CANDS=("$_CE/bin/python")
else
  _CANDS+=(python3 python)
  _CB=$(conda info --base 2>/dev/null || echo "")
  [[ -n "$_CB" ]] && _CANDS+=("$_CB/bin/python3" "$_CB/bin/python")
  if [[ -n "$_CB" && -d "$_CB/envs" ]]; then
    for _e in "$_CB"/envs/*/bin/python; do [[ -x "$_e" ]] && _CANDS+=("$_e"); done
  fi
  for _c in "$HOME/anaconda3" "$HOME/opt/anaconda3" "$HOME/miniconda3" \
            "$HOME/mambaforge" "$HOME/miniforge3" /opt/anaconda3 /opt/homebrew /usr/local; do
    _CANDS+=("$_c/bin/python3")
  done
fi
for _c in "${_CANDS[@]}"; do
  command -v "$_c" >/dev/null 2>&1 || [[ -x "$_c" ]] || continue
  _real=$(command -v "$_c" 2>/dev/null || echo "$_c")
  case " $_REPORT " in *" $_real "*) continue;; esac
  _REPORT="$_REPORT $_real"
  if _probe "$_c"; then PYBIN="$_c"; break; fi
done
if [[ -z "$PYBIN" ]]; then
  echo "ERROR: no python with both numpy and networkx was found." >&2
  echo "" >&2; echo "Interpreters probed:" >&2
  for _real in $_REPORT; do
    _lack=$("$_real" -c 'import sys
m=[]
for x in ("numpy","networkx"):
    try: __import__(x)
    except ImportError: m.append(x)
print(" ".join(m) if m else "OK")' 2>/dev/null || echo "(cannot run)")
    printf '  %-45s missing: %s\n' "$_real" "$_lack" >&2
  done
  echo "" >&2
  echo "  conda install -n base -c conda-forge networkx" >&2
  echo "  # then re-run with --conda-env base, or set PYTHON=/path/to/python" >&2
  return 1 2>/dev/null || exit 1
fi
