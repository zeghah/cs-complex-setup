#!/bin/bash
# =============================================================================
# setup_complex.sh -- docked/predicted complex  ->  energy-minimisation-ready
#                     GROMACS system, in one command.
#
#   ./setup_complex.sh <complex.pdb> <SUBSTRATE> [options]
#
#   <complex.pdb>  protein + PAPS + GAG in one file (AF2 / Vina-Carb output)
#   <SUBSTRATE>    a directory name under pipeline/templates/
#
# Options
#   --outdir DIR     where to build the system (default: a new
#                    <complex basename>_setup folder next to pipeline/, i.e.
#                    inside SimulationSetups/)
#   --ff NAME        force field directory name, no .ff (default: charmm36-jul2022)
#   --water MODEL    water model (default: tip3p)
#   --salt NaCl|MgCl2  (default: NaCl)
#   --conc M         salt concentration (default: 0.15)
#   --ter N C        pdb2gmx -ter answers for N- and C-terminus (default: not used)
#   --maxwarn N      grompp -maxwarn (default: 0; the script reports warnings)
#   --conda-env NAME conda environment whose python to use (e.g. base)
#   --no-paps        complex has no PAPS
#   --stop-after STEP  one of: remap, topol, box, solvate, ions, em
# =============================================================================
set -euo pipefail

PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[[ $# -ge 2 ]] || { sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

COMPLEX=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); SUB=$2; shift 2
OUTDIR=""; FF=charmm36-jul2022; WATER=tip3p; SALT=NaCl; CONC=0.15
TER=""; MAXWARN=0; PAPS=1; STOP=""; CONDA_ENV=""
while [[ $# -gt 0 ]]; do case $1 in
  --outdir) OUTDIR=$2; shift 2;;
  --ff) FF=$2; shift 2;;
  --water) WATER=$2; shift 2;;
  --salt) SALT=$2; shift 2;;
  --conc) CONC=$2; shift 2;;
  --ter) TER="$2 $3"; shift 3;;
  --maxwarn) MAXWARN=$2; shift 2;;
  --conda-env) CONDA_ENV=$2; shift 2;;
  --no-paps) PAPS=0; shift;;
  --stop-after) STOP=$2; shift 2;;
  *) echo "unknown option: $1" >&2; exit 1;;
esac; done

TPL="$PIPE/templates/$SUB"
[[ -f "$COMPLEX" ]] || { echo "ERROR: no such file: $COMPLEX" >&2; exit 1; }
[[ -d "$TPL" ]] || { echo "ERROR: no template '$SUB'. Available:" >&2
                     ls "$PIPE/templates" >&2; exit 1; }
command -v gmx >/dev/null || { echo "ERROR: gmx not on PATH" >&2; exit 1; }
# ---- find a python that has numpy + networkx --------------------------------
probe(){ "$1" -c 'import numpy, networkx' >/dev/null 2>&1; }
CANDS=()
[[ -n "${PYTHON:-}" ]] && CANDS+=("$PYTHON")
[[ -n "${PY:-}" ]] && CANDS+=("$PY")
# an explicitly requested conda environment wins
if [[ -n "$CONDA_ENV" ]]; then
  CB=$(conda info --base 2>/dev/null || echo "")
  if [[ -z "$CB" ]]; then
    echo "ERROR: --conda-env given but 'conda' is not on PATH" >&2; exit 1
  fi
  if [[ "$CONDA_ENV" == base ]]; then CE="$CB"; else CE="$CB/envs/$CONDA_ENV"; fi
  if [[ ! -x "$CE/bin/python" ]]; then
    echo "ERROR: no python in conda env '$CONDA_ENV' ($CE/bin/python)" >&2
    echo "Available environments:" >&2; conda env list >&2; exit 1
  fi
  CANDS=("$CE/bin/python")
else
  CANDS+=(python3 python)
  # every conda env we can see, base first
  CB=$(conda info --base 2>/dev/null || echo "")
  [[ -n "$CB" ]] && CANDS+=("$CB/bin/python3" "$CB/bin/python")
  if [[ -n "$CB" && -d "$CB/envs" ]]; then
    for e in "$CB"/envs/*/bin/python; do [[ -x "$e" ]] && CANDS+=("$e"); done
  fi
fi
[[ -n "${CONDA_PREFIX:-}" ]] && CANDS+=("$CONDA_PREFIX/bin/python3" "$CONDA_PREFIX/bin/python")
for c in "$HOME/anaconda3" "$HOME/opt/anaconda3" "$HOME/miniconda3" \
         "$HOME/mambaforge" "$HOME/miniforge3" /opt/homebrew /usr/local; do
  CANDS+=("$c/bin/python3")
done
PYBIN=""
REPORT=""
for c in "${CANDS[@]}"; do
  command -v "$c" >/dev/null 2>&1 || [[ -x "$c" ]] || continue
  real=$(command -v "$c" 2>/dev/null || echo "$c")
  case " $REPORT " in *" $real "*) continue;; esac
  REPORT="$REPORT $real"
  if probe "$c"; then PYBIN="$c"; break; fi
done
if [[ -z "$PYBIN" ]]; then
  echo "ERROR: no python with both numpy and networkx was found." >&2
  echo "" >&2
  echo "Interpreters probed:" >&2
  for real in $REPORT; do
    lack=$("$real" - <<'PY' 2>/dev/null || echo "(cannot run)"
m=[]
for x in ("numpy","networkx"):
    try: __import__(x)
    except ImportError: m.append(x)
print(" ".join(m) if m else "OK")
PY
)
    printf '  %-45s missing: %s\n' "$real" "$lack" >&2
  done
  echo "" >&2
  if [[ -n "$CONDA_ENV" ]]; then
    echo "You asked for conda env '$CONDA_ENV'. Install there with:" >&2
    echo "  conda install -n $CONDA_ENV -c conda-forge networkx numpy" >&2
    exit 1
  fi
  echo "Install into one of them, e.g.:" >&2
  echo "  python3 -m pip install --user networkx" >&2
  echo "  conda install -n base -c conda-forge networkx   # if you use conda" >&2
  echo "" >&2
  echo "Then re-run with:  ./setup_complex.sh ... --conda-env base" >&2
  echo "" >&2
  echo "Or point the script at an interpreter that already has them:" >&2
  echo "  PYTHON=/path/to/python ./setup_complex.sh ..." >&2
  exit 1
fi

[[ -d "$PIPE/$FF.ff" || -d "$FF.ff" ]] || echo "NOTE: $FF.ff not found in pipeline/ or cwd; relying on GMXLIB"

# default: a sibling of pipeline/, i.e. alongside your existing *_Setup folders,
# regardless of which directory you happen to run this from
[[ -n "$OUTDIR" ]] || OUTDIR="$(dirname "$PIPE")/$(basename "${COMPLEX%.pdb}")_setup"
if [[ -d "$OUTDIR" ]]; then
  echo "NOTE: $OUTDIR already exists; files in it may be overwritten" >&2
fi
mkdir -p "$OUTDIR"; cd "$OUTDIR"
OUTDIR="$(pwd)"
LOG=setup.log; : > $LOG
say(){ echo "" | tee -a $LOG; echo "=== $* ===" | tee -a $LOG; }
run(){ echo "+ $*" >>$LOG; "$@" >>$LOG 2>&1; }

say "setup_complex.sh  $(date)"
{ echo "complex   : $COMPLEX"
  echo "substrate : $SUB"
  echo "force field: $FF.ff   water: $WATER   salt: $SALT @ ${CONC}M"
  echo "python    : $(command -v "$PYBIN" 2>/dev/null || echo "$PYBIN")"
  echo "gmx       : $(command -v gmx)"; } | tee -a $LOG

# ---- stage force field and topologies locally -------------------------------
for d in "$PIPE/$FF.ff" "../$FF.ff"; do
  [[ -d $d && ! -d $FF.ff ]] && cp -r "$d" . && break
done
cp "$TPL/CARA.itp" .
"$PYBIN" "$PIPE/strip_posres.py" CARA.itp 2>&1 | tee -a $LOG
[[ $PAPS -eq 1 ]] && cp "$PIPE/templates/PAPS/PAPS_REDD_GMX.itp" .

# ---- 1. split ---------------------------------------------------------------
say "1. splitting complex"
"$PYBIN" "$PIPE/split_complex.py" "$COMPLEX" -o protein.pdb 2>&1 | tee -a $LOG

# ---- 2. remap ligands onto their topologies ---------------------------------
say "2. remapping GAG onto $SUB"
"$PYBIN" "$PIPE/remap_gag.py" "$TPL/template.pdb" "$COMPLEX" \
        -o GAG_CHARMM.pdb --chain C --segid CARA 2>&1 | tee -a $LOG
if [[ $PAPS -eq 1 ]]; then
  say "2b. remapping PAPS"
  "$PYBIN" "$PIPE/remap_gag.py" --select phospho \
          "$PIPE/templates/PAPS/template.pdb" "$COMPLEX" \
          -o PAPS_remapped.pdb --chain B --segid PAPS 2>&1 | tee -a $LOG
fi
[[ "$STOP" == remap ]] && { echo "stopped after remap"; exit 0; }

# ---- 3. protein topology ----------------------------------------------------
say "3. pdb2gmx"
if [[ -n "$TER" ]]; then
  NCH=$(awk '/^ATOM/{print substr($0,22,1)}' protein.pdb | sort -u | grep -c . || echo 1)
  for ((i=0;i<NCH;i++)); do echo "$TER" | tr ' ' '\n'; done > ter.in
  run gmx pdb2gmx -f protein.pdb -o protein.gro -p topol.top -i posre.itp \
       -ff "$FF" -water "$WATER" -ignh -ter < ter.in
else
  run gmx pdb2gmx -f protein.pdb -o protein.gro -p topol.top -i posre.itp \
       -ff "$FF" -water "$WATER" -ignh
fi
grep -c . protein.gro >/dev/null
echo "protein.gro: $(sed -n 2p protein.gro | tr -d ' ') atoms" | tee -a $LOG

# ---- 4. ligand coordinates --------------------------------------------------
say "4. ligand coordinates"
run gmx editconf -f GAG_CHARMM.pdb -o GAG.gro
MOLS=()
if [[ $PAPS -eq 1 ]]; then
  run gmx editconf -f PAPS_remapped.pdb -o PAPS.gro
  MOLS=(PAPS.gro GAG.gro)
else
  MOLS=(GAG.gro)
fi

# ---- 5. merge ---------------------------------------------------------------
say "5. merging coordinates"
"$PYBIN" "$PIPE/merge_gro.py" protein.gro "${MOLS[@]}" -o combo.gro 2>&1 | tee -a $LOG

# ---- 6. topology ------------------------------------------------------------
say "6. patching topol.top"
cp topol.top topol_backup.top
if [[ $PAPS -eq 1 ]]; then
  "$PYBIN" "$PIPE/patch_topol.py" topol.top \
    --itp PAPS_REDD_GMX.itp CARA.itp --mols PAPS 1 CARA 1 2>&1 | tee -a $LOG
else
  "$PYBIN" "$PIPE/patch_topol.py" topol.top --itp CARA.itp --mols CARA 1 2>&1 | tee -a $LOG
fi
[[ "$STOP" == topol ]] && { echo "stopped after topol"; exit 0; }

# ---- 7. box, solvate, ions --------------------------------------------------
say "7. box"
run gmx editconf -f combo.gro -o box.gro -bt cubic -d 1.0 -c
[[ "$STOP" == box ]] && { echo "stopped after box"; exit 0; }

say "8. solvate"
cp topol.top topol_solv.top
run gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol_solv.top
echo "waters added: $(grep -c 'SOL' topol_solv.top >/dev/null && awk '/^SOL/{print $2}' topol_solv.top | tail -1)" | tee -a $LOG
[[ "$STOP" == solvate ]] && { echo "stopped after solvate"; exit 0; }

say "9. ions"
cp "$PIPE/mdp/ions.mdp" . 2>/dev/null || cp ../ions.mdp . 2>/dev/null || true
[[ -f ions.mdp ]] || { echo "ERROR: need ions.mdp (put one in pipeline/mdp/)" >&2; exit 1; }
set +e
gmx grompp -f ions.mdp -c solv.gro -p topol_solv.top -o ions.tpr -maxwarn $MAXWARN >>$LOG 2>&1
rc=$?; set -e
if [[ $rc -ne 0 ]]; then
  echo "grompp failed. Warnings/errors:" | tee -a $LOG
  grep -iE '^(WARNING|ERROR)' -A3 $LOG | tail -40 | tee -a $LOG
  echo "" ; echo "Fix these, or re-run with --maxwarn N once you have checked each one."
  exit 1
fi
case $SALT in
  NaCl)  PN=NA; PQ=1; NN=CL;;
  MgCl2) PN=MG; PQ=2; NN=CL;;
  *) echo "ERROR: unknown --salt $SALT" >&2; exit 1;;
esac
echo SOL | gmx genion -s ions.tpr -o ions.gro -p topol_solv.top \
      -pname $PN -pq $PQ -nname $NN -nq -1 -conc $CONC -neutral >>$LOG 2>&1
cp topol_solv.top topol_ions.top
{ echo "ion counts:"; awk '/^\[ molecules \]/,0' topol_ions.top | grep -E "^($PN|$NN)" ; } | tee -a $LOG
[[ "$STOP" == ions ]] && { echo "stopped after ions"; exit 0; }

# ---- 10. index groups, by name ---------------------------------------------
say "10. index groups"
printf '"Protein" | "Other"\nq\n' | gmx make_ndx -f ions.gro -o index.ndx >>$LOG 2>&1
echo "groups:" | tee -a $LOG
grep -o '\[ [^]]* \]' index.ndx | tr -d '[]' | sed 's/^ */  /' | tee -a $LOG

# ---- 11. minimisation input -------------------------------------------------
say "11. em.tpr"
cp "$PIPE/mdp/em.mdp" . 2>/dev/null || cp ../em.mdp . 2>/dev/null || true
if [[ -f em.mdp ]]; then
  set +e
  gmx grompp -f em.mdp -c ions.gro -p topol_ions.top -o em.tpr -maxwarn $MAXWARN >>$LOG 2>&1
  rc=$?; set -e
  [[ $rc -eq 0 ]] && echo "em.tpr ready" | tee -a $LOG \
    || { echo "grompp (em) failed; see $LOG" | tee -a $LOG; exit 1; }
fi

say "DONE"
{ echo "directory : $(pwd)"
  echo "system    : $(sed -n 2p ions.gro | tr -d ' ') atoms"
  echo "topology  : topol_ions.top"
  echo "next      : gmx mdrun -v -deffnm em   (or launch_workflow.sh --start-from em)"
  echo "log       : $LOG"; } | tee -a $LOG
