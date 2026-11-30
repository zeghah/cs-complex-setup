#!/bin/bash
# =============================================================================
# batch_setup.sh -- run setup_complex.sh over every structure in a folder.
#
#   ./batch_setup.sh <folder> [options]
#
# The substrate is detected per structure by matching its glycan against the
# template library, so you do not pass one. Structures whose chemistry is not in
# the library are reported and skipped rather than being forced onto the wrong
# topology.
#
# Options
#   --screen-only      report the detected substrate for each file, run nothing
#   --substrate NAME   force one substrate for every file (skips detection)
#   --jobs N           run N setups at once (default 1)
#   --force            rebuild setups that already exist (default: skip them)
#   --outdir-base DIR  where the *_setup folders go (default: setup_complex.sh's)
#   --pattern GLOB     which files to take (default: '*.pdb', also tries *.pdbqt)
#   --model N          for .pdbqt input, which MODEL to use (default 1)
#   ...any other option is passed straight to setup_complex.sh
#                      e.g. --ter 0 1 --conda-env base --salt NaCl
# =============================================================================
set -uo pipefail

PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[[ $# -ge 1 ]] || { sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

SRC=$1; shift
SCREEN=0; FORCE=0; JOBS=1; SUB=""; OUTBASE=""; PAT=""; MODEL=1
PASS=()
while [[ $# -gt 0 ]]; do case $1 in
  --screen-only) SCREEN=1; shift;;
  --substrate) SUB=$2; shift 2;;
  --jobs) JOBS=$2; shift 2;;
  --force) FORCE=1; shift;;
  --outdir-base) OUTBASE=$2; shift 2;;
  --pattern) PAT=$2; shift 2;;
  --model) MODEL=$2; shift 2;;
  --ter) PASS+=("--ter" "$2" "$3"); shift 3;;
  *) PASS+=("$1"); shift;;
esac; done

# the screening step needs numpy+networkx too; probe for a usable interpreter
for p in "${PASS[@]}"; do :; done
for ((i=0;i<${#PASS[@]};i++)); do
  [[ "${PASS[$i]}" == "--conda-env" ]] && CONDA_ENV="${PASS[$i+1]}"
done
# shellcheck source=find_python.sh
source "$PIPE/find_python.sh" || exit 1
echo "python: $(command -v "$PYBIN" 2>/dev/null || echo "$PYBIN")"

[[ -d "$SRC" ]] || { echo "ERROR: not a folder: $SRC" >&2; exit 1; }
SRC="$(cd "$SRC" && pwd)"

# ---- collect inputs (NUL-delimited: filenames may contain spaces) -----------
FILES=()
if [[ -n "$PAT" ]]; then
  while IFS= read -r -d '' f; do FILES+=("$f"); done \
    < <(find "$SRC" -maxdepth 1 -type f -name "$PAT" -print0 | sort -z)
else
  while IFS= read -r -d '' f; do FILES+=("$f"); done \
    < <(find "$SRC" -maxdepth 1 -type f \( -name '*.pdb' -o -name '*.pdbqt' \) -print0 | sort -z)
fi
[[ ${#FILES[@]} -gt 0 ]] || { echo "ERROR: no structures in $SRC" >&2; exit 1; }
echo "found ${#FILES[@]} structure(s) in $SRC"

# ---- pdbqt -> pdb ----------------------------------------------------------
WORK="$SRC/.batch_converted"
PREPPED=()
for f in "${FILES[@]}"; do
  if [[ "$f" == *.pdbqt ]]; then
    mkdir -p "$WORK"
    out="$WORK/$(basename "${f%.pdbqt}").pdb"
    if "$PYBIN" "$PIPE/pdbqt2pdb.py" "$f" -o "$out" -m "$MODEL" >/dev/null 2>&1; then
      PREPPED+=("$out")
    else
      echo "  WARNING: could not convert $(basename "$f"), skipping" >&2
    fi
  else
    PREPPED+=("$f")
  fi
done

# ---- screen: detect the substrate for each structure ------------------------
echo ""
echo "=== screening ==="
declare -a RUN_F=() RUN_S=()
declare -a SKIP_F=() SKIP_R=()
if [[ -n "$SUB" ]]; then
  for f in "${PREPPED[@]}"; do RUN_F+=("$f"); RUN_S+=("$SUB"); done
  printf '  substrate forced to %s for all %d structure(s)\n' "$SUB" "${#PREPPED[@]}"
else
  TSV=$("$PYBIN" "$PIPE/match_template.py" -t "$PIPE/templates" \
        --python "$PYBIN" --tsv "${PREPPED[@]}" 2>/tmp/batch_screen_err.$$)
  if [[ -z "$TSV" ]]; then
    echo "ERROR: screening produced no output." >&2
    cat /tmp/batch_screen_err.$$ >&2; rm -f /tmp/batch_screen_err.$$; exit 1
  fi
  if grep -q '^ERROR' /tmp/batch_screen_err.$$ 2>/dev/null; then
    cat /tmp/batch_screen_err.$$ >&2; rm -f /tmp/batch_screen_err.$$; exit 1
  fi
  rm -f /tmp/batch_screen_err.$$
  while IFS=$'\t' read -r f t; do
    [[ -n "$f" ]] || continue
    b=$(basename "$f")
    if [[ "$t" == NO_MATCH || -z "$t" ]]; then
      printf '  %-58s NO MATCH\n' "${b:0:58}"
      SKIP_F+=("$b"); SKIP_R+=("no template matches its chemistry")
    else
      printf '  %-58s %s\n' "${b:0:58}" "$t"
      RUN_F+=("$f"); RUN_S+=("$t")
    fi
  done <<< "$TSV"
fi

# ---- flag filename/chemistry disagreement -----------------------------------
MISMATCH=0
for i in "${!RUN_F[@]}"; do
  b=$(basename "${RUN_F[$i]}"); t=${RUN_S[$i]}
  key=$(echo "$t" | sed -E 's/_12mer.*//; s/_hybrid//I')
  case "$t" in
    CSAC_hybrid_12mer) want='CSAC|CSA.?Hybrid';;
    CSC_hybrid_12mer)  want='CSC.?hybrid';;
    CSA_12mer_Full)    want='CSA';;
    CSC_12mer)         want='CSC';;
    DSA_12mer)         want='DSA';;
    *) want='';;
  esac
  if [[ -n "$want" ]] && ! echo "$b" | grep -qiE "$want"; then
    echo "  NOTE: $b -> $t  (filename does not mention this substrate)"
    MISMATCH=1
  fi
done

if [[ ${#SKIP_F[@]} -gt 0 ]]; then
  echo ""
  echo "=== skipped (${#SKIP_F[@]}) ==="
  for i in "${!SKIP_F[@]}"; do printf '  %s\n    %s\n' "${SKIP_F[$i]}" "${SKIP_R[$i]}"; done
  echo "  -> these need their own CHARMM-GUI run; see README 'Adding a substrate'"
fi

echo ""
echo "=== ${#RUN_F[@]} structure(s) ready to run ==="
if [[ $SCREEN -eq 1 ]]; then
  echo "(--screen-only: stopping here)"
  exit 0
fi

# ---- run --------------------------------------------------------------------
STAMP=$(date +%Y%m%d_%H%M%S)
SUMMARY="$SRC/batch_${STAMP}.tsv"
printf 'structure\tsubstrate\tstatus\tatoms\tsetup_dir\n' > "$SUMMARY"

run_one(){
  local f=$1 t=$2
  local b; b=$(basename "${f%.pdb}")
  local base; base=${OUTBASE:-$(dirname "$PIPE")}
  local out="$base/${b}_setup"
  if [[ -d "$out" && -f "$out/em.tpr" && $FORCE -eq 0 ]]; then
    printf '%s\t%s\tSKIPPED_EXISTS\t-\t%s\n' "$b" "$t" "$out" >> "$SUMMARY"
    echo "  SKIP  $b (already built)"; return 0
  fi
  local args=("$f" "$t" "${PASS[@]}")
  [[ -n "$OUTBASE" ]] && args+=("--outdir" "$out")
  local errlog="$base/${b}_setup.batcherr.log"
  if bash "$PIPE/setup_complex.sh" "${args[@]}" > "/tmp/batch_$$_$b.out" 2>&1; then
    local n; n=$(sed -n 2p "$out/ions.gro" 2>/dev/null | tr -d ' ')
    printf '%s\t%s\tOK\t%s\t%s\n' "$b" "$t" "${n:-?}" "$out" >> "$SUMMARY"
    echo "  OK    $b  (${n:-?} atoms)"
  else
    # keep the captured output: if setup_complex.sh died before creating its
    # own directory there is no setup.log, and this is the only record
    cp "/tmp/batch_$$_$b.out" "$errlog" 2>/dev/null
    local why
    why=$(grep -m1 -E 'ERROR|Fatal error|Permission denied|No such file|command not found|unbound variable|unknown option' \
          "/tmp/batch_$$_$b.out" | cut -c1-90)
    [[ -n "$why" ]] || why=$(grep -v '^[[:space:]]*$' "/tmp/batch_$$_$b.out" | tail -1 | cut -c1-90)
    printf '%s\t%s\tFAILED\t-\t%s\n' "$b" "$t" "${why:-no output}" >> "$SUMMARY"
    echo "  FAIL  $b"
    echo "        ${why:-no output at all}"
    if [[ -f "$out/setup.log" ]]; then
      echo "        log: $out/setup.log"
    else
      echo "        (no setup.log - it failed before creating its directory)"
      echo "        captured output: $errlog"
    fi
  fi
  rm -f "/tmp/batch_$$_$b.out"
}

if [[ $JOBS -gt 1 ]]; then
  for i in "${!RUN_F[@]}"; do
    run_one "${RUN_F[$i]}" "${RUN_S[$i]}" &
    while [[ $(jobs -rp | wc -l) -ge $JOBS ]]; do sleep 2; done
  done
  wait
else
  for i in "${!RUN_F[@]}"; do run_one "${RUN_F[$i]}" "${RUN_S[$i]}"; done
fi

echo ""
echo "=== summary ==="
column -t -s$'\t' "$SUMMARY" 2>/dev/null || cat "$SUMMARY"
ok=$(( $(grep -c $'\tOK\t' "$SUMMARY") ))
fl=$(( $(grep -c $'\tFAILED\t' "$SUMMARY") ))
sk=$(( $(grep -c 'SKIPPED_EXISTS' "$SUMMARY") ))
echo ""
echo "$ok built, $sk already existed, $fl failed, ${#SKIP_F[@]} unmatched"
echo "table: $SUMMARY"
[[ $fl -eq 0 ]]
