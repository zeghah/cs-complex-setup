#!/bin/bash
# =============================================================================
# make_index.sh -- build index.ndx with Protein_Complex and Complex groups in
# every setup folder under a main folder.
#
#   ./make_index.sh <main-folder> [--pattern '*_setup'] [--force] [--numbers]
#
# Groups are selected BY NAME, not by the numbers 13|14|15|16|17, because those
# numbers depend on how many ligand residue types and ion species a system has.
# A system with one ion species instead of two shifts every later number, and
# `name 23 ...` then silently renames the wrong group.
#
#   Complex          = Protein + Other          (protein + PAPS + glycan)
#   Protein_Complex  = Protein + Other + Ion    (the above plus counter-ions)
#
# "Other" is GROMACS' own group for non-protein, non-water, non-ion atoms, so it
# is exactly the ligands whatever they are called (UNK/BGALN/BGLCA/AIDOA/...).
# =============================================================================
set -uo pipefail
[[ $# -ge 1 ]] || { sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

MAIN=$1; shift
PAT='*_setup'; FORCE=0; NUMBERS=0
while [[ $# -gt 0 ]]; do case $1 in
  --pattern) PAT=$2; shift 2;;
  --force) FORCE=1; shift;;
  --numbers) NUMBERS=1; shift;;
  *) echo "unknown option: $1" >&2; exit 1;;
esac; done

command -v gmx >/dev/null || { echo "ERROR: gmx not on PATH" >&2; exit 1; }
[[ -d "$MAIN" ]] || { echo "ERROR: not a folder: $MAIN" >&2; exit 1; }
MAIN="$(cd "$MAIN" && pwd)"

ok=0; skip=0; fail=0
shopt -s nullglob
for d in "$MAIN"/$PAT/; do
  b=$(basename "$d")
  if [[ ! -f "$d/ions.gro" ]]; then
    echo "SKIP  $b  (no ions.gro)"; skip=$((skip+1)); continue
  fi
  if [[ -f "$d/index.ndx" && $FORCE -eq 0 ]] \
     && grep -q 'Protein_Complex' "$d/index.ndx" 2>/dev/null \
     && grep -q '\[ Complex \]' "$d/index.ndx" 2>/dev/null; then
    echo "SKIP  $b  (index.ndx already has both groups; --force to redo)"
    skip=$((skip+1)); continue
  fi

  (
    cd "$d" || exit 1
    # pass 1: how many default groups does this system have?
    printf 'q\n' | gmx make_ndx -f ions.gro -o .probe.ndx >/dev/null 2>&1
    [[ -f .probe.ndx ]] || exit 2
    N=$(grep -c '^\[' .probe.ndx)
    HAVE_ION=$(grep -c '^\[ Ion \]' .probe.ndx)
    rm -f .probe.ndx

    # pass 2: build the groups. New groups land at N and N+1.
    if [[ $HAVE_ION -gt 0 ]]; then
      SEL1='"Protein" | "Other" | "Ion"'
    else
      SEL1='"Protein" | "Other"'   # no counter-ions in this system
    fi
    printf '%s\nname %d Protein_Complex\n"Protein" | "Other"\nname %d Complex\nq\n' \
      "$SEL1" "$N" "$((N+1))" | gmx make_ndx -f ions.gro -o index.ndx >/dev/null 2>&1

    # verify, rather than trusting the exit code
    grep -q '^\[ Protein_Complex \]' index.ndx && grep -q '^\[ Complex \]' index.ndx
  )
  rc=$?
  if [[ $rc -eq 0 ]]; then
    np=$(awk '/^\[ Protein_Complex \]/{f=1;next}/^\[/{f=0}f{n+=NF}END{print n+0}' "$d/index.ndx")
    nc=$(awk '/^\[ Complex \]/{f=1;next}/^\[/{f=0}f{n+=NF}END{print n+0}' "$d/index.ndx")
    echo "OK    $b  Protein_Complex=$np atoms  Complex=$nc atoms"
    ok=$((ok+1))
  else
    echo "FAIL  $b  (make_ndx did not produce both groups)"
    fail=$((fail+1))
  fi
done

echo ""
echo "$ok built, $skip skipped, $fail failed"
[[ $fail -eq 0 ]]

