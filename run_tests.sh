#!/bin/bash
# run_tests.sh -- verify the pipeline against the bundled reference structures.
# Only the remapping steps are tested; they need no GROMACS, so this works on
# any machine with the conda env.
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
# use the same interpreter probe as setup_complex.sh and batch_setup.sh, so the
# tests can never run under a python the pipeline itself would not use
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=find_python.sh
source "$HERE/find_python.sh" || exit 1
PY="$PYBIN"
echo "python: $(command -v "$PY" 2>/dev/null || echo "$PY")"
echo ""
pass=0; fail=0
ok(){ echo "  PASS  $*"; pass=$((pass+1)); }
no(){ echo "  FAIL  $*"; fail=$((fail+1)); }

echo "=== 1. template library integrity ==="
for d in templates/*/; do
  n=$(basename "$d")
  [[ -f "$d/template.pdb" ]] || { no "$n: no template.pdb"; continue; }
  itp="$d/CARA.itp"; [[ -f $itp ]] || itp=$(ls "$d"/*.itp 2>/dev/null | head -1)
  [[ -f "$itp" ]] || { no "$n: no .itp"; continue; }
  out=$($PY - "$itp" "$d/template.pdb" <<'PY'
import sys
A=[];inat=False
for l in open(sys.argv[1]):
    if l.startswith('[ atoms'): inat=True; continue
    if inat and l.startswith('['): break
    if inat:
        q=l.split(';')[0].split()
        if len(q)>=7 and q[0].isdigit(): A.append(q[4])
B=[l[12:16].strip() for l in open(sys.argv[2]) if l.startswith(('ATOM','HETATM'))]
print("OK" if A==B and A else f"MISMATCH itp={len(A)} pdb={len(B)}")
PY
)
  [[ "$out" == OK ]] && ok "$n: itp/pdb atom order matches ($(grep -cE '^(ATOM|HETATM)' "$d/template.pdb") atoms)" \
                     || no "$n: $out"
done

echo "=== 2. screening: each reference structure matches exactly one template ==="
declare -a CASES=(
  "tests/data/CSA_Hybrid_12mer_complex.pdb:CSAC_hybrid_12mer"
  "tests/data/CSA_12mer_Full_complex.pdb:CSA_12mer_Full"
)
for c in "${CASES[@]}"; do
  f=${c%%:*}; want=${c##*:}
  got=$($PY match_template.py -t templates "$f" 2>&1 | awk '/-> reuse/{print $3}' | cut -d/ -f1)
  [[ "$got" == "$want" ]] && ok "$(basename "$f") -> $got" \
                          || no "$(basename "$f") -> '${got:-no match}', expected $want"
done

echo "=== 3. remap: clean geometry, correct atom count ==="
for c in "${CASES[@]}"; do
  f=${c%%:*}; t=${c##*:}
  o=$($PY remap_gag.py "templates/$t/template.pdb" "$f" -o /tmp/_t.pdb 2>&1)
  nat=$(grep -cE '^(ATOM|HETATM)' /tmp/_t.pdb 2>/dev/null || echo 0)
  exp=$(grep -cE '^(ATOM|HETATM)' "templates/$t/template.pdb")
  bad=$(echo "$o" | sed -n 's/.*bonds, \([0-9]*\) outside.*/\1/p')
  cl=$(echo "$o" | sed -n 's/.*clash check: \([0-9]*\) .*/\1/p')
  if [[ "$nat" == "$exp" && "$bad" == 0 && "$cl" == 0 ]]; then
    ok "$(basename "$f"): $nat atoms, 0 bad bonds, 0 clashes"
  else
    no "$(basename "$f"): atoms=$nat/$exp bad_bonds=${bad:-?} clashes=${cl:-?}"
  fi
done

echo "=== 4. PAPS remap ==="
o=$($PY remap_gag.py --select phospho templates/PAPS/template.pdb \
      tests/data/CSA_Hybrid_12mer_complex.pdb -o /tmp/_p.pdb 2>&1)
nat=$(grep -cE '^(ATOM|HETATM)' /tmp/_p.pdb 2>/dev/null || echo 0)
bad=$(echo "$o" | sed -n 's/.*bonds, \([0-9]*\) outside.*/\1/p')
[[ "$nat" == 42 && "$bad" == 0 ]] && ok "PAPS: 42 atoms, 11 H rebuilt, 0 bad bonds" \
                                  || no "PAPS: atoms=$nat/42 bad_bonds=${bad:-?}"

echo "=== 5. wrong template is rejected, for the right reason ==="
out5=$($PY remap_gag.py templates/CSA_12mer_Full/template.pdb \
       tests/data/CSA_Hybrid_12mer_complex.pdb -o /tmp/_x.pdb 2>&1)
rc5=$?
if [[ $rc5 -eq 0 ]]; then
  no "hybrid structure wrongly accepted by the CSA template"
elif echo "$out5" | grep -q 'Traceback'; then
  no "remap crashed instead of reporting a mismatch (this test would pass on any failure)"
elif echo "$out5" | grep -qE 'isomorphism|counts differ'; then
  ok "hybrid structure correctly rejected by the CSA template (chemistry mismatch)"
else
  no "rejected, but not with a recognised mismatch message: $(echo "$out5" | tail -1)"
fi

echo "=== 6. truncation caps the new terminus ==="
o=$($PY truncate_gag.py tests/data/CSA_14mer_Partial_glycan.pdb \
      -o /tmp/_tr.pdb --drop 17 18 19 2>&1)
if grep -q 'H4O' /tmp/_tr.pdb 2>/dev/null && echo "$o" | grep -q '4ZB -> 0ZB'; then
  ok "14mer -> 12mer: terminus renamed 4ZB->0ZB, H4O built"
else
  no "truncation did not cap the terminus"
fi

echo "=== 7. each template reports its expected sulfation pattern ==="
declare -a PAT=(
  "CSA_12mer_Full:444444"
  "CSAC_hybrid_12mer:446464"
  "CSC_hybrid_12mer:646464"
  "CSC_12mer:6-6-6-"
  "DSA_12mer:-4-4-4"
)
for c in "${PAT[@]}"; do
  t=${c%%:*}; want=${c##*:}
  got=$($PY gag_sequence.py "templates/$t/template.pdb" 2>/dev/null \
        | sed -n 's/.*reducing end first): //p')
  [[ "$got" == "$want" ]] && ok "$t pattern $got" \
                          || no "$t pattern '${got:-none}', expected $want"
done

echo "=== 8. pdbqt conversion ==="
if ls tests/data/*.pdbqt >/dev/null 2>&1; then
  for q in tests/data/*.pdbqt; do
    n=$($PY pdbqt2pdb.py "$q" -o /tmp/_q.pdb 2>&1 | sed -n 's/.*: \([0-9]*\) atoms.*/\1/p')
    el=$(awk '/^ATOM|^HETATM/{print substr($0,77,2)}' /tmp/_q.pdb | tr -d ' ' | sort -u | tr '\n' ',')
    case "$el" in *OA*|*HD*|*SA*) no "$(basename "$q"): AutoDock types left in element column";; 
      *) ok "$(basename "$q"): $n atoms, elements $el";; esac
  done
else
  echo "  (no .pdbqt in tests/data, skipped)"
fi

echo "=== 9. a broken interpreter must error, not report NO MATCH ==="
BAD=""
for c in /usr/bin/python3.11 /usr/bin/python3.10 /usr/bin/python3.9 /usr/bin/python3; do
  [[ -x "$c" ]] || continue
  "$c" -c 'import numpy, networkx' >/dev/null 2>&1 || { BAD=$c; break; }
done
if [[ -n "$BAD" ]]; then
  out=$($PY match_template.py -t templates --python "$BAD" --tsv \
        tests/data/CSA_Hybrid_12mer_complex.pdb 2>&1)
  rc=$?
  if [[ $rc -ne 0 ]] && echo "$out" | grep -q 'cannot import' && ! echo "$out" | grep -q NO_MATCH; then
    ok "broken interpreter -> hard error, no false NO_MATCH"
  else
    no "broken interpreter was not reported as an error (rc=$rc)"
  fi
else
  echo "  (no interpreter without numpy/networkx available to test with, skipped)"
fi

echo "=== 10. shipped scripts are executable, and batch does not depend on it ==="
nx=""
for s in ./*.sh; do [[ -x "$s" ]] || nx="$nx $(basename "$s")"; done
[[ -z "$nx" ]] && ok "all .sh executable" || no "not executable:$nx (run: chmod +x *.sh)"
if grep -q 'bash "$PIPE/setup_complex.sh"' batch_setup.sh; then
  ok "batch_setup.sh invokes setup_complex.sh via bash (exec bit cannot break it)"
else
  no "batch_setup.sh calls setup_complex.sh directly; a missing exec bit will break it"
fi

echo "=== 11. force field is present where setup_complex.sh will look ==="
FF=charmm36-jul2022
found=""
for d in "./$FF.ff" "../$FF.ff" "../pipeline/$FF.ff" ../*_[Ss]etup/"$FF.ff"; do
  [[ -d "$d" ]] && { found=$d; break; }
done
if [[ -n "$found" ]]; then
  ok "force field found at $found"
elif [[ -n "${GMXLIB:-}" && -d "${GMXLIB}/$FF.ff" ]]; then
  ok "force field found via \$GMXLIB"
else
  no "$FF.ff not found - setup_complex.sh will stop; run ./install.sh"
fi

echo
echo "=== $pass passed, $fail failed ==="
[[ $fail -eq 0 ]] || exit 1
