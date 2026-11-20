#!/bin/bash
# run_tests.sh -- verify the pipeline against the bundled reference structures.
# Only the remapping steps are tested; they need no GROMACS, so this works on
# any machine with the conda env.
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY=python3
command -v conda >/dev/null && conda env list | awk '{print $1}' | grep -qx cs-setup \
  && PY="conda run -n cs-setup python"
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

echo "=== 5. wrong template is rejected ==="
if $PY remap_gag.py templates/CSA_12mer_Full/template.pdb \
     tests/data/CSA_Hybrid_12mer_complex.pdb -o /tmp/_x.pdb >/dev/null 2>&1; then
  no "hybrid structure wrongly accepted by the CSA template"
else
  ok "hybrid structure correctly rejected by the CSA template"
fi

echo "=== 6. truncation caps the new terminus ==="
o=$($PY truncate_gag.py tests/data/CSA_14mer_Partial_glycan.pdb \
      -o /tmp/_tr.pdb --drop 17 18 19 2>&1)
if grep -q 'H4O' /tmp/_tr.pdb 2>/dev/null && echo "$o" | grep -q '4ZB -> 0ZB'; then
  ok "14mer -> 12mer: terminus renamed 4ZB->0ZB, H4O built"
else
  no "truncation did not cap the terminus"
fi

echo
echo "=== $pass passed, $fail failed ==="
[[ $fail -eq 0 ]] || exit 1
