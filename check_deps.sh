#!/bin/bash
# check_deps.sh -- show which python interpreters on this machine have the
# modules the pipeline needs (numpy, networkx), and whether gmx is on PATH.
echo "gmx: $(command -v gmx || echo 'NOT FOUND')"
echo ""
printf '%-50s %s\n' "INTERPRETER" "STATUS"
seen=""
for c in python3 python "$CONDA_PREFIX/bin/python3" \
         "$HOME/anaconda3/bin/python3" "$HOME/opt/anaconda3/bin/python3" \
         "$HOME/miniconda3/bin/python3" "$HOME/mambaforge/bin/python3" \
         "$HOME/miniforge3/bin/python3" /opt/homebrew/bin/python3 \
         /usr/local/bin/python3 /usr/bin/python3; do
  [[ -n "$c" ]] || continue
  real=$(command -v "$c" 2>/dev/null) || { [[ -x "$c" ]] && real=$c; } || continue
  [[ -n "$real" ]] || continue
  case " $seen " in *" $real "*) continue;; esac
  seen="$seen $real"
  st=$("$real" - <<'PY' 2>/dev/null || echo "cannot run"
m=[]
for x in ("numpy","networkx"):
    try: __import__(x)
    except ImportError: m.append(x)
print("OK - has both" if not m else "missing: "+" ".join(m))
PY
)
  printf '%-50s %s\n' "$real" "$st"
done
echo ""
echo "If one says 'OK - has both', run the pipeline with:"
echo "  PYTHON=<that path> ./setup_complex.sh ..."
echo "(the script also finds it automatically)"
