#!/bin/bash
# prep_continue.sh
# Rebuilds a continuation tpr (md_0_2.tpr) in each prod folder from its
# checkpoint (md_0_1.cpt), for runs whose original tpr was lost/mismatched.
# Run from the folder that contains prod_1/ prod_2/ prod_3/:
#     bash prep_continue.sh
# Needs gmx on PATH (same module/PATH lines as your other scripts).

# ── EDIT THESE ──────────────────────────────────────────────────────────
PRODS=(prod_1 prod_2 prod_3)
EXTEND_NS=100                 # ns to run beyond where the checkpoint stopped
MDP_BASE=md_300.mdp           # production mdp (looked for in prod_N/, then here)
TOP=topol_ions.top            # topology used for the original production run
                              # (prod_N/, then here) -- CHECK THIS NAME
NDX=index.ndx              # must contain Protein_Complex (prod_N/, then here)
OLD=md_0_1                    # existing run name
NEW=md_0_2                    # continuation run name
# ────────────────────────────────────────────────────────────────────────

BASE=$(pwd)

find_file() {   # find_file <name> <prod> -> echoes full path, or nothing
    for p in "$BASE/$2/$1" "$BASE/$1"; do
        [ -f "$p" ] && { echo "$p"; return; }
    done
}

for prod in "${PRODS[@]}"; do
    echo "=============================="
    echo "$prod"
    echo "=============================="
    [ -d "$prod" ] || { echo "  skip: folder not found"; continue; }

    missing=0
    for f in $OLD.cpt $OLD.gro $OLD.log; do
        [ -f "$prod/$f" ] || { echo "  ERROR: $prod/$f missing"; missing=1; }
    done
    [ $missing -eq 0 ] || { echo "  skipping $prod"; continue; }

    mdp=$(find_file "$MDP_BASE" "$prod")
    top=$(find_file "$TOP" "$prod")
    ndx=$(find_file "$NDX" "$prod")
    [ -n "$mdp" ] || { echo "  ERROR: $MDP_BASE not found -- skipping"; continue; }
    [ -n "$top" ] || { echo "  ERROR: $TOP not found -- skipping"; continue; }
    [ -n "$ndx" ] || { echo "  ERROR: $NDX not found -- skipping"; continue; }
    grep -q "Protein_Complex" "$ndx" || { echo "  ERROR: $ndx has no Protein_Complex group -- skipping"; continue; }

    # Where the checkpoint stopped, and the timestep
    cpt_dump=$(gmx dump -cp "$prod/$OLD.cpt" 2>&1)
    T_PS=$(echo "$cpt_dump" | grep -E '^ *t *=' | head -1 | awk '{print $3}')
    STEP=$(echo "$cpt_dump" | grep -E '^ *step *=' | head -1 | awk '{print $3}')
    DT=$(grep -m1 -E '^ *dt ' "$prod/$OLD.log" | awk '{print $3}')
    if [ -z "$T_PS" ] || [ -z "$DT" ]; then
        echo "  ERROR: could not read t/dt (t='$T_PS' dt='$DT') -- skipping"; continue
    fi
    TINIT=$(awk -v t="$T_PS" 'BEGIN{printf "%d", t}')
    NSTEPS=$(awk -v ns="$EXTEND_NS" -v dt="$DT" 'BEGIN{printf "%d", ns*1000/dt}')
    echo "  checkpoint: step=$STEP  t=$T_PS ps | dt=$DT ps | tinit=$TINIT | nsteps=$NSTEPS (+${EXTEND_NS} ns)"

    # Continuation mdp: drop the four settings from the base mdp, append ours
    cont="$prod/md_cont.mdp"
    sed -E '/^ *(continuation|gen[-_]vel|tinit|nsteps)[ =]/d' "$mdp" > "$cont"
    {
        echo "continuation = yes"
        echo "gen_vel      = no"
        echo "tinit        = $TINIT"
        echo "nsteps       = $NSTEPS"
    } >> "$cont"

    # grompp runs from BASE so relative #includes in the topology (force
    # field dir, itp files) resolve the same way they did originally.
    # -t makes the checkpoint supply coordinates/velocities/box.
    gmx grompp -f "$cont" -c "$prod/$OLD.gro" -t "$prod/$OLD.cpt" \
        -p "$top" -n "$ndx" -o "$prod/$NEW.tpr" -po "$prod/mdout_continue.mdp" \
        > "$prod/grompp_continue.log" 2>&1
    if [ ! -f "$prod/$NEW.tpr" ]; then
        echo "  ERROR: grompp failed -- see $prod/grompp_continue.log"
        tail -n 15 "$prod/grompp_continue.log" | sed 's/^/    /'
        continue
    fi

    # Verify the new tpr starts where the checkpoint stopped
    chk=$(gmx dump -s "$prod/$NEW.tpr" 2>&1 | grep -E '^ *(tinit|init-step|nsteps) ')
    echo "$chk" | sed 's/^/  /'
    got=$(echo "$chk" | grep -E '^ *tinit' | awk '{printf "%d", $3}')
    if [ "$got" = "$TINIT" ]; then
        echo "  OK: $prod/$NEW.tpr ready"
    else
        echo "  WARNING: tinit in tpr ($got) != $TINIT -- check $cont and $prod/grompp_continue.log"
    fi
done

echo
echo "Next: sbatch run_continue.sh, then per prod:"
echo "  gmx trjcat -f $OLD.xtc $NEW.xtc -o md_0_full.xtc"

