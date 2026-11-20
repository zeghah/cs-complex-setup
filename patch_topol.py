#!/usr/bin/env python3
"""patch_topol.py -- add ligand topologies to a pdb2gmx-generated topol.top.

Inserts the #include lines directly after the forcefield include (so any
[ atomtypes ] they carry are read before the first [ moleculetype ]), and
appends the molecules to [ molecules ] in the order given.
"""
import argparse, sys, re
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("top")
    ap.add_argument("--itp",nargs="+",required=True)
    ap.add_argument("--mols",nargs="+",required=True,
                    help="NAME COUNT pairs, e.g. PAPS 1 CARA 1")
    ap.add_argument("-o","--output",default=None)
    a=ap.parse_args()
    if len(a.mols)%2: sys.exit("ERROR: --mols needs NAME COUNT pairs")
    mols=[(a.mols[i],a.mols[i+1]) for i in range(0,len(a.mols),2)]
    L=open(a.top).read().splitlines()
    ff=[i for i,l in enumerate(L) if l.strip().startswith("#include") and
        "forcefield.itp" in l]
    if not ff: sys.exit("ERROR: no forcefield.itp include found in "+a.top)
    i=ff[0]
    for itp in a.itp:
        if any(itp in l for l in L):
            print(f"  {itp} already included, skipping"); continue
    block=[]
    for itp in a.itp:
        if any(itp in l for l in L): continue
        block += ["", f"; Include ligand topology", f'#include "{itp}"']
    L[i+1:i+1]=block
    # append molecules
    m=[j for j,l in enumerate(L) if l.strip().startswith("[ molecules ]")]
    if not m: sys.exit("ERROR: no [ molecules ] section")
    j=m[0]+1
    while j<len(L) and (not L[j].strip() or L[j].strip().startswith(";")): j+=1
    # j = first molecule line (the protein); insert ligands right after it
    k=j
    while k<len(L) and L[k].strip() and not L[k].strip().startswith("["): k+=1
    existing={l.split()[0] for l in L[j:k] if l.split()}
    add=[f"{n:<18}{c}" for n,c in mols if n not in existing]
    for n,c in mols:
        if n in existing: print(f"  {n} already in [ molecules ], skipping")
    L[k:k]=add
    out=a.output or a.top
    open(out,"w").write("\n".join(L)+"\n")
    print(f"added {len(block)//3} include(s) and {len(add)} molecule line(s) -> {out}")
    print("  [ molecules ] is now:")
    for l in L[j:k+len(add)]:
        if l.strip(): print("    "+l.strip())
if __name__=="__main__": main()
