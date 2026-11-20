#!/usr/bin/env python3
"""strip_posres.py -- remove the #ifdef POSRES / [ position_restraints ] /
#endif block from a CHARMM-GUI CARA.itp working copy.

The block references POSRES_FC_BB / POSRES_FC_SC, which the mdp files do not
define, so grompp fails when POSRES is on. Removing it is the established fix
in this workflow. Only the local working copy is touched, never the template.
"""
import argparse, sys

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("itp")
    ap.add_argument("-o","--output",default=None,help="default: in place")
    a=ap.parse_args()
    L=open(a.itp).read().splitlines()
    out=[]; i=0; removed=0; blocks=0
    while i<len(L):
        if L[i].strip().startswith("#ifdef POSRES"):
            # look ahead to the matching #endif
            j=i+1; depth=1
            while j<len(L) and depth:
                s=L[j].strip()
                if s.startswith("#ifdef") or s.startswith("#ifndef"): depth+=1
                elif s.startswith("#endif"): depth-=1
                if depth: j+=1
            body="\n".join(L[i:j+1])
            if "[ position_restraints ]" in body:
                removed += j-i+1; blocks += 1
                i=j+1
                continue
        out.append(L[i]); i+=1
    dest=a.output or a.itp
    open(dest,"w").write("\n".join(out)+"\n")
    print(f"  removed {blocks} POSRES position_restraints block(s), "
          f"{removed} lines -> {dest}")
    leftover=sorted({t for t in ("POSRES_FC_BB","POSRES_FC_SC")
                     if any(t in l for l in out)})
    if leftover: print(f"  WARNING: {', '.join(leftover)} still referenced")

if __name__=="__main__": main()
