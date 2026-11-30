#!/usr/bin/env python3
"""pdbqt2pdb.py -- extract a model from an AutoDock/Vina .pdbqt as a plain PDB.

pdbqt keeps the AutoDock atom type in columns 78-79 (OA, HD, SA, A, ...) where
a PDB keeps the element, and adds ROOT/BRANCH/TORSDOF records. This writes a
clean PDB with real element symbols so the rest of the pipeline can read it.
"""
import argparse, sys
AD2EL={"C":"C","A":"C","N":"N","NA":"N","NS":"N","OA":"O","OS":"O","O":"O",
       "SA":"S","S":"S","HD":"H","HS":"H","H":"H","P":"P","F":"F","CL":"CL",
       "BR":"BR","I":"I","MG":"MG","ZN":"ZN","CA":"CA","FE":"FE","MN":"MN"}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("pdbqt"); ap.add_argument("-o","--output",required=True)
    ap.add_argument("-m","--model",type=int,default=1,help="which MODEL (default 1)")
    a=ap.parse_args()
    m=0; out=[]; score=None
    for l in open(a.pdbqt):
        if l.startswith("MODEL"): m+=1; continue
        if l.startswith("ENDMDL") and m>=a.model: break
        if l.startswith("REMARK") and "VINA RESULT" in l and m==a.model:
            score=l.split()[3]
        if not l.startswith(("ATOM","HETATM")): continue
        if m!=a.model: continue
        ad=l[77:79].strip().upper()
        el=AD2EL.get(ad)
        if el is None:
            nm="".join(c for c in l[12:16].strip() if c.isalpha()).upper()
            el=AD2EL.get(nm[:2]) or AD2EL.get(nm[:1]) or "C"
        out.append(l[:66].rstrip("\n").ljust(76)+f"{el:>2}\n")
    if not out: sys.exit(f"ERROR: no atoms found in MODEL {a.model} of {a.pdbqt}")
    with open(a.output,"w") as fh:
        fh.writelines(out); fh.write("END\n")
    print(f"model {a.model}: {len(out)} atoms"
          + (f", Vina score {score}" if score else "") + f" -> {a.output}")
if __name__=="__main__": main()
