#!/usr/bin/env python3
"""split_complex.py -- write the protein part of a docked/predicted complex to
its own PDB, ready for pdb2gmx. Ligands are left for remap_gag.py."""
import argparse, sys
AA={"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
    "MET","PHE","PRO","SER","THR","TRP","TYR","VAL","HSD","HSE","HSP","HID",
    "HIE","HIP","CYX","MSE","SEC","PYL"}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("pdb"); ap.add_argument("-o","--output",default="protein.pdb")
    a=ap.parse_args()
    keep=[]; chains=set(); resids=set()
    for l in open(a.pdb):
        if l.startswith(("ATOM","HETATM")) and l[17:20].strip().upper() in AA:
            keep.append("ATOM  "+l[6:])
            chains.add(l[21:22]); resids.add((l[21:22],l[22:27]))
    if not keep: sys.exit("ERROR: no protein residues found")
    with open(a.output,"w") as fh:
        fh.writelines(keep); fh.write("TER\nEND\n")
    nH=sum(1 for l in keep if l[76:78].strip()=="H" or l[12:16].strip().startswith("H"))
    print(f"protein: {len(keep)} atoms, {len(resids)} residues, "
          f"chain(s) {''.join(sorted(c for c in chains if c.strip())) or '(blank)'}")
    print(f"  hydrogens present: {nH}  -> pdb2gmx -ignh will (re)build them")
    print(f"wrote {a.output}")
if __name__=="__main__": main()
