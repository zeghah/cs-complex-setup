#!/usr/bin/env python3
"""merge_gro.py -- concatenate GROMACS .gro files into one valid .gro,
fixing the atom count, atom serials and residue numbering. Replaces
`cat a.gro b.gro > combo.gro` plus hand-editing in vim.

The molecule order here MUST match the [ molecules ] order in topol.top.
"""
import argparse, sys
def read(path):
    L=open(path).read().splitlines()
    if len(L)<3: sys.exit(f"ERROR: {path} is not a .gro file")
    try: n=int(L[1])
    except ValueError: sys.exit(f"ERROR: {path} line 2 is not an atom count")
    if len(L)<2+n+1: sys.exit(f"ERROR: {path} declares {n} atoms but is shorter")
    return L[0], L[2:2+n], L[2+n]
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("gro",nargs="+",help="in [ molecules ] order")
    ap.add_argument("-o","--output",required=True)
    ap.add_argument("--box",default=None,
                    help="box line to use (default: from the first file)")
    a=ap.parse_args()
    out=[]; box=None; resoff=0
    for p in a.gro:
        title,atoms,b=read(p)
        if box is None: box=b
        last=None; localoff=0
        for l in atoms:
            rid=int(l[0:5]); rest=l[5:]
            if last is not None and rid!=last: localoff+=1
            elif last is None: localoff=1
            last=rid
            out.append((resoff+localoff, rest))
        resoff+=localoff
        print(f"  {p}: {len(atoms)} atoms, {localoff} residues")
    if a.box: box=a.box
    with open(a.output,"w") as fh:
        fh.write("merged by merge_gro.py: "+" + ".join(a.gro)+"\n")
        fh.write(f"{len(out):5d}\n")
        for i,(rid,rest) in enumerate(out,start=1):
            fh.write(f"{rid%100000:5d}{rest[:10]}{i%100000:5d}{rest[15:]}\n")
        fh.write(box+"\n")
    print(f"wrote {len(out)} atoms, {resoff} residues -> {a.output}")
if __name__=="__main__": main()
