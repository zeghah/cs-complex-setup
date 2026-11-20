#!/usr/bin/env python3
"""
truncate_gag.py -- shorten a GLYCAM-built GAG from the non-reducing end,
capping the new terminal uronic acid correctly.

Removing the last sugar leaves the preceding GlcA substituted at O4 with
nothing attached: its GLYCAM code must change from 4ZB (4-substituted) to
0ZB (unsubstituted) and it needs a hydroxyl hydrogen (H4O) on O4. This script
deletes the requested residues, renames the new terminus and builds H4O from
the geometry of the template terminus already in the file.

Usage:
  truncate_gag.py in.pdb -o out.pdb --drop 17 18 19
"""
import argparse, sys
import numpy as np

COV={"H":0.31,"C":0.76,"N":0.71,"O":0.66,"P":1.07,"S":1.05}

def parse(path):
    rows=[]
    for l in open(path):
        if l.startswith(("ATOM","HETATM")):
            rows.append(dict(raw=l.rstrip("\n"), serial=int(l[6:11]),
                             name=l[12:16].strip(), resname=l[17:20].strip(),
                             resid=int(l[22:26]),
                             xyz=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]),
                             elem=l[76:78].strip()))
    return rows

def nerf(C,B,A,r,theta,phi):
    bc=A-B; bc/=np.linalg.norm(bc)
    n=np.cross(B-C,bc); n/=np.linalg.norm(n)
    M=np.stack([bc,np.cross(n,bc),n]).T
    return A+M@np.array([-r*np.cos(theta), r*np.sin(theta)*np.cos(phi),
                          r*np.sin(theta)*np.sin(phi)])

def internal(C,B,A,H):
    r=np.linalg.norm(H-A)
    v1=B-A; v2=H-A
    theta=np.arccos(np.clip(v1@v2/(np.linalg.norm(v1)*np.linalg.norm(v2)),-1,1))
    b0=A-B; b1=C-B
    n=np.cross(b1,b0); n/=np.linalg.norm(n); bc=b0/np.linalg.norm(b0)
    y=np.cross(n,bc); w=H-A; w-=bc*(w@bc)
    return r,theta,np.arctan2(w@n, w@y)

def get(rows,resid,name):
    for r in rows:
        if r["resid"]==resid and r["name"]==name: return r
    return None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("pdb"); ap.add_argument("-o","--output",required=True)
    ap.add_argument("--drop",type=int,nargs="+",required=True,
                    help="residue numbers to delete (the non-reducing-end sugar, "
                         "its SO3 if any, and the terminal uronic acid)")
    ap.add_argument("--cap-from",type=int,default=None,
                    help="residue to copy terminal O4-H4O geometry from "
                         "(default: the 0ZB residue being dropped)")
    a=ap.parse_args()

    rows=parse(a.pdb)
    drop=set(a.drop)
    byres={}
    for r in rows: byres.setdefault(r["resid"],[]).append(r)

    # donor for the H4O internal coordinates: an existing 0ZB terminus
    donor=a.cap_from
    if donor is None:
        cand=[rid for rid in byres
              if byres[rid][0]["resname"]=="0ZB" and get(rows,rid,"H4O")]
        if not cand: sys.exit("ERROR: no 0ZB residue with H4O to copy geometry from; "
                              "pass --cap-from")
        donor=cand[0]
    ic_src=[get(rows,donor,n) for n in ("C5","C4","O4","H4O")]
    if any(x is None for x in ic_src):
        sys.exit(f"ERROR: residue {donor} lacks C5/C4/O4/H4O")
    ic=internal(ic_src[0]["xyz"],ic_src[1]["xyz"],ic_src[2]["xyz"],ic_src[3]["xyz"])
    print(f"terminal O4-H4O geometry taken from residue {donor} "
          f"({ic_src[2]['resname']}): r={ic[0]:.3f} A, "
          f"angle={np.degrees(ic[1]):.1f} deg, dihedral={np.degrees(ic[2]):.1f} deg")

    kept=[r for r in rows if r["resid"] not in drop]
    # new non-reducing terminus = highest remaining residue
    newterm=max(r["resid"] for r in kept)
    tname=byres[newterm][0]["resname"]
    print(f"dropped residues {sorted(drop)} "
          f"({', '.join(byres[d][0]['resname'] for d in sorted(drop))})")
    print(f"new non-reducing terminus: residue {newterm} ({tname})")

    cap=None
    if tname=="4ZB":
        C5,C4,O4=(get(kept,newterm,n) for n in ("C5","C4","O4"))
        if None in (C5,C4,O4): sys.exit(f"ERROR: residue {newterm} lacks C5/C4/O4")
        # scan the hydroxyl dihedral and keep the rotamer with the best clearance
        others=[r["xyz"] for r in kept if r is not O4]
        best=None
        for dphi in range(0,360,5):
            cand=nerf(C5["xyz"],C4["xyz"],O4["xyz"],ic[0],ic[1],
                      ic[2]+np.radians(dphi))
            clear=min(np.linalg.norm(cand-o) for o in others)
            if best is None or clear>best[0]: best=(clear,cand,dphi)
        clear,h,dphi=best
        print(f"hydroxyl rotamer scan: dihedral offset {dphi} deg gives "
              f"{clear:.2f} A clearance")
        d=np.linalg.norm(h-O4["xyz"])
        cap=dict(name="H4O",resname="0ZB",resid=newterm,xyz=h,elem="H")
        for r in kept:
            if r["resid"]==newterm: r["resname"]="0ZB"
        print(f"renamed residue {newterm}: 4ZB -> 0ZB  (4-substituted -> terminal)")
        print(f"built H4O on O4 at {d:.3f} A")
        # clash check for the new H
        mind=min(np.linalg.norm(h-r["xyz"]) for r in kept if r is not O4)
        print(f"closest other atom to new H4O: {mind:.2f} A")
    else:
        print(f"terminus is already {tname}; no cap needed")

    with open(a.output,"w") as fh:
        fh.write("HEADER    truncated from %s by truncate_gag.py\n"%a.pdb.split("/")[-1])
        serial=0; prev=None
        for r in kept:
            if prev is not None and r["resid"]!=prev: fh.write("TER\n")
            prev=r["resid"]; serial+=1
            nm=r["name"]
            nf=f"{nm:<4}" if len(nm)>=4 else f"{nm:<4}"
            fh.write(f"ATOM  {serial:>5} {nf} {r['resname']:>3}  {r['resid']:>4}    "
                     f"{r['xyz'][0]:8.3f}{r['xyz'][1]:8.3f}{r['xyz'][2]:8.3f}"
                     f"  1.00  0.00          {r['elem']:>2}\n")
            if cap and r["resid"]==newterm and r["name"]=="O4":
                serial+=1
                fh.write(f"ATOM  {serial:>5} {'H4O':<4} {'0ZB':>3}  {newterm:>4}    "
                         f"{cap['xyz'][0]:8.3f}{cap['xyz'][1]:8.3f}{cap['xyz'][2]:8.3f}"
                         f"  1.00  0.00           H\n")
        fh.write("TER\nEND\n")
    print(f"wrote {serial} atoms -> {a.output}")

if __name__=="__main__": main()
