#!/usr/bin/env python3
"""
remap_gag.py -- map a GLYCAM-named GAG (from AF2/GLYCAM builds) onto a CHARMM
template whose atom order matches a CARA.itp, preserving the docked coordinates
and rebuilding missing (nonpolar) hydrogens from the template's local geometry.

Usage:
  remap_gag.py TEMPLATE_CHARMM.pdb DOCKED_COMPLEX.pdb -o OUT.pdb
"""
import argparse, sys
from collections import defaultdict
import numpy as np
import networkx as nx
from networkx.algorithms import isomorphism

COV = {"H":0.31,"C":0.76,"N":0.71,"O":0.66,"P":1.07,"S":1.05}
TOL = 0.45
# GLYCAM residues that are part of the glycan (sugars, caps, sulfate groups)
AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
      "MET","PHE","PRO","SER","THR","TRP","TYR","VAL","HSD","HSE","HSP","HID",
      "HIE","HIP","CYX","MSE","SEC","PYL","ACE","NME","NMA","HOH","WAT","TIP3",
      "NA","CL","MG","K","CA","ZN","SOL"}

class Atom:
    __slots__=("name","resname","resid","chain","xyz","element","is_h")
    def __init__(self, line):
        self.name=line[12:16].strip(); self.resname=line[17:20].strip()
        self.resid=int(line[22:26]); self.chain=line[21:22]
        self.xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
        e=line[76:78].strip().upper()
        e="".join(c for c in e if c.isalpha())
        if e not in COV:
            g="".join(c for c in self.name if c.isalpha()).upper()
            e=g[:1] if g[:1] in COV else (g[:2] if g[:2] in COV else "C")
        self.element=e; self.is_h = (e=="H")

def pick_glycan(atoms, select="glycan"):
    """Split non-protein atoms into connected fragments and return one of them.
    select="glycan": no phosphorus, most pyranose rings (the GAG).
    select="phospho": the phosphorus-containing fragment (PAPS / nucleotide)."""
    g=bonds(atoms)
    comps=[sorted(c) for c in nx.connected_components(g)]
    if select=="phospho":
        hits=[c for c in comps if "P" in [atoms[i].element for i in c]]
        if not hits:
            sys.exit("ERROR: no phosphorus-containing fragment found "
                     "(is PAPS present in this file?)")
        hits.sort(key=len,reverse=True)
        print(f"fragments: phospho={len(hits[0])} atoms; "
              f"{len(comps)-1} other fragment(s)")
        return [atoms[i] for i in hits[0]]
    scored=[]
    for c in comps:
        els=[atoms[i].element for i in c]
        if "P" in els:            # PAPS / nucleotide
            scored.append((-1,0,c)); continue
        sub=g.subgraph(c)
        try: rings=len([r for r in nx.minimum_cycle_basis(sub) if 5<=len(r)<=6])
        except Exception: rings=0
        scored.append((rings,len(c),c))
    scored.sort(reverse=True)
    best=scored[0]
    if best[0]<3:
        sys.exit("ERROR: could not find a glycan fragment (need >=3 pyranose rings). "
                 f"fragments found: {[(s[0],s[1]) for s in scored]}")
    others=[(s[0],s[1]) for s in scored[1:]]
    print(f"fragments: glycan={len(best[2])} atoms/{best[0]} rings; "
          f"other fragments (rings,atoms)={others}")
    return [atoms[i] for i in best[2]]

def read_pdb(path, keep=None):
    out=[]
    for l in open(path):
        if l.startswith(("ATOM","HETATM")):
            a=Atom(l)
            if keep is None or keep(a): out.append(a)
    return out

def bonds(atoms, extra_tol=0.0):
    xyz=np.array([a.xyz for a in atoms])
    d=np.linalg.norm(xyz[:,None]-xyz[None],axis=2)
    g=nx.Graph(); 
    for i,a in enumerate(atoms): g.add_node(i, element=a.element)
    for i in range(len(atoms)):
        for j in range(i+1,len(atoms)):
            cut=COV.get(atoms[i].element,.77)+COV.get(atoms[j].element,.77)+TOL+extra_tol
            if 0.1<d[i,j]<cut: g.add_edge(i,j)
    return g

def group_target_residues(tgt, n_tmpl_res):
    """GLYCAM input: collapse sugar+SO3(+ROH) into template-matching groups.
    Single-residue input (UNL from docking): returns None -> whole-molecule match."""
    names={a.resname for a in tgt}
    if names <= {"UNL","LIG","UNK"} or len({a.resid for a in tgt})==1:
        return None
    """Collapse GLYCAM residues (sugar + its SO3, ROH + first sugar) into
    groups that correspond 1:1 with template residues, using connectivity."""
    g=bonds(tgt)
    # residue -> atom indices
    byres=defaultdict(list)
    for i,a in enumerate(tgt): byres[a.resid].append(i)
    # sugars are residues that are neither ROH nor SO3
    sugars=[r for r in sorted(byres) if tgt[byres[r][0]].resname not in ("ROH","SO3")]
    attach={}  # satellite residue -> sugar residue it is bonded to
    for r in sorted(byres):
        rn=tgt[byres[r][0]].resname
        if rn not in ("ROH","SO3"): continue
        partner=None
        for i in byres[r]:
            for j in g.neighbors(i):
                if tgt[j].resid!=r and tgt[j].resname not in ("ROH","SO3"):
                    partner=tgt[j].resid
        if partner is None: sys.exit(f"ERROR: {rn} residue {r} is not bonded to any sugar")
        attach[r]=partner
    groups=[]
    for s in sugars:
        idx=list(byres[s])
        for sat,par in attach.items():
            if par==s: idx+=byres[sat]
        groups.append(sorted(idx))
    if len(groups)!=n_tmpl_res:
        sys.exit(f"ERROR: target has {len(groups)} sugar groups, template has "
                 f"{n_tmpl_res} residues -- different chain length?")
    return groups

def nerf(C,B,A,r,theta,phi):
    """Place an atom at distance r from A, angle theta (H-A-B), dihedral phi (H-A-B-C)."""
    bc=A-B; bc/=np.linalg.norm(bc)
    n=np.cross(B-C,bc); nn=np.linalg.norm(n)
    if nn<1e-6: return None
    n/=nn
    M=np.stack([bc,np.cross(n,bc),n]).T
    d=np.array([-r*np.cos(theta), r*np.sin(theta)*np.cos(phi), r*np.sin(theta)*np.sin(phi)])
    return A+M@d

def internal(C,B,A,H):
    r=np.linalg.norm(H-A)
    v1=B-A; v2=H-A
    theta=np.arccos(np.clip(np.dot(v1,v2)/(np.linalg.norm(v1)*np.linalg.norm(v2)),-1,1))
    b0=A-B; b1=C-B
    n=np.cross(b1,b0); nn=np.linalg.norm(n)
    if nn<1e-6: return None
    n/=nn; bc=b0/np.linalg.norm(b0)
    y=np.cross(n,bc)
    w=H-A; w-=bc*np.dot(w,bc)
    phi=np.arctan2(np.dot(w,n),np.dot(w,y))
    return r,theta,phi

def h_chain(atoms,g,i):
    """For hydrogen i return (A,B,C): parent heavy A, heavy neighbour B, B's heavy neighbour C."""
    heavy=[n for n in g.neighbors(i) if not atoms[n].is_h]
    if not heavy: return None
    A=heavy[0]
    for B in g.neighbors(A):
        if atoms[B].is_h or B==i: continue
        for C in g.neighbors(B):
            if atoms[C].is_h or C in (A,i): continue
            return A,B,C
    return None

def local_frames(atoms, g):
    """For each H, return (parent, neighbour pair) defining a local frame."""
    out={}
    for i,a in enumerate(atoms):
        if not a.is_h: continue
        heavy=[n for n in g.neighbors(i) if not atoms[n].is_h]
        if not heavy: continue
        p=heavy[0]
        nb=[n for n in g.neighbors(p) if n!=i and not atoms[n].is_h]
        out[i]=(p,nb)
    return out

def frame_axes(origin, a, b):
    e1=a-origin; e1/=np.linalg.norm(e1)
    v=b-origin; v-=e1*np.dot(v,e1)
    nv=np.linalg.norm(v)
    if nv<1e-6: return None
    e2=v/nv; e3=np.cross(e1,e2)
    return np.stack([e1,e2,e3])

def kabsch(P,Q):
    """rotation+translation mapping P onto Q"""
    pc=P.mean(0); qc=Q.mean(0)
    H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    return R, qc-R@pc

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("template"); ap.add_argument("docked")
    ap.add_argument("-o","--output",required=True)
    ap.add_argument("--select",choices=["glycan","phospho"],default="glycan",
                    help="which ligand fragment to remap (default: glycan)")
    ap.add_argument("--chain",default="C")
    ap.add_argument("--segid",default="CARA")
    a=ap.parse_args()

    tmpl=read_pdb(a.template)
    nonprot=read_pdb(a.docked, keep=lambda x: x.resname.upper() not in AA)
    if not nonprot: sys.exit("ERROR: no non-protein residues found in docked file")
    tgt=pick_glycan(nonprot, a.select)

    t_res=sorted({x.resid for x in tmpl})
    print(f"template: {len(tmpl)} atoms, {len(t_res)} residues")
    print(f"docked glycan: {len(tgt)} atoms "
          f"({sum(1 for x in tgt if not x.is_h)} heavy, "
          f"{sum(1 for x in tgt if x.is_h)} H)")

    groups=group_target_residues(tgt, len(t_res))
    whole = groups is None
    if whole:
        print("single-residue input: matching whole molecule by connectivity")
        groups=[list(range(len(tgt)))]
        gid={i:0 for i in range(len(tgt))}
        tgrp={i:0 for i in range(len(tmpl))}
        res_of_group={0:0}
    else:
        gid={}
        for k,idx in enumerate(groups):
            for i in idx: gid[i]=k
        tgrp={}
        for i,x in enumerate(tmpl): tgrp[i]=t_res.index(x.resid)

    # --- heavy-atom graphs, nodes labelled (element, group) ---
    gt=bonds(tmpl); gd=bonds(tgt)
    th=[i for i,x in enumerate(tmpl) if not x.is_h]
    dh=[i for i,x in enumerate(tgt) if not x.is_h]
    print(f"heavy atoms: template {len(th)}, docked {len(dh)}")
    if len(th)!=len(dh):
        sys.exit("ERROR: heavy-atom counts differ -- not the same molecule")

    GT=gt.subgraph(th).copy(); GD=gd.subgraph(dh).copy()
    for n in GT: GT.nodes[n]["lab"]=(tmpl[n].element, tgrp[n])
    for n in GD: GD.nodes[n]["lab"]=(tgt[n].element, gid[n])
    gm=isomorphism.GraphMatcher(GT,GD,
            node_match=isomorphism.categorical_node_match("lab",None))
    if not gm.is_isomorphic():
        sys.exit("ERROR: no heavy-atom isomorphism. Sulfation pattern or linkage "
                 "order probably differs from the template.")
    m=dict(gm.mapping)   # template heavy idx -> docked heavy idx
    print(f"matched {len(m)} heavy atoms by connectivity")

    # --- rebuild hydrogens ---
    tframes=local_frames(tmpl,gt)
    # per-residue rigid fit, used as fallback and for sanity reporting
    fits={}
    for k,idx in enumerate(groups):
        ti=[i for i in th if tgrp[i]==k]
        P=np.array([tmpl[i].xyz for i in ti]); Q=np.array([tgt[m[i]].xyz for i in ti])
        R,t=kabsch(P,Q); fits[k]=(R,t)
        rms=np.sqrt((( (R@P.T).T+t - Q)**2).sum(1).mean())
        if rms>0.6: print(f"  note: residue group {k+1} rigid-fit RMSD {rms:.2f} A")

    newxyz={}
    rebuilt=0; by_frame=0; by_nerf=0; by_rigid=0
    tchain={}
    for i,x in enumerate(tmpl):
        if x.is_h: tchain[i]=h_chain(tmpl,gt,i)
    for i,x in enumerate(tmpl):
        if not x.is_h:
            newxyz[i]=tgt[m[i]].xyz; continue
        p,nb=tframes.get(i,(None,[]))
        placed=False
        # 1) parent has >=2 heavy neighbours -> local orthonormal frame
        if p is not None and len(nb)>=2 and p in m and nb[0] in m and nb[1] in m:
            F=frame_axes(tmpl[p].xyz, tmpl[nb[0]].xyz, tmpl[nb[1]].xyz)
            G=frame_axes(tgt[m[p]].xyz, tgt[m[nb[0]]].xyz, tgt[m[nb[1]]].xyz)
            if F is not None and G is not None:
                newxyz[i]=tgt[m[p]].xyz + G.T@(F@(x.xyz-tmpl[p].xyz))
                placed=True; by_frame+=1
        # 2) terminal H (methyl, hydroxyl, amide) -> internal coordinates
        if not placed and tchain.get(i):
            A,B,C=tchain[i]
            if all(k in m for k in (A,B,C)):
                ic=internal(tmpl[C].xyz,tmpl[B].xyz,tmpl[A].xyz,x.xyz)
                if ic:
                    q=nerf(tgt[m[C]].xyz,tgt[m[B]].xyz,tgt[m[A]].xyz,*ic)
                    if q is not None:
                        newxyz[i]=q; placed=True; by_nerf+=1
        # 3) last resort: residue rigid fit
        if not placed:
            R,t=fits[tgrp[i]]; newxyz[i]=R@x.xyz+t; by_rigid+=1
        rebuilt+=1
    print(f"rebuilt {rebuilt} H: {by_frame} local-frame, {by_nerf} internal-coord, {by_rigid} rigid-fit")

    # --- write output in template order ---
    with open(a.output,"w") as fh:
        for s,(i,x) in enumerate(enumerate(tmpl),start=1):
            c=newxyz[i]; nm=x.name
            nf=f" {nm:<3}" if (len(nm)<4 and len(x.element)==1) else f"{nm:<4}"
            fh.write(f"ATOM  {s:>5} {nf} {x.resname:>3} {a.chain}{x.resid:>4}    "
                     f"{c[0]:8.3f}{c[1]:8.3f}{c[2]:8.3f}  1.00  0.00      "
                     f"{a.segid:<4}{x.element:>2}\n")
        fh.write("END\n")
    print(f"wrote {len(tmpl)} atoms -> {a.output}")

    # --- validation ---
    X=np.array([newxyz[i] for i in range(len(tmpl))])
    go=bonds([type("A",(),{"xyz":X[i],"element":tmpl[i].element,
                           "is_h":tmpl[i].is_h,"name":tmpl[i].name})()
              for i in range(len(tmpl))])
    bad=[]
    for u,v in go.edges():
        d=np.linalg.norm(X[u]-X[v])
        lo,hi=(0.85,1.25) if (tmpl[u].is_h or tmpl[v].is_h) else (1.15,1.95)
        if not lo<d<hi: bad.append((tmpl[u].name,tmpl[v].name,d))
    print(f"bond check: {go.number_of_edges()} bonds, {len(bad)} outside normal range")
    for b in bad[:10]: print(f"   {b[0]}-{b[1]} {b[2]:.2f} A")
    # clash check (nonbonded, different residues)
    D=np.linalg.norm(X[:,None]-X[None],axis=2)
    np.fill_diagonal(D,9)
    cl=0
    for u in range(len(tmpl)):
        for v in range(u+1,len(tmpl)):
            if D[u,v]<1.3 and not go.has_edge(u,v): cl+=1
    print(f"clash check: {cl} nonbonded pairs closer than 1.3 A")

if __name__=="__main__": main()
