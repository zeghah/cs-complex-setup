#!/usr/bin/env python3
"""gag_sequence.py -- read a GAG's sequence and sulfation order straight off the
connectivity, independent of residue names, atom names or file format.

Walks the pyranose rings, orders them along the chain from the reducing end, and
reports each sugar's identity (GalNAc / uronic acid) and where its sulfate sits
(ring carbon = 4-O, exocyclic CH2 = 6-O).

Usage:  gag_sequence.py structure.pdb [...]
"""
import argparse, sys
import numpy as np, networkx as nx

COV={"H":0.31,"C":0.76,"N":0.71,"O":0.66,"P":1.07,"S":1.05}
AA={"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
    "MET","PHE","PRO","SER","THR","TRP","TYR","VAL","HSD","HSE","HSP"}

def load(path):
    A=[]
    for l in open(path):
        if not l.startswith(("ATOM","HETATM")): continue
        if l[17:20].strip().upper() in AA: continue
        nm=l[12:16].strip()
        e="".join(c for c in l[76:78].strip().upper() if c.isalpha())
        if e in ("HD","HS"): e="H"
        if e in ("OA","OS"): e="O"
        if e=="SA": e="S"
        if e=="A": e="C"
        if e not in COV:
            g="".join(c for c in nm if c.isalpha()).upper()
            e=g[:2] if g[:2] in COV else (g[:1] if g[:1] in COV else "C")
        A.append((nm,int(l[22:26]),e,
                  np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
    return A

def graph(A):
    X=np.array([a[3] for a in A]); E=[a[2] for a in A]
    D=np.linalg.norm(X[:,None]-X[None],axis=2)
    g=nx.Graph(); g.add_nodes_from(range(len(A)))
    for i in range(len(A)):
        for j in range(i+1,len(A)):
            if 0.1<D[i,j]<COV.get(E[i],.77)+COV.get(E[j],.77)+0.45: g.add_edge(i,j)
    return g,E

def analyse(path):
    A=load(path)
    if not A: return f"{path}: no ligand atoms"
    g,E=graph(A)
    # glycan fragment = largest P-free component
    comps=[c for c in nx.connected_components(g)]
    cand=[c for c in comps if "P" not in [E[i] for i in c]]
    if not cand: return f"{path}: no phosphorus-free fragment"
    frag=max(cand,key=len)
    sub=g.subgraph(frag)
    rings=[set(r) for r in nx.minimum_cycle_basis(sub) if len(r)==6
           and sum(1 for i in r if E[i]=="O")==1]
    if not rings: return f"{path}: no pyranose rings found"
    # classify each ring
    info=[]
    for r in rings:
        exo=set()
        for i in r:
            exo |= {n for n in sub.neighbors(i) if n not in r}
        isgal = any(E[n]=="N" for n in exo)
        # carboxylate: exocyclic C with two O, each terminal
        isura = any(E[n]=="C" and sum(1 for o in sub.neighbors(n) if E[o]=="O")==2
                    for n in exo)
        info.append(dict(ring=r, exo=exo, gal=isgal, ura=isura))
    # ring adjacency through a bridging oxygen
    R=nx.Graph(); R.add_nodes_from(range(len(info)))
    for a in range(len(info)):
        for b in range(a+1,len(info)):
            for o in info[a]["exo"] & info[b]["exo"]:
                if E[o]=="O": R.add_edge(a,b); break
            else:
                for o in info[a]["exo"]:
                    if E[o]!="O": continue
                    if any(n in info[b]["ring"] for n in sub.neighbors(o)):
                        R.add_edge(a,b); break
    ends=[n for n in R if R.degree(n)==1]
    if not nx.is_connected(R) or len(ends)!=2:
        order=list(range(len(info)))
    else:
        # reducing end: terminal ring whose anomeric C keeps a free exocyclic O
        def reducing(n):
            for i in info[n]["ring"]:
                if E[i]!="C": continue
                os_=[o for o in sub.neighbors(i) if E[o]=="O"]
                if len(os_)<2: continue
                for o in os_:
                    if o in info[n]["ring"]: continue
                    linked=any(m in info[k]["ring"] for k in range(len(info))
                               if k!=n for m in sub.neighbors(o))
                    if not linked: return True
            return False
        start=next((e for e in ends if reducing(e)), ends[0])
        order=list(nx.shortest_path(R,start,[e for e in ends if e!=start][0]))
    # sulfate position per sugar
    out=[]
    for n in order:
        d=info[n]; tag="GalNAc" if d["gal"] else ("UronicAcid" if d["ura"] else "?")
        pos=""
        for o in d["exo"]:
            if E[o]!="O": continue
            for s in sub.neighbors(o):
                if E[s]!="S": continue
                # which carbon does the ester O sit on?
                cs=[c for c in sub.neighbors(o) if E[c]=="C"]
                if not cs: continue
                c=cs[0]
                pos = "4S" if c in d["ring"] else "6S"
        # a sulfate on an exocyclic CH2-O (C6) vs a ring carbon (C4)
        for i in list(d["exo"]):
            if E[i]!="C" or i in d["ring"]: continue
            for o in sub.neighbors(i):
                if E[o]!="O": continue
                if any(E[s]=="S" for s in sub.neighbors(o)): pos="6S"
        out.append(tag+(f"({pos})" if pos else ""))
    pat="".join(x[0] for x in
        [("4" if "4S" in t else "6" if "6S" in t else "-") for t in out if t.startswith("GalNAc")])
    return (f"{path}\n  {len(out)}-mer: " + " - ".join(out)
            + f"\n  GalNAc sulfation order (reducing end first): {pat}")

if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("pdb",nargs="+")
    for p in ap.parse_args().pdb: print(analyse(p)); print()
