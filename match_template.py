#!/usr/bin/env python3
"""
match_template.py -- screen docked/predicted complexes against a library of
CHARMM GAG templates. For each structure, reports which existing CARA.itp it is
chemically identical to (so the topology can be reused), or flags it as needing
a new CHARMM-GUI parameterisation.

Usage:
  match_template.py -t templates/ structure.pdb [more.pdb ...]
  match_template.py -t templates/ 'predictions/*.pdb'
"""
import argparse, glob, os, sys, subprocess, re

def fingerprint(itp):
    rows=[]; inat=False
    for l in open(itp):
        if l.startswith('[ atoms'): inat=True; continue
        if inat and l.startswith('['): break
        if inat:
            q=l.split(';')[0].split()
            if len(q)>=7 and q[0].isdigit(): rows.append((int(q[2]),q[3],q[4]))
    res={}
    for rn,rname,at in rows: res.setdefault(rn,[rname,[]])[1].append(at)
    fp=[]; ns=0; ng=0
    for rn in sorted(res):
        rname,ats=res[rn]
        s=[x for x in ats if re.fullmatch(r'S[2-6]',x)]
        tag={'BGLCA':'GlcA','BGALNA':'GalNAc','AIDOA':'IdoA'}.get(rname,rname)
        if rname=='BGALNA':
            ng+=1
            if s: ns+=1
        fp.append(tag+(f"({s[0]})" if s else ""))
    return "-".join(fp), len(rows), ns, ng

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("-t","--templates",default="templates")
    ap.add_argument("-r","--remap-dir",default=None,
                    help="if set, write the remapped CHARMM GAG for each match here")
    ap.add_argument("--python",default=None,
                    help="interpreter used to run remap_gag.py "
                         "(default: the one running this script)")
    ap.add_argument("--tsv",action="store_true",
                    help="machine-readable: one line per structure, "
                         "<file>TAB<template or NO_MATCH>")
    ap.add_argument("structures",nargs="+")
    a=ap.parse_args()

    here=os.path.dirname(os.path.abspath(__file__))
    remap=os.path.join(here,"remap_gag.py")
    PY=a.python or sys.executable
    chk=subprocess.run([PY,"-c","import numpy, networkx"],
                       capture_output=True,text=True)
    if chk.returncode!=0:
        sys.exit(f"ERROR: {PY} cannot import numpy/networkx, so no structure "
                 f"could be matched.\n{chk.stderr.strip()}\n"
                 "Install them, or pass --python /path/to/an/interpreter.")
    # a GAG template needs both template.pdb and CARA.itp; the PAPS entry has
    # neither a CARA.itp nor a sulfation pattern, so it is not a match candidate
    libs=sorted(d for d in glob.glob(os.path.join(a.templates,"*"))
                if os.path.isfile(os.path.join(d,"template.pdb"))
                and os.path.isfile(os.path.join(d,"CARA.itp")))
    skipped=sorted(os.path.basename(d) for d in glob.glob(os.path.join(a.templates,"*"))
                   if os.path.isdir(d) and d not in libs)
    if not libs: sys.exit(f"no templates under {a.templates}")

    if not a.tsv: print("TEMPLATE LIBRARY")
    if skipped and not a.tsv: print(f"  (not GAG templates, skipped: {', '.join(skipped)})")
    for d in libs:
        if a.tsv: continue
        sig,n,ns,ng=fingerprint(os.path.join(d,"CARA.itp"))
        print(f"  {os.path.basename(d):20s} {n:3d} atoms  {ns}/{ng} GalNAc sulfated")
        print(f"  {'':20s} {sig}")
    if not a.tsv: print()

    files=[]
    for p in a.structures: files += sorted(glob.glob(p)) or [p]
    if a.remap_dir: os.makedirs(a.remap_dir,exist_ok=True)

    unmatched=[]
    for f in files:
        base=os.path.basename(f)
        hit=None; detail=""
        for d in libs:
            out = (os.path.join(a.remap_dir, base.replace(".pdb","")+"_GAG_CHARMM.pdb")
                   if a.remap_dir else "/tmp/_mt.pdb")
            r=subprocess.run([PY,"-I",remap,
                              os.path.join(d,"template.pdb"),f,"-o",out],
                             capture_output=True,text=True)
            if r.returncode!=0 and "Traceback" in r.stderr:
                sys.exit("ERROR: remap_gag.py crashed rather than reporting a "
                         f"chemistry mismatch, on {base}:\n"
                         + r.stderr.strip().splitlines()[-1]
                         + "\nThis is a tooling fault, not a mismatch - "
                           "no structure can be screened until it is fixed.")
            if r.returncode==0 and "matched" in r.stdout:
                hit=os.path.basename(d)
                bad=re.search(r"(\d+) bonds, (\d+) outside",r.stdout)
                cl=re.search(r"(\d+) nonbonded pairs",r.stdout)
                detail=f"bonds_bad={bad.group(2) if bad else '?'} clashes={cl.group(1) if cl else '?'}"
                break
        if a.tsv:
            print(f"{f}\t{hit or 'NO_MATCH'}")
            if not hit: unmatched.append(base)
        elif hit:
            print(f"MATCH   {base}")
            print(f"        -> reuse {hit}/CARA.itp   ({detail})")
        else:
            print(f"NO MATCH {base}")
            print(f"        -> needs its own CHARMM-GUI run")
            unmatched.append(base)

    if a.tsv: return
    print()
    print(f"{len(files)-len(unmatched)}/{len(files)} structures covered by the existing library")
    if unmatched:
        print("new parameterisation needed for:")
        for u in unmatched: print(f"  - {u}")

if __name__=="__main__": main()
