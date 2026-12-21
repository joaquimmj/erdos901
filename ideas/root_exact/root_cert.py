#!/usr/bin/env python3
"""Rooted case (n,v,K,d): floating LP (rows of rgen.cpp), then exact certificate.
Usage: root_cert.py n v K d [w=0] [mode=low|min|max] [--dry]      low: only the pair bound on the degrees; min: every degree >= d; max: every degree <= d"""
import sys, os, time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.path.insert(0,H+"/../triples_lp")
import numpy as np
from rlp import RLP
from check_root import Case
from make_cert import translate, write
def solve(n,v,K,d,w=0,mode="low",verb=False):
    low=-(-(v-1)//(n-1)); d0=d if mode=="min" else low; M=RLP(n,v,K,d,w,True,d0=d0,rootmax=(mode=="max"))
    a=np.abs(M.R[:,1:]).max(1); keep=a>=1e-9; M.R=M.R[keep]; M.tags=[t for t,k in zip(M.tags,keep) if k]          # rows that vanish up to rounding
    z,l,mu=M.run(verb=verb); return M,z,l,d0
if __name__=="__main__":
    a=[x for x in sys.argv[1:] if x[0]!="-"]; n,v,K,d=map(int,a[:4]); w=int(a[4]) if len(a)>4 else 0; mode=a[5] if len(a)>5 else "low"; t=time.time()
    M,z,l,d0=solve(n,v,K,d,w,mode,"-v" in sys.argv); print(f"n={n} v={v} K={K} d={d} w={w} {mode}: floating margin {z:.2e}",f"{len(M.R)} rows, support {len(l)}, {time.time()-t:.0f}s",flush=True)
    if z<-1e-8 and "--dry" not in sys.argv:
        C=Case(n,v,K,d,d0,d if mode=="max" else None); rows=[translate(x) for x in l if x[0]!="U"]; U=[tuple(map(int,x[2:].split(","))) for x in l if x[0]=="U"]
        os.makedirs(H+"/certs",exist_ok=True); p=f"{H}/certs/root_{n}_{v}_{K}_{mode}{d}.json"; z2,ok=write(p,C,rows,U); print("margin on the support %.2e"%z2,"%.0fs"%(time.time()-t))
        if not ok: os.remove(p)
