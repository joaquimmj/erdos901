#!/usr/bin/env python3
"""Sanity control: on a real non-2-colourable hypergraph (all pairs covered) every row must be >= 0 and F >= 1, for every root.
Usage: control.py n v file"""
import sys, numpy as np
from rooted import Rooted
from test_rooted import counts
n,v=int(sys.argv[1]),int(sys.argv[2]); E=[tuple(map(int,l.replace(","," ").split())) for l in open(sys.argv[3]) if l.strip() and l[0]!="#"]; E=[e for e in E if len(e)==n]; K=len(E); deg=[sum(i in e for e in E) for i in range(v)]; cod=[sum(i in e and j in e for e in E) for i in range(v) for j in range(i)]
print("K",K,"degrees",sorted(deg),"codegrees",min(cod),max(cod)); done=set()
for x in range(v):
    sig=(deg[x],tuple(sorted(sum(x in e and j in e for e in E) for j in range(v) if j!=x)))
    if sig in done: continue
    done.add(sig); M=Rooted(n,v,K,deg[x],0,rootmax=deg[x]==max(deg),Hm=max(cod)); T=counts(M,E,x); r=M.A@T/M.sv+M.c; f,_=M.F(T); M.crit=False; M.poly=None; f2,_=M.F(T)
    print("moment cuts found (must be 0):",len(M.mom3.cuts(T)[0])); print("root",x,"deg",deg[x],"rows",len(r),"min row %.2e"%r.min(),M.L.tags[M.ok[r.argmin()]][:40],"F %.4f (exponential part alone %.4f)"%(f,f2),flush=True)
