#!/usr/bin/env python3
"""Criticality ('lock') rows added to the unrooted triple LP of ../triples_lp/lp3.py.
Critical H: for every edge e and every u in e there is e' with e' & e = {u}  (a_e(u) >= 1).
Rows (all linear in the triple counts T):
  A   : sum_e sum_u (a_e(u)-1) >= 0                        i.e. P_1 >= nK
  B   : sum_e sum_{u!=w in e} (a_e(u)-1)(a_e(w)-1) >= 0
  Rj  : sum_{(e,g),|e&g|=j} sum_{u in e&g} (a_e(u)-1) >= 0 ; Oj : same with u in e-g
Usage: lock3.py n v K [w] [--pairs] [--nolock]"""
import sys, os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../triples_lp"))
import numpy as np
from lp3 import LP, can
def lockrows(M):
    n=M.n; N=M.N; rows=[]; tags=[]
    def new(): return np.zeros(N+2)
    def T(t): return 2+M.id[can(t)]
    P=lambda i:2+M.Nv(i)
    r=new(); r[1]=-n; r[P(1)]+=1; rows.append(r); tags.append("LA")
    r=new(); r[1]=n*(n-1); r[P(1)]-=2*(n-1)
    for t in M.ot:
        if t[0]==0 and t[1]==1 and t[2]==1: r[T(t)]+=1
    rows.append(r); tags.append("LB")
    for j in range(1,n):
        for inside in (1,0):
            r=new(); cnt=j if inside else n-j
            r[P(j)]-=cnt          # sum over u of -1
            for t in M.ot:          # (e,g,e'): |e&g| = t0+t1 = j ; e & e' = {u}
                if t[0]+t[1]!=j: continue
                if inside and t[0]==1 and t[2]==0: r[T(t)]+=1
                if not inside and t[0]==0 and t[2]==1: r[T(t)]+=1
            rows.append(r); tags.append("L%s%d"%("R" if inside else "O",j))
    return np.array(rows),tags
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; n,v,K=a[:3]; w=a[3] if len(a)>3 else 1
    M=LP(n,v,w,"--pairs" in sys.argv); z0,_,y=M.dual(K)
    R,tg=lockrows(M); t1=np.r_[1.,K,y]; vals=R@t1
    print("base margin %.3e"%z0,"lock rows at base optimum:"," ".join("%s=%.3g"%(t,x) for t,x in zip(tg,vals)))
    if "--nolock" not in sys.argv:
        M.R=np.vstack([M.R,R]); M.tags+=tg; z1,mult,y1=M.dual(K)
        print("with lock rows margin %.3e"%z1,"EXCLUDED" if z1<-1e-8 else "open")
