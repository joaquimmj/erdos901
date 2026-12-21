#!/usr/bin/env python3
"""Criticality ('lock') rows for the triple LP rooted at a vertex x (../triples_lp/rlp.py).
a_e(u) = #{e' : e' & e = {u}} >= 1 for every edge e and u in e (critical H).  Rows, split by the root mask of e:
  A0[m]: sum_{e: mask m} sum_{u in e-x} (a_e(u)-1) >= 0 ;  AX: sum_{e ni x} (a_e(x)-1) >= 0
  B0[m]: sum_e sum_{u!=w in e-x} (a_e(u)-1)(a_e(w)-1) >= 0 ;  BX: sum_{e ni x} sum_{u in e-x} (a_e(x)-1)(a_e(u)-1) >= 0
  C[m,j]: sum_{(e,g): masks, |e&g - x| = j} sum_{u in (e&g)-x} (a_e(u)-1) >= 0  and the same with u in e-g-x  (degree-2 x degree-1)
  G[m]  : sum_{(e,g), x in g} ... see code.
Rows are returned in rlp format: [const, coef on unknowns].  Usage: rlock.py n v K d"""
import sys, os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../triples_lp"))
import numpy as np
from rlp import RLP, can
def rows(M):
    n=M.n; N=M.N; out=[]; tags=[]
    def new(c=0.): r=np.zeros(N+1); r[0]=c; return r
    U=lambda t:1+M.id[can(t)]
    def Np(m1,m2,i):
        try: return 1+M.Np(m1,m2,i)
        except KeyError: return None
    def addp(r,m1,m2,i,w):
        k=Np(m1,m2,i)
        if k is not None: r[k]+=w
    bits=lambda m:(m>>2&1,m>>1&1,m&1)
    for m1 in (0,1):
        n1=n-m1; cn=M.cn[m1]
        r=new(-n1*cn)
        for m2 in (0,1):
            if not(m1&m2): addp(r,m1,m2,1,1.)
        out.append(r); tags.append("A0%d"%m1)
        r=new(n1*(n1-1)*cn)
        for m2 in (0,1):
            if not(m1&m2): addp(r,m1,m2,1,-2.*(n1-1))
        for t in M.ot:
            b1,b2,b3=bits(t[0])
            if b1==m1 and not(b1&b2) and not(b1&b3) and t[1]==0 and t[2]==1 and t[3]==1: r[U(t)]+=1
        out.append(r); tags.append("B0%d"%m1)
        # C rows: pair (e,g) with masks m1,mg, |e&g-x|=j ; u in (e&g)-x  (inside) or u in e-g-x (outside)
        for mg in (0,1):
            for j in range(0,n1+1):
                for ins in (1,0):
                    cnt=j if ins else n1-j
                    if cnt==0: continue
                    k=Np(m1,mg,j)
                    if k is None: continue
                    r=new(); r[k]-=cnt
                    for t in M.ot:
                        b1,b2,b3=bits(t[0])
                        if b1!=m1 or b2!=mg or b1&b3 or t[1]+t[2]!=j: continue
                        if ins and t[1]==1 and t[3]==0: r[U(t)]+=1
                        if not ins and t[1]==0 and t[3]==1: r[U(t)]+=1
                    out.append(r); tags.append("C%d%d:%d%s"%(m1,mg,j,"in" if ins else "out"))
    # root lock
    r=new(-M.d); addp(r,1,1,0,1.); out.append(r); tags.append("AX")
    r=new((n-1)*M.d); addp(r,1,0,1,-1.); addp(r,1,1,0,-(n-1.))
    for t in M.ot:
        b1,b2,b3=bits(t[0])
        if (b1,b2,b3)==(1,1,0) and t[1]+t[2]==0 and t[3]==1: r[U(t)]+=1
    out.append(r); tags.append("BX")
    for mg in (0,1):                    # (a_e(x)-1) x_g, e ni x, split by |e&g-x|=j
        for j in range(0,n):
            k=Np(1,mg,j)
            if k is None: continue
            r=new(); r[k]-=1
            for t in M.ot:
                b1,b2,b3=bits(t[0])
                if b1==1 and b2==mg and b3==1 and t[1]+t[2]==j and t[1]+t[3]==0: r[U(t)]+=1
            out.append(r); tags.append("CX%d:%d"%(mg,j))
    return np.array(out),tags
if __name__=="__main__":
    n,v,K,d=map(int,sys.argv[1:5]); M=RLP(n,v,K,d,0,True,rootmax=True); z,l,mu=M.run(); t1=np.r_[1.,M.T]; R,tg=rows(M)
    val=R@t1; sc=np.abs(R[:,1:]).max(1)*K**2+np.abs(R[:,0])
    print("base margin %.2e"%z,"most violated lock rows:",sorted(zip(val/sc,tg))[:6])
    M.add(R,tg); M.act=np.r_[M.act,np.arange(len(M.R)-len(R),len(M.R))]; z,l,mu=M.run(); print(n,v,K,d,"with lock rows margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open",{k:x for k,x in l.items() if k[0] in "ABC"})
