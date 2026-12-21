#!/usr/bin/env python3
"""Extra valid rows of the rooted triple LP when every pair of vertices has codegree in [1,Hm]  (Hm = maximum codegree):
  x_e x_e' (c_A-1) >= 0, x_e x_e' (Hm-c_A) >= 0 ; x_e (c_A-1)(Hm-c_A), x_e (c_A-j)(c_A-j-1) >= 0 ; cubic polynomials of c_A nonnegative on 1..Hm,
A a pair of vertices, in every position relative to the root x and the edges.  Rows are [const | coef of T] as in rlp.py."""
import numpy as np
from math import comb
import os, sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../triples_lp"); from rlp import can
def cubics(h):
    """extreme rays of cubic polynomials nonnegative on the integers 1..h, as coefficients (1,c,c^2,c^3)"""
    P=[]; q=lambda r,s:P.append((s*np.poly1d(r,True)).c[::-1])
    for j in range(1,h): q([j,j+1,1],1.); q([j,j+1,h],-1.)
    for j in range(1,h): q([j,j+1],1.)
    q([1,h],-1.); q([1],1.); q([h],-1.)
    return [np.r_[p,np.zeros(4-len(p))] for p in P]
def rows(L,Hm):
    """L: RLP object"""
    n,v,K,W,N=L.n,L.v,L.K,L.W,L.N; cn=L.cn; out=[]; tags=[]; id=L.id
    def put(e,tag):
        if np.abs(e[1:]).max()>1e-9 or e[0]<-1e-9: out.append(e); tags.append(tag)
    ext={}
    for t in L.ot: ext.setdefault((t[0]>>2&1,t[0]>>1&1,t[1]+t[2]),[]).append(t)
    # pairs of edges (e,e') and a pair A
    for (m1,m2,i),ts in ext.items():
        if m1>m2: continue
        reg=[i,n-m1-i,n-m2-i,W-(2*n-m1-m2-i)]; me=1+L.Np(m1,m2,i)     # both, only e, only e', none
        pats=[(p,q) for p in range(4) for q in range(p,4)]+[(p,-1) for p in range(4)]      # -1: the root
        for p,q in pats:
            tot=reg[p] if q<0 else comb(reg[p],2) if p==q else reg[p]*reg[q]
            if not tot: continue
            c=np.zeros(N+1)
            for t in ts:
                m3=t[0]&1; r3=[t[1],t[3],t[4],n-m3-t[1]-t[3]-t[4]]; k=(r3[p]*m3) if q<0 else comb(r3[p],2) if p==q else r3[p]*r3[q]
                if k: c[1+id[can(t)]]+=k
            for s,b,nm in ((1,-1,"lo"),(-1,Hm,"hi")): e=s*c; e[me]+=b*tot; put(e,f"c{nm}{m1}{m2}:{i}:{p}{q}")
    # one edge e (possibly none) and quadratic / cubic polynomials of c_A
    S1={}                                                     # number of edges by mask
    for m in (0,1):
        for p in range(6):                                    # A: 0 both in e, 1 one in, 2 none in ; 3 root+in, 4 root+out
            if p==5: continue
            tot=[comb(n-m,2),(n-m)*(W-n+m),comb(W-n+m,2),n-m,W-n+m][p]
            if not tot: continue
            M0=np.zeros(N+1); M0[0]=cn[m]*tot; M1=np.zeros(N+1); M2=np.zeros(N+1)
            for i in range(n+1):
                for m2 in (0,1):
                    if i not in L.ir(m,m2): continue
                    k=[comb(i,2),i*(n-m2-i),comb(n-m2-i,2),m2*i,m2*(n-m2-i)][p]
                    if k: M1[1+L.Np(m,m2,i)]+=k
            for t in L.ot:
                if (t[0]>>2&1)!=m: continue
                rr=t[0]>>1&t[0]&1; k=[comb(t[1],2),t[1]*t[4],comb(t[4],2),rr*t[1],rr*t[4]][p]
                if k: M2[1+id[can(t)]]+=k
            for j in range(1,Hm): put(M2-(2*j+1)*M1+j*(j+1)*M0,f"q{m}{p}:{j}")
            put(-M2+(Hm+1)*M1-Hm*M0,f"q{m}{p}:lh"); put(M1-M0,f"l{m}{p}"); put(Hm*M0-M1,f"h{m}{p}")
    for root in (0,1):                                        # A inside the other vertices, or {x,q}
        M=[np.zeros(N+1) for _ in range(4)]; M[0][0]=W if root else comb(W,2); M[1][0]=cn[1]*(n-1) if root else cn[0]*comb(n,2)+cn[1]*comb(n-1,2)
        for m1 in (0,1):
            for m2 in (0,1):
                if root and not(m1 and m2): continue
                for i in L.ir(m1,m2): M[2][1+L.Np(m1,m2,i)]+=i if root else comb(i,2)
        for t in L.ot:
            if root and t[0]!=7: continue
            M[3][1+id[can(t)]]+=t[1] if root else comb(t[1],2)
        for z,p in enumerate(cubics(Hm)): put(sum(a*b for a,b in zip(p,M)),f"C{root}:{z}")
    return np.array(out),tags
