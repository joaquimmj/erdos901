#!/usr/bin/env python3
"""Cutting planes from the greedy colouring for the rooted LP: order of the vertices with the root at position r and an edge e0 on
the positions P, the rest at random.  a_i = #edges last at i, b_i = #edges first at i ; some i has a_i b_i >= 1, so
x_e0 (sum_i min(a_i, b_i, a_i b_i) - 1) >= 0.  Usage: rcrit.py n v K d [w] [--pairs] [-v]"""
import sys, numpy as np
from itertools import combinations
from math import comb, factorial as F
from rlp import RLP, can
class Crit:
    def __init__(s,M,rs=(0,)):
        n,v,W=M.n,M.v,M.W; s.M=M; C=np.array([[comb(a,b) if a>=b>=0 else 0 for b in range(n+2)] for a in range(v+1)],float); g=lambda A,b: C[A,b] if b>=0 else np.zeros(A.shape)
        s.G=[]; pos=np.arange(v)
        for r in rs:
            for m0 in (0,1):
                n0=n-m0; R=W-n0; P=[p for p in combinations([q for q in range(v) if q!=r],n0)]
                if len(P)>25000: P=[P[j] for j in np.random.default_rng(1).choice(len(P),25000,replace=False)]
                ip=np.zeros((len(P),v),int); ip[np.arange(len(P))[:,None],np.array(P)]=1; lt=np.cumsum(ip,1)-ip; gt=n0-lt-ip
                ql=pos-(pos>r)-lt; qg=W-lt-gt-ip-ql-(pos!=r)*(1-ip); isr=pos==r; bef=(pos>r); aft=(pos<r); A={};B={};AB={}
                def acc(D,ix,X):
                    if X.any(): D[ix]=D.get(ix,0)+X
                for mf in (0,1):
                    nf=n-mf; ir=M.ir(m0,mf)
                    for k in ir:
                        d=comb(n0,k)*comb(R,nf-k); ix=M.Np(m0,mf,k)
                        for D,L,Q,ok in ((A,lt,ql,bef),(B,gt,qg,aft)):
                            X=np.where(ip==1,g(L,k-1)*g(Q,nf-k),g(L,k)*g(Q,nf-k-1))/d
                            X=X*(~isr) if not mf else np.where(isr,g(L,k)*g(Q,nf-k)/d,X*ok)
                            acc(D,ix,X)
                fr=lambda *a: F(a[0])/np.prod([float(F(q)) for q in a[1:]])
                for t in M.ot:
                    mm,a,b,c,d=t
                    if mm>>2!=m0: continue
                    mf,mg=mm>>1&1,mm&1; nf,ng=n-mf,n-mg
                    if mf and mg:
                        if a+d: continue
                        z=fr(n0,b,c,n0-b-c)*fr(R,nf-b,ng-c,R-nf-ng+b+c); X=isr*g(lt,b)*g(gt,c)*g(ql,nf-b)*g(qg,ng-c)/z
                    else:
                        if a+d!=1: continue
                        f0,g0=nf-1-b,ng-1-c
                        z=fr(n0,1,b,c,n0-1-b-c)*fr(R,f0,g0,R-f0-g0) if a else fr(n0,b,c,n0-b-c)*fr(R,1,f0,g0,R-f0-g0-1)
                        X=np.where((ip==1)==(a==1),g(lt,b)*g(gt,c)*g(ql,f0)*g(qg,g0),0)/z*(~isr)
                        if mf: X=X*bef
                        if mg: X=X*aft
                    acc(AB,M.id[can(t)],X)
                s.G.append((r,m0,M.Np(m0,m0,n0),P,(A,B,AB)))
    def cuts(s,T,num=40):
        rows=[];tags=[]; s.worst=0
        for r,m0,i0,P,Ds in s.G:
            V=[sum(T[i]*X for i,X in D.items()) for D in Ds]; st=np.stack(V); ch=st.argmin(0); val=st.min(0).sum(1)/T[i0]-1; o=np.argsort(val)[:num]; s.worst=min(s.worst,val[o[0]])
            for j in o:
                if val[j]>-1e-6: break
                e=np.zeros(s.M.N+1); e[1+i0]=-1
                for c,D in enumerate(Ds):
                    m=ch[j]==c
                    for i,X in D.items(): e[1+i]+=X[j][m].sum()
                rows.append(e); tags.append("G:%d,%d:%s;%s"%(r,m0,",".join(map(str,P[j])),"".join("abm"[c] for c in ch[j])))
        if s.verb: print("   crit worst %.4f cuts %d"%(s.worst,len(rows)),flush=True)
        return rows,tags
    verb=False
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; M=RLP(*a[:4],a[4] if len(a)>4 else 0,"--pairs" in sys.argv); G=Crit(M); G.verb="-v" in sys.argv
    z,l,mu=M.run(verb=G.verb,cuts=G.cuts); print(*a,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open",len(M.R),flush=True)
