#!/usr/bin/env python3
"""All-blue-edge inequality conditioned on an edge e0 at the positions P, roots at any fixed positions (moments: cond.cpp, tests: test_cond.py).
For every edge e0 and every order that puts e0 on P the sum over pivots i of a local bound is >= 1, so
   sum_i E[ x_{e0 on P} p_i(a_i,b_i) ] >= Pr[e0 on P] ,   p_i(a,b) = 1,a,b,ab,aa,bb combination >= 1[a,b>=1] on the possible (a,b):
a+b<=D ; if i is in P, e0 itself passes through i: first position of P: b>=1, last: a>=1, otherwise a+b<=D-1."""
import os, sys, ctypes, numpy as np, highspy
from itertools import combinations
from math import comb
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","triples_lp"))
from local2 import ntypes, CACHE
lib=ctypes.CDLL(os.path.join(HERE,"libcond.so")); ip=ctypes.POINTER(ctypes.c_int); dp=ctypes.POINTER(ctypes.c_double)
PQ=[(0,0),(1,0),(0,1),(1,1),(2,0),(0,2)]
def ci(a): a=np.ascontiguousarray(a,np.int32); return a,a.ctypes.data_as(ip)
class Best:
    """min p.mom over quadratics p >= 1[a,b>=1] on a finite domain ; one warm-started LP per domain"""
    def __init__(s,dom,D,box=3.):
        s.A=np.array([[a**i*b**j for i,j in PQ] for a,b in dom],float); s.lo=np.array([float(a>0 and b>0) for a,b in dom]); s.sc=np.array([1.,D,D,D*D,D*D,D*D]); A=s.A/s.sc; h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); m=6
        lp=highspy.HighsLp(); lp.num_col_=m; lp.num_row_=len(dom); lp.col_cost_=np.zeros(m); lp.col_lower_=-box*s.sc; lp.col_upper_=box*s.sc; lp.row_lower_=s.lo; lp.row_upper_=np.full(len(dom),1e30); lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_=np.arange(len(dom)+1)*m; lp.a_matrix_.index_=np.tile(np.arange(m),len(dom)); lp.a_matrix_.value_=A.ravel(); h.passModel(lp)
    def __call__(s,mom):
        s.h.changeColsCost(6,np.arange(6,dtype=np.int32),mom/s.sc); s.h.run(); p=np.array(s.h.getSolution().col_value)/s.sc; p[0]+=max(0.,(s.lo-s.A@p).max())+1e-12; return p
class Cond:
    def __init__(s,M,pos,D):
        """D: bound on every degree ; the roots use their own degree"""
        s.M,s.pos,s.D=M,pos,D; n,v,N=M.n,M.v,M.N; ty,nr=ntypes(M); s.nr=nr; s.ty=ci(np.array(ty).ravel()); s.nt=len(ty); s.rp=ci(pos); deg=[M.d] if nr==1 else [M.cn[1]+M.cn[3],M.cn[2]+M.cn[3]]; s.deg={p:min(D,d) for p,d in zip(pos,deg)}; s.best={}; s.G=[]
        for m0 in range(1<<nr):
            if M.cn[m0]<=0: continue
            p=os.path.join(CACHE,"c_%d_%d_%s_%d_%d.npy"%(n,v,"_".join(map(str,pos)),m0,N))
            if not os.path.exists(p):
                R=np.zeros((v,2,n+1,5,N)); s.init(); lib.cpsi(s.rp[1],m0,R.ctypes.data_as(dp)); q=p+".%d.npy"%os.getpid(); np.save(q,R); os.replace(q,p)
            R=np.load(p,mmap_mode="r"); fr=[q for q in range(v) if q not in pos]; rt=[q for r,q in enumerate(pos) if m0>>r&1]
            P=np.array([sorted(c+tuple(rt)) for c in combinations(fr,n-len(rt))]); I=np.zeros((len(P),v),int); I[np.arange(len(P))[:,None],P]=1; lt=np.cumsum(I,1)-I; s.G.append((m0,R,P,I,lt))
    def init(s): lib.cinit(s.M.n,s.M.v,s.nr,s.M.N,s.nt,s.ty[1])
    def kind(s,i,ip,lt):
        """domain of (a,b) at position i"""
        n,D=s.M.n,s.deg.get(i,s.D); return (D,0) if not ip else (D,1) if lt==0 else (D,2) if lt==n-1 else (D-1,0)
    def poly(s,k,mom):
        if k not in s.best: D,c=k; s.best[k]=Best([(a,b) for a in range(D+1) for b in range(D+1-a) if not (c==1 and b<1) and not (c==2 and a<1)],D)
        return s.best[k](mom)
    def cuts(s,t1,num=20,th=1.0,tol=1e-6):
        """most violated patterns: list of (value, row) with row.t1 = value (normalised by Pr[e0 on P])"""
        T=t1[1:]; n,v,N=s.M.n,s.M.v,s.M.N; out=[]; s.worst=9.
        for m0,R,P,I,lt in s.G:
            w=float(s.M.cn[m0]); mom=np.tensordot(R,T,(4,0))/w; val=np.full((v,2,n+1),np.nan); pol=np.zeros((v,2,n+1,6)); used=np.zeros((v,2,n+1),bool); ix=np.arange(v)[None]; used[np.broadcast_to(ix,I.shape),I,lt]=True
            for i,e,k in zip(*np.where(used)):
                if not mom[i,e,k].any(): mo=np.r_[1.,np.zeros(5)]
                else: mo=np.r_[1.,mom[i,e,k]]
                p=s.poly(s.kind(i,e,k),mo); pol[i,e,k]=p; val[i,e,k]=p@mo
            V=val[ix,I,lt].sum(1); o=np.argsort(V)[:num]; s.worst=min(s.worst,V[o[0]])
            for j in o:
                if V[j]>=th-tol: break
                e=np.zeros(N+1)
                for i in range(v): p=pol[i,I[j,i],lt[j,i]]; e[0]+=p[0]; e[1:]+=p[1:]@R[i,I[j,i],lt[j,i]]/w
                out.append((V[j],e,(s.pos,m0,tuple(P[j]))))
        out.sort(key=lambda x:x[0]); return out
