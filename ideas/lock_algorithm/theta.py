#!/usr/bin/env python3
"""theta = max of the pseudo-probability of failure of each algorithm over the triple polytope (unrooted, pair-covered LP rows, K edges).
Joint use of several algorithms: maximise the minimum of their failure bounds.  theta < 1 excludes K (floating point only, truncated point sets: see NOTES).
An algorithm = list of (Window, points, value vector): failure bound = sum over its windows of the maximal mean of the value vector
over (pseudo-)measures on the points with the prescribed moments."""
import sys, time, numpy as np, highspy
from window import Window
from lp3 import LP, can
class Master:
    def __init__(s,L,K):
        s.L=L; s.K=K; N=L.N; sv=s.sv=float(K*K); h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
        for q in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(q,1e-9)
        for i in range(N): h.addVar(0.,1e30)
        R=L.R; s.c=R[:,0]+K*R[:,1]; A=R[:,2:]*sv; sc=np.abs(A).max(1); ok=sc>1e-9*np.maximum(1,np.abs(R[:,0])+K*np.abs(R[:,1])); s.A=A[ok]/sc[ok][:,None]; s.c=s.c[ok]/sc[ok]; s.A[np.abs(s.A)<1e-13]=0
        def eq(items,b): h.addRow(b,b,len(items),np.array([i for i,_ in items],np.int32),np.array([x for _,x in items],float))
        eq([(L.Nv(L.n),sv)],K); eq([(L.Nv(i),1.) for i in range(L.i0,L.n+1)],1.)
        for i in range(L.i0,L.n+1):
            d={L.Nv(i):-float(K)}
            for t in L.ot:
                if t[0]+t[1]==i: j=L.id[can(t)]; d[j]=d.get(j,0)+1
            eq(sorted(d.items()),0.)
        s.nv=N; s.act=np.zeros(len(s.A),bool); s.base(np.arange(0,len(s.A),max(1,len(s.A)//500)))
        s.th=s.nv; h.addVar(-1e3,1e3); s.nv+=1; h.changeColCost(s.th,-1.)
    def base(s,J):
        for j in J:
            i=np.nonzero(s.A[j])[0]; s.h.addRow(-s.c[j],1e30,len(i),i.astype(np.int32),s.A[j][i]); s.act[j]=True
    def algorithm(s,wins):
        """wins: list of (w, X, val, weight)"""
        h=s.h; N=s.L.N; obj=[(s.th,-1.)]
        for w,X,val,wt in wins:
            Ph=w.feat(X); m=len(X); r0=h.getNumRow(); sc=np.array([1./max(1.,4.**len(mo)/4) for mo in w.mon])
            for r in range(len(w.mon)):
                c=w.C[r]; i=np.nonzero(c[2:])[0]; b=(c[0]+c[1]*s.K)*sc[r]; h.addRow(b,b,len(i),i.astype(np.int32),-c[2:][i]*s.sv*sc[r])
            P=(Ph*sc).T
            for j in range(m):
                i=np.nonzero(P[:,j])[0]; h.addCol(0.,0.,1e30,len(i),(r0+i).astype(np.int32),P[i,j])
            obj+=[(s.nv+j,wt*float(x)) for j,x in enumerate(val) if x]; s.nv+=m
        h.addRow(0.,1e30,len(obj),np.array([i for i,_ in obj],np.int32),np.array([x for _,x in obj]))
    def solve(s,verb=False,tl=50):
        t0=time.time()
        while True:
            s.h.run(); st=s.h.modelStatusToString(s.h.getModelStatus()); x=np.array(s.h.getSolution().col_value)
            if st!="Optimal": return st,None
            T=x[:s.L.N]; val=s.c+s.A@T; bad=np.where((val<-1e-8)&~s.act)[0]
            if verb: print("   theta %.5f violated %d %.0fs"%(x[s.th],len(bad),time.time()-t0),flush=True)
            if not len(bad): s.T=T*s.sv; return x[s.th],s.T
            if time.time()-t0>tl: return "time %.4f"%x[s.th],None
            s.base(bad[np.argsort(val[bad])[:150]])
def window_alg(L,s,k,tot,big=(3,5,8),mix=True):
    w=Window(L,s,k); X=w.points(tot,big); return [(w,X,w.fails(X),1.)]
def greedy_alg(L,tot=8,big=(6,10)):
    """critical point: sum over the pivot rank of P(some edge last and some edge first at the pivot)"""
    out=[]
    for k in range(L.n-1,L.v-L.n+1):
        w=Window(L,1,k); X=w.points(tot,big); r,b=w.idx[0,1],w.idx[1,1]; out.append((w,X,(X[:,r]>0)&(X[:,b]>0),1.))
    return out
if __name__=="__main__":
    v=int(sys.argv[1]); K=int(sys.argv[2]); L=LP(5,v,0,True)
    for a in sys.argv[3:]:
        t0=time.time(); M=Master(L,K); name=[]
        for b in a.split("+"):
            if b=="g": M.algorithm(greedy_alg(L))
            else:
                s,k,tot=map(int,b.split(",")); M.algorithm(window_alg(L,s,k,tot))
        th,T=M.solve(); print("v",v,"K",K,"alg",a,"theta",th if isinstance(th,str) else "%.5f"%th,"%.0fs"%(time.time()-t0),flush=True)
