#!/usr/bin/env python3
"""Row and column generation version of theta.py.  Hard windows: the state measure is carried by the failing states only
(every colouring of A fails).  Then the greedy bound theta_g (sum of P(critical at rank k)) is maximised: theta < 1 excludes.
The gain of an algorithm is measured by the decrease of theta_g."""
import sys, time, numpy as np, highspy
from window import Window
from lp3 import LP, can
from theta import Master
PEN=30.
class CG(Master):
    def __init__(s,L,K): super().__init__(L,K); s.F=[]; s.obj=[]
    def family(s,w,X,val=None):
        """val None: hard window (X = failing states only)"""
        h=s.h; N=s.L.N; P=w.feat(X); sc=1/np.maximum(1.,np.array([4.**len(mo)/4 for mo in w.mon])); P=P*sc; r0=h.getNumRow()
        for r in range(len(w.mon)):
            c=w.C[r]; i=np.nonzero(c[2:])[0]; h.addRow(*[(c[0]+c[1]*s.K)*sc[r]]*2,len(i),i.astype(np.int32),-c[2:][i]*s.sv*sc[r])
        for r in range(len(w.mon)):
            for sg in (1.,-1.): h.addCol(PEN,0.,1e30,1,np.array([r0+r],np.int32),np.array([sg])); s.nv+=1
        s.F.append([w,X,P,np.zeros(len(X)) if val is None else np.asarray(val,float),r0,np.zeros(len(X),bool),0. if val is None else 1.])
        t=X.sum(1); s.cols(len(s.F)-1,np.argsort(t,kind="stable")[:len(w.mon)*3])
    def cols(s,f,J):
        w,X,P,val,r0,act,ob=s.F[f]
        for j in J:
            i=np.nonzero(P[j])[0]; idx=(r0+i).astype(np.int32); x=P[j,i]
            if ob and val[j] and s.R is not None: idx=np.r_[idx,np.int32(s.R)]; x=np.r_[x,val[j]]
            s.h.addCol(0.,0.,1e30,len(idx),idx,x); act[j]=True; s.nv+=1
    R=None
    def objective(s): s.R=s.h.getNumRow(); s.h.addRow(0.,1e30,1,np.array([s.th],np.int32),np.array([-1.]))
    def solve(s,verb=False,tl=50,tol=1e-6):
        t0=time.time(); it=0
        while True:
            s.h.run(); st=s.h.modelStatusToString(s.h.getModelStatus())
            if st!="Optimal":
                s.h.clearSolver(); s.h.run(); st=s.h.modelStatusToString(s.h.getModelStatus())
                if st!="Optimal": return st,None
            sol=s.h.getSolution(); x=np.array(sol.col_value); y=np.array(sol.row_dual); T=x[:s.L.N]; val=s.c+s.A@T; bad=np.where((val<-1e-8)&~s.act)[0]; new=0; it+=1
            obj=s.h.getObjectiveValue(); s.pen=obj+x[s.th]
            for f,(w,X,P,vl,r0,act,ob) in enumerate(s.F):
                red=-(P@y[r0:r0+P.shape[1]])-(ob*vl*y[s.R] if s.R is not None else 0); J=np.where((red<-tol)&~act)[0]
                if len(J): J=J[np.argsort(red[J])[:80]]; s.cols(f,J); new+=len(J)
            if verb and it%10==1: print("   it",it,"theta %.5f pen %.1e rows %d cols %d %.0fs"%(x[s.th],s.pen,len(bad),new,time.time()-t0),flush=True)
            if len(bad): s.base(bad[np.argsort(val[bad])[:150]])
            if not len(bad) and not new: s.T=T*s.sv; return x[s.th],s.pen
            if time.time()-t0>tl: return "unfinished %.4f"%x[s.th],s.pen
def add_greedy(M,tot=14,big=(20,28,37)):
    M.objective(); L=M.L
    for k in range(L.n-1,L.v-L.n+1):
        w=Window(L,1,k); X=w.points(tot,big); M.family(w,X,(X[:,w.idx[0,1]]>0)&(X[:,w.idx[1,1]]>0))
def add_window(M,s,k,tot,big=(10,16,24,37)):
    if s>=3: big=(8,16)
    w=Window(M.L,s,k); X=w.points(tot,big); X=X[w.fails(X)]; M.family(w,X)
if __name__=="__main__":
    v=int(sys.argv[1]); K=int(sys.argv[2]); L=LP(5,v,0,True)
    for a in sys.argv[3:]:
        t0=time.time(); M=CG(L,K); add_greedy(M)
        if a!="-":
            for b in a.split("+"): add_window(M,*map(int,b.split(",")))
        th,p=M.solve("-v" in sys.argv); print("v",v,"K",K,"windows",a,"theta_g",th if isinstance(th,str) else "%.5f"%th,"pen %.1e"%p,"%.0fs"%(time.time()-t0),flush=True)
