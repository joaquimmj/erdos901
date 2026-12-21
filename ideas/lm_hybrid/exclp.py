#!/usr/bin/env python3
"""max of F(T) (expcut.py) over the triple LP (rows of ideas/triples_lp).  F < 1 on the whole polytope excludes K edges on v vertices (floating point).
Usage: exclp.py n v K [w] [--nopairs] [-v]"""
import sys, os, time, numpy as np, highspy
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../triples_lp"); from lp3 import LP, can
from expcut import Exp
class ExcLP:
    def __init__(s,n,v,w=1,pairs=True): s.L=LP(n,v,w,pairs); s.n,s.v=n,v
    def setup(s,K):
        L=s.L; n,N=s.n,L.N; s.K=K; sv=float(K*K); s.sv=sv; R=L.R; A=R[:,2:]*sv; c=R[:,0]+R[:,1]*K; tot=np.abs(R[:,0])+np.abs(R[:,1])*K; sc=np.abs(A).max(1); ok=sc>1e-9*np.maximum(1,tot)
        s.A=A[ok]/sc[ok][:,None]; s.c=c[ok]/sc[ok]; s.A[np.abs(s.A)<1e-13]=0; s.keep=np.where(ok)[0]; s.sc=sc[ok]; eq=[]
        def E(items,b): e=np.zeros(N+1); [e.__setitem__(i,e[i]+x) for i,x in items]; eq.append((e,b))
        E([(L.Nv(n),sv)],K); E([(L.Nv(i),1.) for i in range(L.i0,n+1)],1.)
        for i in range(L.i0,n+1): E([(L.id[can(t)],1.) for t in L.ot if t[0]+t[1]==i]+[(L.Nv(i),-float(K))],0.)
        s.eq=eq; h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
        for k in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(k,1e-9)
        for i in range(N): h.addVar(0.,1e30)
        h.addVar(-10.,10.); h.changeColCost(N,-1.)
        for e,b in eq: i=np.nonzero(e)[0]; h.addRow(b,b,len(i),i.astype(np.int32),e[i])
        s.act=np.zeros(len(s.A),bool); s.cuts=[]; s.rows=[]; s.add(np.arange(0,len(s.A),max(1,len(s.A)//600)))
        s.X=Exp(n,K); id=L.id; s.i1=L.Nv(1) if 1>=L.i0 else None; s.iA=[id.get(can((1,0,0,k))) for k in range(n-1)]; s.iB=[id.get(can((0,1,1,k))) for k in range(n)]
    def add(s,J):
        for j in J:
            i=np.nonzero(s.A[j])[0]; s.h.addRow(-s.c[j],1e30,len(i),i.astype(np.int32),s.A[j][i]); s.act[j]=True; s.rows.append(j)
    def F(s,T):
        """value and supergradient cut  z <= g.T + g0"""
        N1=max(T[s.i1]*s.sv,1e-6); g=lambda ix:np.array([T[i]*s.sv if i is not None else 0. for i in ix]); TA,TB=g(s.iA),g(s.iB); u,du=s.X.up(N1); l,(c1,cA,cB)=s.X.loss(N1,TA,TB)
        e=np.zeros(s.L.N+1); e[s.i1]+=(du-c1)*s.sv; g0=u-du*N1
        for c,ix in ((cA,s.iA),(cB,s.iB)):
            for x,i in zip(c,ix):
                if i is not None: e[i]-=x*s.sv
        return u-l,e,g0
    def solve(s,verb=False,maxr=400,tol=1e-5):
        N=s.L.N; best=-9; t0=time.time()
        for r in range(maxr):
            s.h.run(); st=s.h.getModelStatus()
            if st==highspy.HighsModelStatus.kInfeasible: s.z=-9; return -9.,None
            if st!=highspy.HighsModelStatus.kOptimal: print("status",st,flush=True); return 9.,None
            x=np.array(s.h.getSolution().col_value); T,z=x[:N],x[N]; val=s.A@np.r_[T] + s.c; val[s.act]=0; bad=np.where(val<-1e-8)[0]; f,e,g0=s.F(T); 
            if verb and r%5==0: print(r,"z %.5f F %.5f viol %d min %.1e rows %d %.0fs"%(z,f,len(bad),val.min(),s.h.getNumRow(),time.time()-t0),flush=True)
            if len(bad): s.add(bad[np.argsort(val[bad])[:200]])
            if z>f+tol: e=-e; e[N]=1.; i=np.nonzero(e)[0]; s.h.addRow(-1e30,g0,len(i),i.astype(np.int32),e[i]); s.rows.append(("F",e,g0))
            elif not len(bad): break
        s.T=T; return z,T*s.sv
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; t0=time.time(); M=ExcLP(a[0],a[1],a[3] if len(a)>3 else 1,"--nopairs" not in sys.argv); M.setup(a[2]); z,T=M.solve("-v" in sys.argv)
    if T is None: print(*a,"LP infeasible (excluded without the cut, floating)" if z<0 else "?")
    else:
        N=[T[M.L.Nv(i)] for i in range(M.L.i0,a[0]+1)]; N1=T[M.i1]; print(*a[:3],"max F = %.5f"%z,"EXCLUDED (floating)" if z<1-1e-6 else "open","N_i",np.round(N,1),"up %.3f"%M.X.up(N1)[0],"%.0fs"%(time.time()-t0),flush=True)
