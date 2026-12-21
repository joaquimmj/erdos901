#!/usr/bin/env python3
"""joint.py plus the local inequality of pivot.py: one variable s[a,i] per degree a and position i, bounded above by every valid local
polynomial on the triple counts of the roots of degree a, and sum s >= th (th = 1: true for every non-2-colourable hypergraph).
Usage: jpivot.py n v K lo hi [w=0] [--dmax=D] [--dmin=d] [--th=1] [--nc=6] [--rounds=30]      (floating point)"""
import sys, os, time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import numpy as np
from joint import Joint
from pivot import Table, Local
class JP(Joint):
    def attach(s,tab,L,nc,th):
        """extends every block by the variables s[a,i]; the last link row becomes sum s = th"""
        s.loc=[Local(b.M,tab,min(L,int(s.K-1)),nc) for b in s.B]; s.pos=s.loc[0].pos; p=len(s.pos); s.p=p; s.sscale=1./p; q=len(s.b); s.b=np.r_[s.b,th]; s.cut=[[] for _ in s.B]
        for i in range(len(s.A)):
            s.A[i]=np.hstack([s.A[i],np.zeros((len(s.A[i]),p))]); B=np.zeros((q+1,s.LB[i].shape[1]+p)); B[:q,:-p]=s.LB[i]; B[q,-p:]=1.; s.LB[i]=B
        s.P=np.vstack([np.hstack([s.P,np.zeros((len(s.P),1))]),np.r_[np.zeros(s.P.shape[1]),1.]]); s.L=np.vstack([s.L,np.zeros(s.L.shape[1])])
        s.Zs=[np.block([[Z,np.zeros((len(Z),p))],[np.zeros((p,Z.shape[1])),np.eye(p)]]) for Z in s.Z]; s.Z=s.Zs
        # s <= trivial bounds keep the problem bounded: indicator <= 1 -> s[a,i] <= n_a
        for i in range(len(s.A)):
            e=np.zeros((p,s.N+1)); e[:,0]=1.; s.addcut(i,list(range(p)),e)
    def addcut(s,i,ps,rows):
        """row . (n_a, T_a) - s[a,p] >= 0"""
        R=np.c_[rows[:,0],rows[:,1:]*s.sv,np.zeros((len(ps),s.p))]; R[np.arange(len(ps)),s.N+1+np.array(ps)]=-1; sc=np.abs(R).max(1); s.A[i]=np.vstack([s.A[i],(R/sc[:,None])@s.Z[i]]); s.sc[i]=np.r_[s.sc[i],sc]; s.cut[i]+=[(p,r) for p,r in zip(ps,rows)]
    def separate(s,eps=1e-6):
        nc=0; tot=0.; val=[]
        for i,(L,z) in enumerate(zip(s.loc,s.z)):
            if z[0]<1e-9: val.append(0.); continue
            t1=np.r_[1.,z[1:s.N+1]/z[0]*s.sv]; ps=[];rows=[]; c=0.
            for p,x in enumerate(s.pos):
                f,e,_=L.solve(x,t1); f=min(f,1.); c+=f
                if z[0]*f<z[s.N+1+p]-eps: ps.append(p); rows.append(e)
            tot+=c*z[0]; val.append(c)
            if ps: s.addcut(i,ps,np.array(rows)); nc+=len(ps)
        return tot,nc,val
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=dict(x[2:].split("=") for x in sys.argv[1:] if x[:2]=="--" and "=" in x); n,v,K,lo,hi=a[:5]; w=a[5] if len(a)>5 else 0; t0=time.time(); K=float(o.get("K",K)); K=int(K) if K==int(K) else K
    D=int(o["dmax"]) if "dmax" in o else None; J=JP(n,v,K,list(range(lo,hi+1)),w,int(o["dmin"]) if "dmin" in o else None,D,o.get("fam","all"),verb=True); tab=Table(J.B[0].M,os.environ.get("XCACHE")); J.attach(tab,(D or hi)-1,int(o.get("nc",6)),float(o.get("th",1))); print("setup %.0fs, positions"%(time.time()-t0),J.pos,flush=True)
    for r in range(int(o.get("rounds",30))):
        t1=time.time(); l,h=J.solve(tol=1e-7,verb="-v" in sys.argv); t2=time.time()
        if h<0: print("round",r,"t* [%.1e,%.1e]"%(l,h),"EXCLUDED (floating)","%.0fs"%(time.time()-t0),flush=True); break
        tot,nc,val=J.separate(); print("round",r,"t* [%.1e,%.1e]"%(l,h),"shares"," ".join("%.2f"%z[0] for z in J.z),"sum of the local bounds %.4f"%tot,"per degree"," ".join("%.2f"%x for x in val),"cuts",nc,"solve %.0fs sep %.0fs total %.0fs"%(t2-t1,time.time()-t2,time.time()-t0),flush=True)
        if not nc or (tot>=float(o.get("th",1))-1e-5): print("open: the local bounds sum to >= th"); break
