#!/usr/bin/env python3
"""max theta = sum of the local bounds of pivot.py over all vertices, subject to the joint system of joint.py (all roots together).
theta* < 1 : no such non-2-colourable hypergraph (floating point, NOT a proof).
Usage: jtheta.py n v K lo hi [w=0] [--dmax=D] [--dmin=d] [--K=x] [--nc=6] [--rounds=30] [--fam=..] [-v]"""
import sys, os, time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import numpy as np, bip
from joint import Joint
from pivot import Table, Local
class JT(Joint):
    def phase1(s,verb=False):
        """strictly feasible point of the base system; types forced to zero are removed (facial reduction, floating)"""
        s.zero=[set() for _ in s.B]; s.eqr=[set() for _ in s.B]; s.tight=[a*(s.n-1)==s.v-1 for a in s.degs]      # then codeg(x,y) = 1 for every y: the rows with a form r are equalities
        if any(s.tight): s.reduce()
        for r in range(6):
            nb=len(s.A); w=np.linalg.lstsq(np.hstack(s.LB),s.b,rcond=None)[0]; ix=np.cumsum([0]+[a.shape[1] for a in s.A]); w=[w[ix[i]:ix[i+1]] for i in range(nb)]; tau=[np.ones(len(a)) for a in s.A]
            t=min(min((a@x).min() for a,x in zip(s.A,w)),1)-1.; o=bip.solve(s.A,s.LB,s.b,tau,np.zeros(len(s.b)),w,t,tol=1e-8,verb=verb); s.w1=o["w"]; s.t1=o["t"]
            if verb or 1: print("  phase 1: t* [%.2e,%.2e] it %d"%(o["t"],o["t"]+o["mum"],o["it"]),flush=True)
            if o["t"]+o["mum"]<0: return False
            if o["t"]>1e-7: return True
            new=0
            for i,b in enumerate(s.B):
                z=s.A[i]@o["w"][i]; R=len(b.R)
                for j in np.where((z<1e-7)&(o["l"][i]>1e-4))[0]:
                    k=s.keep[i][j]-R-1
                    if k>=0 and k not in s.zero[i]: s.zero[i].add(int(k)); new+=1
                    if k<-1 and k+R+1 not in s.eqr[i]: s.eqr[i].add(int(k+R+1)); new+=1
            print("  forced: types = 0",{a:len(q) for a,q in zip(s.degs,s.zero) if q},"rows = 0",{a:len(q) for a,q in zip(s.degs,s.eqr) if q},flush=True)
            if not new: return None
            s.reduce()
        return None
    def reduce(s):
        """rebuild the blocks with the equalities T_t = 0 for the forced types"""
        s.A=[];s.Z=[];s.sc=[];s.keep=[];LB=[]; N=s.N
        for b,q,q2 in zip(s.B,s.zero,s.eqr):
            E=np.array([e for _,e in b.eq]); E=np.c_[E[:,0],E[:,1:]*s.sv]; E/=np.linalg.norm(E,axis=1)[:,None]
            for k in q: e=np.zeros(N+1); e[1+k]=1; E=np.vstack([E,e])
            for k in q2: x=np.r_[b.R[k][0],b.R[k][1:]*s.sv]; E=np.vstack([E,x/np.linalg.norm(x)])
            if b.a*(s.n-1)==s.v-1:
                X=np.array([r for r,t in zip(b.R,b.tags) if t[0]!="U" and any(f[0]=="r" for f in t.split(":")[0].split(","))]); X=np.c_[X[:,0],X[:,1:]*s.sv]; X/=np.linalg.norm(X,axis=1)[:,None]; E=np.vstack([E,X]); E=np.linalg.qr(E,mode="r"); E=E[np.abs(E).max(1)>1e-12]
            U,S,Vt=np.linalg.svd(E); r=(S>1e-8*S[0]).sum(); Z=Vt[r:].T; R=np.vstack([np.c_[b.R[:,0],b.R[:,1:]*s.sv],np.eye(N+1)]); sc=np.abs(R).max(1); sc[sc==0]=1; A=(R/sc[:,None])@Z; ok=np.abs(A).max(1)>1e-8
            s.Z.append(Z); s.A.append(A[ok]); s.sc.append(sc[ok]); s.keep.append(np.where(ok)[0]); LB.append(s.L@Z)
        G=np.hstack(LB); U,S,Vt=np.linalg.svd(G,full_matrices=False); r=(S>1e-9*S[0]).sum(); P=U[:,:r].T/S[:r,None]; s.P=P; s.LB=[P@x for x in LB]; e=np.zeros(len(s.L)); e[-1]=1; s.b=P@e
    def attach(s,tab,L,nc):
        s.loc=[Local(b.M,tab,min(L,int(s.K-1)),nc) for b in s.B]; s.pos=s.loc[0].pos; p=s.p=len(s.pos); q=len(s.b); s.cA=[np.zeros((0,Z.shape[1]+p)) for Z in s.Z]; s.cR=[[] for _ in s.B]
        s.A2=[np.hstack([a,np.zeros((len(a),p))]) for a in s.A]; s.B2=[]
        for c in s.LB: B=np.zeros((q+1,c.shape[1]+p)); B[:q,:-p]=c; B[q,-p:]=1; s.B2.append(B)
        s.b2=np.r_[s.b,0.]; s.beta=np.zeros(q+1); s.beta[q]=1
        for i in range(len(s.A)): e=np.zeros((p,s.N+1)); e[:,0]=1.; s.addcut(i,list(range(p)),e)
    def addcut(s,i,ps,rows):
        R=np.c_[rows[:,0],rows[:,1:]*s.sv]; a=np.hstack([R@s.Z[i],np.zeros((len(ps),s.p))]); a[np.arange(len(ps)),s.Z[i].shape[1]+np.array(ps)]=-1; sc=np.maximum(np.abs(a).max(1),1); s.cA[i]=np.vstack([s.cA[i],a/sc[:,None]]); s.cR[i]+=[(p,r) for p,r in zip(ps,rows)]
    def theta(s,verb=False,tol=1e-6):
        A=[np.vstack([a,c]) for a,c in zip(s.A2,s.cA)]; w=[]
        for i,x in enumerate(s.w1):          # start: interior point of the base system, s below all cuts
            u=np.r_[x,np.zeros(s.p)]; c=s.cA[i]; val=c@u; q=s.Z[i].shape[1]; sig=np.array([min(val[j]/-c[j,q+p] for j in np.where(c[:,q+p]<0)[0]) for p in range(s.p)])-.02; w.append(np.r_[x,sig])
        t=sum(x[-s.p:].sum() for x in w); o=bip.solve(A,s.B2,s.b2,[np.zeros(len(a)) for a in A],s.beta,w,t,tmax=100.,tol=tol,verb=verb,mu0=1e-3); s.o=o; s.w=o["w"]; s.z=[Z@x[:-s.p] for Z,x in zip(s.Z,o["w"])]; return o
    def separate(s,eps=1e-6):
        nc=0; tot=0.; val=[]
        for i,(L,z) in enumerate(zip(s.loc,s.z)):
            t1=np.r_[1.,z[1:]/z[0]*s.sv]; ps=[];rows=[]; c=0.
            for p,x in enumerate(s.pos):
                f,e,_=L.solve(x,t1); f=min(f,1.); c+=f
                if z[0]*f<s.w[i][-s.p+p]-eps: ps.append(p); rows.append(e)
            tot+=c*z[0]; val.append(c)
            if ps: s.addcut(i,ps,np.array(rows)); nc+=len(ps)
        return tot,nc,val
def run(n,v,K,lo,hi,w=0,dmax=None,dmin=None,nc=6,rounds=30,fam="all",verb=False,gap=1e-3):
    t0=time.time(); J=JT(n,v,K,list(range(lo,hi+1)),w,dmin,dmax,fam,verb=True); f=J.phase1(verb)
    if f is False: print("EXCLUDED by the base system (floating)"); return J,0.
    J.attach(Table(J.B[0].M,os.environ.get("XCACHE")),(dmax or hi)-1,nc); print("setup %.0fs, positions"%(time.time()-t0),J.pos,flush=True); best=0
    for r in range(rounds):
        t1=time.time(); o=J.theta(verb); t2=time.time(); tot,k,val=J.separate(); best=max(best,tot)
        print("round",r,"theta <= %.5f (dual %.5f, it %d, res %.0e) here %.5f"%(o["t"],o["dual"],o["it"],o["res"],tot),"shares"," ".join("%.2f"%z[0] for z in J.z),"local"," ".join("%.2f"%x for x in val),"cuts",k,"solve %.0fs sep %.0fs total %.0fs"%(t2-t1,time.time()-t2,time.time()-t0),flush=True)
        if not k or o["t"]-tot<gap: break
    print(f"n={n} v={v} K={K} degrees {lo}..{hi} w={w} dmin={dmin} dmax={dmax}: theta* in [{best:.4f},{o['t']:.4f}]","numerical failure" if o["res"]>1e-6 or o["rp"]>1e-7 else "EXCLUDED (floating)" if o["t"]<1-1e-6 else "open",flush=True); return J,o["t"]
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=dict(x[2:].split("=") for x in sys.argv[1:] if x[:2]=="--" and "=" in x); K=float(o.get("K",a[2])); K=int(K) if K==int(K) else K
    run(a[0],a[1],K,a[3],a[4],a[5] if len(a)>5 else 0,int(o["dmax"]) if "dmax" in o else None,int(o["dmin"]) if "dmin" in o else None,int(o.get("nc",6)),int(o.get("rounds",30)),o.get("fam","all"),"-v" in sys.argv)
