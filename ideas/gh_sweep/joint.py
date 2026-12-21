#!/usr/bin/env python3
"""All roots together.  For every degree value a: z_a = (n_a, T_a), n_a = share of the vertices of degree a, T_a = sum of the rooted triple
counts over these vertices.  Each block satisfies the (homogenised) rows of xgen.cpp, and sum_a T_a comes from ONE unrooted triple count:
sum over x of T^(x)[m; type minus x] = |region m| * T[type] for each of the regions m.
Dual meaning: a potential nu on the rooted types with sum_x nu.T^(x) = 0 for every H, such that nu.T^(x) <= 0 is impossible for each degree.
Dense block interior point for max t : rows >= t.  t* < 0 : excluded (floating point).
Usage: joint.py n v K lo hi [w=0] [--dmin=..] [--dmax=..] [--fam=..] [--stop]"""
import sys, os, time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import numpy as np, scipy.linalg as sl
from xlp import RLP
canu=lambda t:(t[0],)+tuple(sorted(t[1:]))
def links(n,v,ty):
    """for each rooted type: (class of the unrooted type obtained by adding the root, size of the region of the root)"""
    W=v-1; out=[]
    for m,a,b,c,e in ty:
        m1,m2,m3=m>>2&1,m>>1&1,m&1; q={7:a,6:b,5:c,3:e,4:n-m1-a-b-c,2:n-m2-a-b-e,1:n-m3-a-c-e}; q[0]=W-sum(q.values()); q[m]+=1; out.append((canu((q[7],q[6],q[5],q[3])),q[m]))
    return out
class Block:
    def __init__(s,n,v,K,a,w,dmin,dmax=None,fam="all"):
        s.a=a; M=s.M=RLP(n,v,K,a,w,dmin,dmax,fam); s.R=M.R; s.tags=M.tags; s.eq=M.eq; s.N=M.N; s.ty=M.ty
class Joint:
    def __init__(s,n,v,K,degs,w=0,dmin=None,dmax=None,fam="all",verb=False):
        s.n,s.v,s.K=n,v,K; s.degs=degs; low=-(-(v-1)//(n-1)); sv=s.sv=float(K*K); s.B=[Block(n,v,K,a,w,dmin or low,dmax,fam) for a in degs]
        ty=s.B[0].ty; assert all(b.ty==ty for b in s.B); N=s.N=len(ty); s.lk=links(n,v,ty); cl={}
        for i,(u,r) in enumerate(s.lk): cl.setdefault(u,[]).append((i,r))
        L=[]
        for u,q in cl.items():
            i0,r0=q[0]
            for i,r in q[1:]: e=np.zeros(N+1); e[1+i]=1/r; e[1+i0]=-1/r0; L.append(e/np.abs(e).max())
        e=np.zeros(N+1); e[0]=1; L=np.array(L+[e]); s.L=L; s.A=[]; s.Z=[]; s.sc=[]; s.keep=[]; s.LB=[]
        for b in s.B:
            E=np.array([e for _,e in b.eq]); E=np.c_[E[:,0],E[:,1:]*sv]; E/=np.linalg.norm(E,axis=1)[:,None]; U,S,Vt=np.linalg.svd(E); r=(S>1e-10*S[0]).sum(); Z=Vt[r:].T
            R=np.vstack([np.c_[b.R[:,0],b.R[:,1:]*sv],np.eye(N+1)]); sc=np.abs(R).max(1); sc[sc==0]=1; A=(R/sc[:,None])@Z; ok=np.abs(A).max(1)>1e-9; s.Z.append(Z); s.A.append(A[ok]); s.sc.append(sc[ok]); s.keep.append(np.where(ok)[0]); s.LB.append(L@Z)
        G=np.hstack(s.LB); U,S,Vt=np.linalg.svd(G,full_matrices=False); r=(S>1e-9*S[0]).sum(); P=U[:,:r].T/S[:r,None]; s.P=P; s.LB=[P@x for x in s.LB]; e=np.zeros(len(L)); e[-1]=1; s.b=P@e
        if verb: print("blocks",len(degs),"dims",[Z.shape[1] for Z in s.Z],"links",r,"rows",[len(A) for A in s.A],flush=True)
    def solve(s,tol=1e-8,maxit=100,verb=False,stop=False):
        """min -t ; A_a w_a - t >= 0, 1 - t >= 0, sum LB_a w_a = b"""
        nb=len(s.A); A=s.A; B=s.LB; q=len(s.b); w=[np.linalg.lstsq(np.hstack(B),s.b,rcond=None)[0]][0]; ix=np.cumsum([0]+[a.shape[1] for a in A]); w=[w[ix[i]:ix[i+1]].copy() for i in range(nb)]
        m=sum(len(a) for a in A)+1; t=min(min((a@x).min() for a,x in zip(A,w)),1)-1.; eta=np.zeros(q); l=[np.full(len(a),1./m) for a in A]; l0=1./m
        for it in range(maxit):
            z=[a@x-t for a,x in zip(A,w)]; z0=1-t; mu=(sum(x@y for x,y in zip(l,z))+l0*z0)/m
            rd=[a.T@x+b.T@eta for a,x,b in zip(A,l,B)]; rt=1-sum(x.sum() for x in l)-l0; rp=s.b-sum(b@x for b,x in zip(B,w)); dobj=t+mu*m; res=max(max(np.abs(x).max() for x in rd),abs(rt))
            if verb: print(it,"t %.3e gap %.1e rd %.1e rp %.1e"%(t,mu*m,res,np.abs(rp).max()),flush=True)
            if res<1e-9 and mu*m<tol*max(1,10*abs(t)) or (res<1e-8 and mu*m<1e-3*abs(t)): break
            if stop and res<1e-9 and (t>1e-7 or t+mu*m<-1e-7): break
            W=[x/y for x,y in zip(l,z)]; w0=l0/z0; cf=[];V=[]; S=np.zeros((q+1,q+1)); S[q,q]=w0+sum(x.sum() for x in W)
            for a,x,b in zip(A,W,B):
                Hm=(a*x[:,None]).T@a; tr=np.trace(Hm)/len(Hm); dg=np.sqrt(np.diag(Hm)+1e-14*tr); Hm=Hm/dg/dg[:,None]; reg=1e-14
                while True:
                    try: Hm[np.diag_indices(len(Hm))]+=reg; c=sl.cholesky(Hm,lower=True,check_finite=False); break
                    except sl.LinAlgError: reg*=30
                border=np.c_[b.T,-(a.T@x)]                      # columns: eta, t
                Y=sl.solve_triangular(c,border/dg[:,None],lower=True,check_finite=False); cf.append((c,dg)); V.append((Y,border)); S-=Y.T@Y
            S[np.diag_indices(q)]-=1e-15*np.abs(np.diag(S)[:q]).max(); lu=sl.lu_factor(S,check_finite=False)
            hs=lambda i,r: sl.solve_triangular(cf[i][0],sl.solve_triangular(cf[i][0],r/cf[i][1],lower=True,check_finite=False),lower=True,trans=1,check_finite=False)/cf[i][1]
            def kkt(r,g):      # H dw_i + border_i (e;dt) = r_i ; sum border_i^T dw_i + D (e;dt) = g
                y=[hs(i,r[i]) for i in range(nb)]; e=sl.lu_solve(lu,g-sum(V[i][1].T@y[i] for i in range(nb)),check_finite=False); return [y[i]-hs(i,V[i][1]@e) for i in range(nb)],e
            D=S[q,q]+sum((V[i][0][:,q]**2).sum() for i in range(nb))
            def step(rc,rc0):  # l dz + z dl = rc, dz = A dw - dt, A^T dl + B^T de = -rd, -1 dl - dl0 = -rt , B dw = rp ;  unknown e=-de
                r=[rd[i]+A[i].T@(rc[i]/z[i]) for i in range(nb)]; g=np.r_[rp,-rt-0.0]
                g[q]=-(sum((rc[i]/z[i]).sum() for i in range(nb))+rc0/z0)+rt
                dw,e=kkt(r,g)
                for _ in range(2):
                    r2=[r[i]-(A[i].T@(W[i]*(A[i]@dw[i])))-V[i][1]@e for i in range(nb)]; g2=g-sum(V[i][1].T@dw[i] for i in range(nb)); g2[q]-=D*e[q]; d2,e2=kkt(r2,g2); dw=[x+y for x,y in zip(dw,d2)]; e=e+e2
                dt=e[q]; dz=[A[i]@dw[i]-dt for i in range(nb)]; dl=[(rc[i]-l[i]*dz[i])/z[i] for i in range(nb)]; return dw,dt,-e[:q],dz,-dt,dl,(rc0+l0*dt)/z0
            al=lambda x,d: min(1.,1./max(1e-300,(-d/x).max()))
            dw,dt,de,dz,dz0,dl,dl0=step([-x*y for x,y in zip(l,z)],-l0*z0)
            ap=min(min(al(x,d) for x,d in zip(z,dz)),al(np.array([z0]),np.array([dz0]))); ad=min(min(al(x,d) for x,d in zip(l,dl)),al(np.array([l0]),np.array([dl0])))
            m2=(sum((x+ap*dx)@(y+ad*dy) for x,dx,y,dy in zip(z,dz,l,dl))+(z0+ap*dz0)*(l0+ad*dl0))/m; sg=(m2/mu)**3
            dw,dt,de,dz,dz0,dl,dl0=step([sg*mu-x*y-dx*dy for x,y,dx,dy in zip(l,z,dl,dz)],sg*mu-l0*z0-dl0*dz0)
            ap=min(1,.995*min(min(al(x,d) for x,d in zip(z,dz)),al(np.array([z0]),np.array([dz0])))); ad=min(1,.995*min(min(al(x,d) for x,d in zip(l,dl)),al(np.array([l0]),np.array([dl0]))))
            w=[x+ap*d for x,d in zip(w,dw)]; t+=ap*dt; l=[x+ad*d for x,d in zip(l,dl)]; l0+=ad*dl0; eta=eta+ad*de
        s.it=it+1; s.w=w; s.t=t; s.z=[Z@x for Z,x in zip(s.Z,w)]; s.shares={a:float(x[0]) for a,x in zip(s.degs,s.z)}
        s.nu=(s.P.T@eta)@s.L; s.lam=l                               # nu[0]: constant, nu[1:]: potential (per T/K^2)
        return t,t+mu*m
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=dict(x[2:].split("=") for x in sys.argv[1:] if x[:2]=="--" and "=" in x); n,v,K,lo,hi=a[:5]; K=float(o.get("K",K)); K=int(K) if K==int(K) else K; w=a[5] if len(a)>5 else 0; t0=time.time()
    J=Joint(n,v,K,list(range(lo,hi+1)),w,int(o["dmin"]) if "dmin" in o else None,int(o["dmax"]) if "dmax" in o else None,o.get("fam","all"),verb=True); t1=time.time(); r=J.solve(verb="-v" in sys.argv,stop="--stop" in sys.argv)
    print(f"n={n} v={v} K={K} degrees {lo}..{hi} w={w} {o}","t* [%.2e,%.2e]"%r,"EXCLUDED (floating)" if r[1]<0 else "open" if r[0]>0 else "?","it",J.it,"build %.0fs solve %.0fs"%(t1-t0,time.time()-t1),"shares",{k:round(x,3) for k,x in J.shares.items() if x>.001},flush=True)
