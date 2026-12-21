#!/usr/bin/env python3
"""FUSION: joint LP over all degree classes (../root_exact/joint.py) + best local all-blue-edge inequalities (family.py) inside the LP.

For every degree value a: n_a = share of the vertices of degree a, T_a = sum of their rooted triple counts / v.  Constraints:
  rooted rows (homogenised by n_a) >= 0 ;  sum_a T_a comes from one unrooted triple count ;  sum_a n_a = 1 ; optional bounds on the n_a v ;
  for every class a and every root position p:   blue_{a,p} = max{ lo.lam : lam>=0, A^T lam = C (n_a,T_a) } >= th0 n_a - s_a ,  s_a >= 0.
(blue_{a,p} is the smallest value over all valid local inequalities, written with its inner dual variables lam.)
Solved: V(th0) = max sum_a (th0 n_a - s_a) = th0 - min sum s_a.   V(1) < 1  <=>  excluded.  theta* = largest th0 with V(th0) = th0
(theta* <= V(th0) for every th0 >= theta*, hence the descent th0 <- V(th0)).  FLOATING POINT, NOT A PROOF.
Block interior point: per class the Schur complement of the local multipliers z is added to the normal matrix, then one Schur
complement for the coupling.  State saved after each iteration, so that short processes can resume.
Usage: fuse.py n v K D [a=lo..hi list] [p=0,20] [g=m|mp] [merge=0] [w=0] [th=1.0] [tl=seconds] [st=statefile] [nmin=9:17,5:0] [nmax=5:1]
       [K=36.5] [nocouple] [noblue] [one=a]  (one=a : single root of degree a, no coupling)  [full=1]"""
import sys, os, time, pickle, numpy as np, scipy.linalg as sl
from scipy.sparse import identity, vstack
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from xlp import RLP, can
from place2 import Place
from family import family
canu=lambda t:(t[0],)+tuple(sorted(t[1:]))
def links(n,v,ty):
    """rooted type -> (unrooted type, size of the region that contains the root)"""
    W=v-1; out=[]
    for m,a,b,c,e in ty:
        m1,m2,m3=m>>2&1,m>>1&1,m&1; q={7:a,6:b,5:c,3:e,4:n-m1-a-b-c,2:n-m2-a-b-e,1:n-m3-a-c-e}; q[0]=W-sum(q.values()); q[m]+=1; out.append((canu((q[7],q[6],q[5],q[3])),q[m]))
    return out
def typical(M):
    """expected triple counts of a random hypergraph with these edge numbers: natural scale of each unknown"""
    from math import comb, factorial as F
    n,W=M.n,M.W; T=np.zeros(M.N); C=lambda k: comb(W,k)
    for t in M.ty:
        m,a,b,c,e=t; m1,m2,m3=m>>2&1,m>>1&1,m&1; n1,n2,n3=n-m1,n-m2,n-m3; g=[a,b,c,e,n1-a-b-c,n2-a-b-e,n3-a-c-e]; g.append(W-sum(g)); x=F(W)
        for u in g: x//=F(u)
        cn=M.cn; r=cn[m1]*cn[m2]*cn[m3]*x/(C(n1)*C(n2)*C(n3)); p=lambda i,k1,k2: C(k1)*comb(k1,i)*comb(W-k1,k2-i)/C(k1)/C(k2)
        if m1==m2 and a+b==n1: r+=cn[m1]*cn[m3]*p(a+c,n1,n3)
        if m1==m3 and a+c==n1: r+=cn[m1]*cn[m2]*p(a+b,n1,n2)
        if m2==m3 and a+e==n2: r+=cn[m1]*cn[m2]*p(a+b,n1,n2)
        if m1==m2==m3 and a==n1: r+=cn[m1]
        T[M.id[t]]=r
    return T
tri=lambda L,B,tr=0: sl.solve_triangular(L,B,lower=True,trans=tr,check_finite=False)
class Fam:
    """one root position for one class: arrow matrix in (z_1..z_I, c), c = multiplier of the blue row"""
    def __init__(s,bl,Z,sv,th0,p,box):
        s.th0=th0; s.b=[]; s.p=p
        for A,lo,C,i in bl:
            I=identity(A.shape[1],format='csr'); A=vstack([A,I,-I]).tocsr(); lo=np.r_[lo,np.full(2*A.shape[1],-box)]      # |z| <= box*c : bounded multipliers, still valid inequalities
            G=np.c_[C[:,0],C[:,1:]*sv]@Z; s.b.append(dict(A=A.tocsr(),At=A.T.tocsr(),lo=lo,G=G,i=i))
        s.n0=Z[0]; s.off=np.cumsum([0]+[len(b["lo"]) for b in s.b]); s.zo=np.cumsum([0]+[b["A"].shape[1] for b in s.b]); s.nl=s.off[-1]+1; s.nz=s.zo[-1]+1
    # tilde A = [A_i, -lo_i] and e_c for beta ; v=(z,c), lam=(lam_i, beta)
    def Av(s,v): return np.r_[np.concatenate([b["A"]@v[s.zo[k]:s.zo[k+1]]-v[-1]*b["lo"] for k,b in enumerate(s.b)]),v[-1]]
    def At(s,l): return np.r_[np.concatenate([b["At"]@l[s.off[k]:s.off[k+1]] for k,b in enumerate(s.b)]),l[-1]-sum(b["lo"]@l[s.off[k]:s.off[k+1]] for k,b in enumerate(s.b))]
    def G(s,y): return np.r_[np.concatenate([b["G"]@y[:-1] for b in s.b]),-s.th0*(s.n0@y[:-1])+y[-1]]        # y=(w_a,s_a)
    def Gt(s,v): r=sum(b["G"].T@v[s.zo[k]:s.zo[k+1]] for k,b in enumerate(s.b))-s.th0*v[-1]*s.n0; return np.r_[r,v[-1]]
    def factor(s,w):
        """w = lam/sigma ; returns G^T Q^-1 G"""
        s.L=[]; p=len(s.n0); g=np.r_[-s.th0*s.n0,1.]; q=w[-1]; P=np.zeros((p+1,p+1)); cr=g.copy()
        for k,b in enumerate(s.b):
            wi=w[s.off[k]:s.off[k+1]]; A,At=b["A"],b["At"]; B=A.copy(); B.data=B.data*np.repeat(wi,np.diff(A.indptr)); Q=(At@B).toarray(); d=np.sqrt(np.diag(Q))+1e-150; Q=Q/d/d[:,None]; reg=1e-13
            while True:
                try: Q[np.diag_indices(len(Q))]+=reg; L=sl.cholesky(Q,lower=True,check_finite=False); break
                except sl.LinAlgError: reg*=30
            h=-(At@(wi*b["lo"])); X=tri(L,np.c_[b["G"],h]/d[:,None]); Y,u=X[:,:-1],X[:,-1]; P[:p,:p]+=Y.T@Y; cr[:p]-=Y.T@u; q+=(wi*b["lo"]**2).sum()-u@u; s.L.append((L,d,u))
        s.q=max(q,1e-300); s.cr=cr; return P+np.outer(cr,cr)/s.q
    def solve(s,r):
        """Q^-1 r"""
        t=[tri(L,r[s.zo[k]:s.zo[k+1]]/d) for k,(L,d,u) in enumerate(s.L)]; c=(r[-1]-sum(x@u for x,(L,d,u) in zip(t,s.L)))/s.q
        return np.r_[np.concatenate([tri(L,x-c*u,1)/d for x,(L,d,u) in zip(t,s.L)]),c]
class Fuse:
    ncor=4
    def __init__(s,n,v,K,degs,D,pos=(0,),gv="m",merge=0,w=0,th0=1.,couple=True,blue=True,nmin={},nmax={},full=True,fam="all",verb=True,dmin=None,box=100.):
        t0=time.time(); s.n,s.v,s.K,s.degs,s.D,s.th0=n,v,K,degs,D,th0; low=-(-(v-1)//(n-1)) if dmin is None else dmin; s.sv=[]; s.Z=[];s.A=[];s.h=[];s.fam=[];s.B=[];s.keep=[];s.sc=[]; s.M=[]; cl=None
        Rs={}
        for a in degs:
            M=RLP(n,v,K,a,w,low,D,fam); N=M.N; s.M.append(M)
            if cl is None:
                s.ty=M.ty; cl={}; L=[]
                for i,(u,r) in enumerate(links(n,v,M.ty)): cl.setdefault(u,[]).append((i,r))
                if couple:
                    for u,q in cl.items():
                        i0,r0=q[0]
                        for i,r in q[1:]: e=np.zeros(N+1); e[1+i]=1/r; e[1+i0]=-1/r0; L.append(e/np.abs(e).max())
                e=np.zeros(N+1); e[0]=1; L=np.array(L+[e]); s.L=L
            assert M.ty==s.ty
            sv=np.maximum(typical(M),.1); s.sv.append(sv)
            E=np.array([e for _,e in M.eq]); E=np.c_[E[:,0],E[:,1:]*sv]; E/=np.linalg.norm(E,axis=1)[:,None]; U,S,Vt=np.linalg.svd(E); r=(S>1e-10*S[0]).sum(); Z=Vt[r:].T
            R=np.vstack([np.c_[M.R[:,0],M.R[:,1:]*sv],np.eye(N+1)]); sc=np.abs(R).max(1); sc[sc==0]=1; A=(R/sc[:,None])@Z; ok=(np.abs(A).max(1)>1e-9)&(np.r_[np.abs(M.R[:,1:]).max(1),np.ones(N+1)]>1e-9); sc=np.abs(R).sum(1); sc[sc==0]=1; A=(R/sc[:,None])@Z            # rows that are zero up to rounding are dropped
            A=A[ok]; h=np.zeros(len(A)); A=np.c_[A,np.zeros(len(A))]; s.keep.append(np.where(ok)[0]); s.sc.append(sc[ok]); ex=[]; hx=[np.zeros(0)]
            if a in nmin: ex.append(np.r_[Z[0],0]); hx.append([-nmin[a]/v])
            if a in nmax: ex.append(np.r_[-Z[0],0]); hx.append([nmax[a]/v])
            ex.append(np.r_[np.zeros(Z.shape[1]),1.]); hx.append([0.]); s.A.append(np.vstack([A]+[np.array(ex)])); s.h.append(np.r_[h,np.concatenate(hx)]); s.Z.append(Z); s.B.append(np.c_[np.c_[L[:,0],L[:,1:]*sv]@Z,np.zeros(len(L))])
            fs=[]
            if blue:
                for p in pos: P=Place(M,p); fs.append(Fam(family(P,v,D,a,gv,merge,full),Z,sv,th0,p,box))
            s.fam.append(fs)
        Gm=np.hstack(s.B); U,S,Vt=np.linalg.svd(Gm,full_matrices=False); r=(S>1e-9*S[0]).sum(); s.P=U[:,:r].T/S[:r,None]; s.B=[s.P@x for x in s.B]; e=np.zeros(len(s.L)); e[-1]=1; s.b=s.P@e; s.x=None
        if verb: print("classes",degs,"dims",[Z.shape[1] for Z in s.Z],"links",r,"rows",sum(map(len,s.A)),"local rows",sum(f.nl for g in s.fam for f in g),"build %.0fs"%(time.time()-t0),flush=True)
    def start(s):
        nb=len(s.A); ix=np.cumsum([0]+[a.shape[1] for a in s.A]); y=np.concatenate([np.r_[Z.T@(np.ones(len(Z))/nb),0.] for Z in s.Z]); GB=np.hstack(s.B); y+=np.linalg.lstsq(GB,s.b-GB@y,rcond=None)[0]; y=[y[ix[i]:ix[i+1]].copy() for i in range(nb)]
        for q in y: q[-1]=1.
        r=[np.maximum(a@q+h,.1) for a,q,h in zip(s.A,y,s.h)]; l=[np.full(len(a),1e-3) for a in s.A]; v=[[np.zeros(f.nz) for f in g] for g in s.fam]; la=[[np.full(f.nl,1e-2) for f in g] for g in s.fam]; sg=[[np.full(f.nl,.1) for f in g] for g in s.fam]
        s.x=dict(y=y,r=r,l=l,v=v,la=la,sg=sg,eta=np.zeros(len(s.b)),it=0)
    def solve(s,tol=1e-5,maxit=150,tl=1e9,verb=True,save=None,early=None):
        t0=time.time(); A,B,h,F=s.A,s.B,s.h,s.fam; nb=len(A); q=len(s.b)
        if s.x is None: s.start()
        X=s.x; m=sum(map(len,A))+sum(f.nl for g in F for f in g); al=lambda x,d: min(1.,1./max(1e-300,(-d/x).max()))
        while X["it"]<maxit:
            y,r,l,v,la,sg,eta=[X[k] for k in("y","r","l","v","la","sg","eta")]
            rp1=[a@u+c-z for a,u,c,z in zip(A,y,h,r)]; rp2=[[f.At(x)-f.G(y[i]) for f,x in zip(F[i],la[i])] for i in range(nb)]; rp3=sum(b@u for b,u in zip(B,y))-s.b
            e=[np.r_[np.zeros(a.shape[1]-1),1.] for a in A]; rd=[e[i]-A[i].T@l[i]-sum(f.Gt(u) for f,u in zip(F[i],v[i]))-B[i].T@eta for i in range(nb)]; rs=[[f.Av(u)-z for f,u,z in zip(F[i],v[i],sg[i])] for i in range(nb)]
            mu=(sum(a@b for a,b in zip(l,r))+sum(a@b for g,k in zip(la,sg) for a,b in zip(g,k)))/m
            pobj=sum(u[-1] for u in y); dobj=eta@s.b-sum(a@b for a,b in zip(l,h)); mx=lambda L: max([np.abs(z).max() for z in L if len(z)]+[0]); ep=max(mx(rp1),mx([z for g in rp2 for z in g]),np.abs(rp3).max()); ed=max(mx(rd),mx([z for g in rs for z in g]))
            s.val=(s.th0-pobj,s.th0-dobj); s.err=(ep,ed); s.shares={a:float(Z[0]@u[:-1]) for a,Z,u in zip(s.degs,s.Z,y)}
            if verb: print("%3d V primal %.6f dual %.6f mu %.1e rp %.1e rd %.1e  %.0fs"%(X["it"],s.th0-pobj,s.th0-dobj,mu,ep,ed,time.time()-t0),flush=True)
            if ep<1e-7 and ed<1e-7 and abs(pobj-dobj)<tol and mu*m<10*tol: s.done=True; return s.val
            if early and ed<1e-7 and s.th0-dobj<early: s.done=True; return s.val          # the dual point already proves (numerically) V < early
            if time.time()-t0>tl: s.done=False; break
            Pm=[]; 
            for i in range(nb):
                a=A[i]; H_=(a*(l[i]/r[i])[:,None]).T@a
                for f,x,z in zip(F[i],la[i],sg[i]): H_+=f.factor(x/z)
                tr=np.trace(H_)/len(H_); d=np.sqrt(np.diag(H_)+1e-14*tr); H_=H_/d/d[:,None]; reg=1e-14
                while True:
                    try: H_[np.diag_indices(len(H_))]+=reg; c=sl.cholesky(H_,lower=True,check_finite=False); break
                    except sl.LinAlgError: reg*=30
                Pm.append((c,d))
            Ps=lambda i,u: (tri(Pm[i][0],tri(Pm[i][0],(u.T/Pm[i][1]).T),1).T/Pm[i][1]).T
            Y=[tri(Pm[i][0],B[i].T/Pm[i][1][:,None]) for i in range(nb)]; S=sum(u.T@u for u in Y); S[np.diag_indices(q)]+=1e-14*np.diag(S).max(); Sc=sl.cho_factor(S,lower=True,check_finite=False)
            def core(R1,R2,R3):     # -H dy + G'dv + B'de = R1 ; Q dv + G dy = R2 ; B dy = R3
                R=[R1[i]-sum(f.Gt(f.solve(u)) for f,u in zip(F[i],R2[i])) for i in range(nb)]; pr=[Ps(i,R[i]) for i in range(nb)]; de=sl.cho_solve(Sc,R3+sum(B[i]@pr[i] for i in range(nb)),check_finite=False)
                dy=[Ps(i,B[i].T@de)-pr[i] for i in range(nb)]; dv=[[f.solve(u-f.G(dy[i])) for f,u in zip(F[i],R2[i])] for i in range(nb)]; return dy,dv,de
            def newton(tl_,tla):    # l dr + r dl = tl_ ; la dsg + sg dla = tla
                R1=[rd[i]-A[i].T@((tl_[i]-l[i]*rp1[i])/r[i]) for i in range(nb)]; R2=[[rp2[i][j]+f.At((tla[i][j]-la[i][j]*rs[i][j])/sg[i][j]) for j,f in enumerate(F[i])] for i in range(nb)]; R3=-rp3
                dy,dv,de=core(R1,R2,R3)
                for _ in range(2):
                    e1=[R1[i]+A[i].T@((l[i]/r[i])*(A[i]@dy[i]))-sum(f.Gt(u) for f,u in zip(F[i],dv[i]))-B[i].T@de for i in range(nb)]; e2=[[R2[i][j]-f.At(la[i][j]/sg[i][j]*f.Av(dv[i][j]))-f.G(dy[i]) for j,f in enumerate(F[i])] for i in range(nb)]; e3=R3-sum(B[i]@dy[i] for i in range(nb))
                    a1,a2,a3=core(e1,e2,e3); dy=[p+k for p,k in zip(dy,a1)]; dv=[[p+k for p,k in zip(g,j)] for g,j in zip(dv,a2)]; de=de+a3
                dr=[A[i]@dy[i]+rp1[i] for i in range(nb)]; dl=[(tl_[i]-l[i]*dr[i])/r[i] for i in range(nb)]; ds=[[f.Av(u)+z for f,u,z in zip(F[i],dv[i],rs[i])] for i in range(nb)]; dla=[[(tla[i][j]-la[i][j]*ds[i][j])/sg[i][j] for j in range(len(F[i]))] for i in range(nb)]
                return dy,dv,de,dr,dl,ds,dla
            def steps(dr,dl,ds,dla):
                ap=min([al(x,d) for x,d in zip(r,dr)]+[al(x,d) for g,k in zip(la,dla) for x,d in zip(g,k)]); ad=min([al(x,d) for x,d in zip(l,dl)]+[al(x,d) for g,k in zip(sg,ds) for x,d in zip(g,k)]); return ap,ad
            dy,dv,de,dr,dl,ds,dla=newton([-a*b for a,b in zip(l,r)],[[-a*b for a,b in zip(g,k)] for g,k in zip(la,sg)]); ap,ad=steps(dr,dl,ds,dla)
            m2=(sum((a+ap*b)@(c+ad*d) for a,b,c,d in zip(r,dr,l,dl))+sum((a+ap*b)@(c+ad*d) for g1,g2,g3,g4 in zip(la,dla,sg,ds) for a,b,c,d in zip(g1,g2,g3,g4)))/m; sig=min(1.,max((m2/mu)**3,1e-4),X.setdefault('sig',.6)); tm=sig*mu; k=1. if min(ap,ad)>.1 else 0.
            c1=[tm-a*b-k*c*d for a,b,c,d in zip(l,r,dl,dr)]; c2=[[tm-a*b-k*c*d for a,b,c,d in zip(*g)] for g in zip(la,sg,dla,ds)]; dy,dv,de,dr,dl,ds,dla=newton(c1,c2); ap,ad=steps(dr,dl,ds,dla)
            def clip(x,dx,z,dz,a1,a2): p=(x+a1*dx)*(z+a2*dz); return np.where(p<.1*tm,.1*tm-p,np.where(p>10*tm,np.maximum(10*tm-p,-10*tm),0.))
            for _ in range(s.ncor):          # centrality correctors
                a1,a2=min(1.,ap*1.5+.1),min(1.,ad*1.5+.1); t1=[x+clip(a,b,c,d,a1,a2) for x,a,b,c,d in zip(c1,r,dr,l,dl)]; t2=[[x+clip(a,b,c,d,a1,a2) for x,a,b,c,d in zip(*g)] for g in zip(c2,la,dla,sg,ds)]; N_=newton(t1,t2); b1,b2=steps(N_[3],N_[4],N_[5],N_[6])
                if b1+b2<ap+ad+.02: break
                dy,dv,de,dr,dl,ds,dla=N_; ap,ad=b1,b2; c1,c2=t1,t2
            g_=min(ap,ad); X["sig"]=max(.05,X["sig"]*.5) if g_>.8 else min(.9,X["sig"]*2) if g_<.4 else X["sig"]
            if verb=="all": print("     sig %.1e ap %.3f ad %.3f"%(sig,ap,ad))
            ap=min(1.,.99*ap); ad=min(1.,.99*ad)
            X.update(y=[a+ap*b for a,b in zip(y,dy)],r=[a+ap*b for a,b in zip(r,dr)],la=[[a+ap*b for a,b in zip(*g)] for g in zip(la,dla)],l=[a+ad*b for a,b in zip(l,dl)],v=[[a+ad*b for a,b in zip(*g)] for g in zip(v,dv)],sg=[[a+ad*b for a,b in zip(*g)] for g in zip(sg,ds)],eta=eta+ad*de,it=X["it"]+1)
            if save: pickle.dump((s.th0,X),open(save+".tmp","wb")); os.replace(save+".tmp",save)
        s.done=X["it"]>=maxit; return s.val
def parse(argv):
    a=[x for x in argv if "=" not in x]; o=dict(x.split("=",1) for x in argv if "=" in x); return a,o
def nb(x): return {int(q.split(":")[0]):float(q.split(":")[1]) for q in x.split(",")} if x else {}
def main(argv):
    a,o=parse(argv); n,v,K,D=map(int,a[:4]); fl=a[4:]
    if "K" in o: K=float(o["K"]); K=int(K) if K==int(K) else K
    low=int(o.get("low",-(-(v-1)//(n-1)))); degs=[int(o["one"])] if "one" in o else [int(x) for x in o["a"].split(",")] if "a" in o else list(range(low,D+1)); th=float(o.get("th",1)); st=o.get("st"); X=None
    if st and os.path.exists(st): th,X=pickle.load(open(st,"rb"))
    nmin=nb(o.get("nmin","")); nmax=nb(o.get("nmax",""))
    if "one" not in o and "a" not in o and "nocouple" not in fl: nmin.setdefault(D,1)                  # a vertex of degree D is present
    J=Fuse(n,v,K,degs,D,tuple(int(x) for x in o.get("p","0").split(",")),o.get("g","m"),int(o.get("merge",0)),int(o.get("w",0)),th,"one" not in o and "nocouple" not in fl,"noblue" not in fl,nmin,nmax,o.get("full","1")=="1",dmin=low if "low" in o else None,box=float(o.get("box",100))); J.x=X
    t=time.time(); r=J.solve(tol=float(o.get("tol",1e-5)),tl=float(o.get("tl",1e9)),save=st,verb="all" if "vv" in fl else "q" not in fl,early=float(o["early"]) if "early" in o else None)
    print(" ".join(argv),"| V(%.4f) in [%.5f,%.5f]"%(th,min(r),max(r)),"err %.0e %.0e"%J.err,"EXCLUDED (floating)" if J.done and max(r)<th-1e-4 and th<=1 else "V<th" if J.done and max(r)<th-1e-4 else "feasible" if J.done and min(r)>th-1e-4 else "unfinished","it",J.x["it"],"%.0fs"%(time.time()-t),"shares*v",{k:round(x*v,2) for k,x in J.shares.items()},flush=True); return J,r
if __name__=="__main__": main(sys.argv[1:])
