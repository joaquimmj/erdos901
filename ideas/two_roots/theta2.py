#!/usr/bin/env python3
"""max theta = sum_i t_i  s.t. all rows of rlp2.py >= 0, equalities, and t_i <= every valid local polynomial at pivot i (cuts of Blue3, x first, y last),
disaggregated by pivot.  theta* < 1  =>  no such hypergraph (FLOATING POINT, not a proof).
Every primal iterate stays strictly feasible: the start is the max-margin centre, new cuts only lower t_i.  The dual point gives the upper bound.
Usage: theta2.py n v K dx dy c lo hi [w] [-v] [-sFILE] : x (degree dx) first, y (degree dy) last, codegree c, the other degrees in [lo,hi]"""
import os, sys, time, numpy as np, scipy.linalg as sl, scipy.linalg.blas as bl
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","triples_lp"))
from ipm import Margin
def ipm(A,b,c,x0,nr,M=1e4,tol=1e-6,maxit=60,verb=False):
    """max c.x - M tau : A x + b + tau e >= 0, 0 <= tau  (e = 1 on the first nr rows, 0 on the others, which must be satisfiable by the t-variables alone).
    Mehrotra; the primal is feasible from the start thanks to tau, all slacks start at order 1.  Any dual feasible l (A^T l = -c, sum l <= M)
    is dual feasible for the problem without tau, so the bound l.b is valid whatever M is.  returns x, tau, dual bound, l, iterations"""
    m0,n=A.shape; e=np.zeros(m0+1); e[:nr]=1.; e[-1]=1.; A=np.vstack([A,np.zeros(n)]); b=np.r_[b,0.]; A=np.c_[A,e]; c=np.r_[c,-M]; m,n=A.shape
    s0=A[:,:-1]@x0+b; tau=max(1e-9,-s0[:nr].min()*1.0)+1.; x=np.r_[x0,tau]; s=A@x+b; assert s.min()>0,s.min(); l=np.where(e>0,M/(e.sum())*.9,1./n); ub=np.inf; lb=None
    for it in range(maxit):
        s=A@x+b; rd=A.T@l+c; mu=l@s/m; r=np.abs(rd[:-1]).max(); r2=abs(rd[-1])/M
        if verb: print("    ",it,"val %.5f tau %.1e mu*m %.1e rd %.1e %.1e"%(c[:-1]@x[:-1],x[-1],mu*m,r,r2),flush=True)
        if r<1e-7 and r2<1e-7 and l@b<ub: ub=l@b; lb=l
        if r<1e-7 and r2<1e-7 and mu*m<tol: break
        w=l/s; B=np.asfortranarray(A*np.sqrt(w)[:,None]); G=bl.dsyrk(1.,B,trans=1,lower=1); d=np.diag(G).copy(); reg=1e-14
        while True:
            try: H=G.copy(order="F"); H[np.diag_indices(n)]+=reg*d+1e-300; cf=sl.cho_factor(H,lower=True,check_finite=False,overwrite_a=True); break
            except sl.LinAlgError:
                reg*=100
                if reg>1: raise
        def step(rc):       # A dx = ds ; A^T dl = -rd ; l ds + s dl = rc
            q=rd+A.T@(rc/s); dx=sl.cho_solve(cf,q,check_finite=False)
            for _ in range(2): dx+=sl.cho_solve(cf,q-A.T@(w*(A@dx)),check_finite=False)
            ds=A@dx; return dx,ds,(rc-l*ds)/s
        al=lambda v,d: min(1.,1./max(1e-300,(-d/v).max()))
        dx,ds,dl=step(-l*s); ap,ad=al(s,ds),al(l,dl); sg=min(1.,max(1e-5,((s+ap*ds)@(l+ad*dl)/m/mu)**3)); dx,ds,dl=step(sg*mu-l*s-ds*dl*(1. if min(ap,ad)>.05 else 0.))
        ap,ad=al(s,ds),al(l,dl); x=x+(1. if ap>=1 else .99*ap)*dx; l=l+(1. if ad>=1 else .99*ad)*dl
    return x[:-1],x[-1],ub,lb if lb is not None else l,it
class Theta:
    def __init__(s,M,G,verb=False,nkeep=4000):
        s.t0=time.time(); s.M,s.G,s.verb=M,G,verb; G.verb=False; G.tol=-1e9; G.th=0.; s.log=[]
        R=M.R; mx=np.abs(R[:,1:]).max(1)*M.K**2; keep=np.maximum(mx,np.abs(R[:,0]))>1e-10; s.dropped=int((~keep).sum()); s.Ridx=np.where(keep)[0]
        P=s.P=Margin(np.array([e for _,e in M.eq]),np.full(M.N,float(M.K**2))); P.add(R[keep])
        s.tp,s.td,y,_=P.solve(stop=1e-7,maxit=40); s.A=P.A[:,:-1]; s.b=P.b; s.zc=P.Z.T@(y/P.sv-P.y0); s.np=len(G.piv); s.nkeep=nkeep; s.bigM=100.; s.stop=True; s.cuts=[[] for _ in G.piv]; s.pol=[[] for _ in G.piv]
        if verb: print("setup rows",R.shape,"dropped",s.dropped,"margin [%.1e,%.1e] %.0fs"%(s.tp,s.td,time.time()-s.t0),flush=True)
    def T(s,z): return (s.P.y0+s.P.Z@z)*s.P.sv
    def red(s,e): g=e[1:]*s.P.sv; return np.r_[e[0]+g@s.P.y0,g@s.P.Z]
    def addcut(s,i,x):
        """x: 10*nc phi coefficients + 10 psi coefficients at pivot i"""
        G=s.G; qs=sorted(q for j,q in G.T if j==i); e=x[-10:]@G.U[i+1]
        for j,q in enumerate(qs):
            if x[10*j:10*j+10].any(): e=e+x[10*j:10*j+10]@G.T[i,q]
        r=s.red(e); s.cuts[i].append(r); s.pol[i].append(x)
    def simple(s):
        """p = a, b, ab, a(D+1-a)/D, b(D+1-b)/D and sum_g l_g , sum_g a : always valid"""
        from rcrit2 import MON; from blue2 import PM; D=s.G.D
        for i in range(s.np):
            nc=len([1 for j,q in s.G.T if j==i])
            for d in ({(1,0):1.},{(0,1):1.},{(1,1):1.},{(1,0):1+1./D,(2,0):-1./D},{(0,1):1+1./D,(0,2):-1./D}): x=np.zeros(10*nc+10); x[10*nc:]=[d.get(m,0.) for m in MON]; s.addcut(i,x)
            for d in ({(0,0,1):1.},{(0,0,1):1+1./(D-1),(0,0,2):-1./(D-1)}): x=np.zeros(10*nc+10); x[:10*nc]=np.tile([d.get(m,0.) for m in PM],nc); s.addcut(i,x)
    def sep(s,z):
        t1=np.r_[1.,s.T(z)]; v=[]
        for i in s.G.piv: r,x=s.G.pivot(i,t1); v.append(r@t1); s.addcut(i,x)
        return np.array(v)
    def master(s,z,eps):
        """all cuts present ; row generation on the rows of the LP (all of them in the first call).  returns a strictly feasible z, value, dual bound"""
        n=s.A.shape[1]; q=s.np; C=np.vstack([np.array(c) for c in s.cuts]); own=np.repeat(np.arange(q),[len(c) for c in s.cuts]); E=np.zeros((len(C),q)); E[np.arange(len(C)),own]=-1.; sc=np.maximum(1,np.abs(C[:,1:]).max(1))
        CA=np.c_[C[:,1:],E]/sc[:,None]; Cb=C[:,0]/sc; c=np.r_[np.zeros(n),np.ones(q)]; first=not hasattr(s,"act")
        if first: s.act=np.ones(len(s.b),bool)
        cv=lambda z:np.array([min(c[0]+c[1:]@z for c in C) for C in s.cuts])
        while True:
            ix=np.where(s.act)[0]; A=np.vstack([np.c_[s.A[ix],np.zeros((len(ix),q))],CA,np.c_[np.zeros((q,n)),-np.eye(q)]]); b=np.r_[s.b[ix],Cb,np.full(q,1.5)]
            x,tau,ub,l,it=ipm(A,b,c,np.r_[z,np.minimum(cv(z),1.4)-1.],len(ix),M=s.bigM,tol=eps,verb=s.verb>1); s.nit=getattr(s,"nit",0)+it; zn=x[:n]; val=s.A@zn+s.b; bad=np.where((val<-tau-1e-9)&~s.act)[0]
            if s.verb>1: print("   it",it,"tau %.1e sum l %.2e violated %d"%(tau,l[:len(ix)].sum(),len(bad)))
            if l[:len(ix)].sum()>.5*s.bigM: s.bigM*=10; continue
            if not len(bad) or (ub<.9995 and s.stop): s.lam=(ix,l[:len(ix)],l[len(ix):len(ix)+len(C)],own); break
            s.act[bad[np.argsort(val[bad])[:1500]]]=True
        if first or s.act.sum()>2*s.nkeep: k=np.zeros(len(s.b),bool); k[np.argsort(val)[:s.nkeep]]=True; k[ix[np.argsort(-l[:len(ix)])[:s.nkeep//2]]]=True; s.act=k
        v0=s.A@s.zc+s.b; a=max(0.,(( -val)/(v0-val))[val<0].max(initial=0.)); zf=zn+min(1.,1.01*a)*(s.zc-zn)       # pulled back into the feasible set
        return zf,x[n:].sum(),ub,a
    def run(s,tol=5e-4,maxr=60,tl=1e9,stop=True):
        """returns lower and upper bounds of theta*"""
        if s.td<0: return 0.,0.,"base"
        z=s.zc; best=-9.; bz=z; ub=9.; s.stop=stop; s.simple(); v=s.sep(z).sum(); best=v; eps=.3
        for r in range(maxr):
            zn,val,u,al=s.master(z,eps); ub=min(ub,u); v=s.sep(zn).sum()
            if v>best: best,bz=v,zn
            s.log.append((r,val,ub,v,best))
            if s.verb: print("round %d eps %.4f master %.4f ub %.4f | value at point %.4f best %.4f | pull %.1e rows %d it %d %.0fs"%(r,eps,val,ub,v,best,al,s.act.sum(),s.nit,time.time()-s.t0),flush=True)
            z=zn
            if stop and ub<.9995: return best,ub,"EXCLUDED"
            if stop and best>=1.0005: return best,ub,"open"
            if ub-best<tol or time.time()-s.t0>tl: break
            eps=max(2e-5,min(eps*.7,.15*(ub-best)))
        s.z=bz; return best,ub,"EXCLUDED" if ub<.9995 else "open" if best>=1 else "undecided"
def case(a,w=0,verb=False,stop=True,tl=1e9,**k):
    from rlp2 import RLP2, Blue3
    n,v,K,dx,dy,c,lo,hi=a; t=time.time(); M=RLP2(n,v,K,dx,dy,c,hi,w=w,d0=lo,parts=1); G=Blue3(M,hi)
    if verb: print("rows+tables %.0fs"%(time.time()-t),flush=True)
    S=Theta(M,G,verb,**k); r=S.run(stop=stop,tl=tl); return S,r
if __name__=="__main__":
    t=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; S,(lb,ub,why)=case(a[:8],a[8] if len(a)>8 else 0,"-v" in sys.argv,"--full" not in sys.argv); print(*a,"theta* in [%.4f,%.4f]"%(lb,ub),why,"rounds",len(S.log),"%.0fs"%(time.time()-t),flush=True)
