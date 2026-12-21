#!/usr/bin/env python3
"""max theta : rows of the triple LP (rlp.py one root, rlp2.py two roots) >= 0, equalities, and for EVERY listed placement P of the roots
   theta <= sum_i t_{P,i} ,  t_{P,i} <= every valid local polynomial of local2.py at pivot i.
theta* < 1  =>  no such hypergraph.  FLOATING POINT, not a proof.
The master is an interior point with an exact penalty on the rows, so the primal is feasible from the start and any dual point gives a valid upper bound.
Usage: theta3.py n v K d              lo hi places [w=..] [cond=places] [-v] [--full]   one root of degree d,     places: 0,20,...
       theta3.py n v K dx dy c        lo hi places [w=..] [-v] [--full]      two roots, codegree c,    places: 0:20,0:1,..."""
import os, sys, time, numpy as np, scipy.linalg as sl, scipy.linalg.blas as bl
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","triples_lp")); sys.path.insert(0,HERE)
from ipm import Margin
from rcrit2 import MON
from local2 import Local2, PM
from cond import Cond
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
    def __init__(s,M,Ls,verb=False,nkeep=4000,conds=(),ncut=20):
        s.conds=list(conds); s.X=[]; s.Xtag=[]; s.ncut=ncut; s.worst=9.
        s.t0=time.time(); s.M,s.Ls,s.verb=M,Ls,verb; s.log=[]; s.nkeep=nkeep; s.bigM=100.; s.stop=True; s.nit=0
        R=np.vstack([M.R,np.c_[np.zeros(M.N),np.eye(M.N)]])      # the triple counts themselves are >= 0
        mx=np.abs(R[:,1:]).max(1)*M.K**2; keep=np.maximum(mx,np.abs(R[:,0]))>1e-10; s.dropped=int((~keep).sum()); ix=np.where(keep)[0]      # rows that are zero up to rounding are dropped
        E=np.array([e for _,e in M.eq]); s.implicit=[]
        for it in range(8):             # facial reduction: rows that vanish on the whole feasible set become equalities
            P=s.P=Margin(E,np.full(M.N,float(M.K**2)))
            a=R[ix][:,1:]*P.sv; c0=R[ix][:,0]+a@P.y0; az=np.abs(a@P.Z).max(1); om=np.maximum(np.abs(a).max(1),np.abs(R[ix][:,0])); cst=az<=1e-9*om; bad=cst&(c0<-1e-7*om)
            if bad.any(): s.tp=s.td=-float((-c0/om)[bad].max()); s.why="constant row < 0"; break
            ix=ix[~cst]; P.add(R[ix]); assert len(P.keep)==len(ix); s.tp,s.td,y,l=P.solve(tol=1e-9,maxit=60); l=l*P.sc
            if verb: print("  facial step",it,"rows",len(ix),"free dimension",P.Z.shape[1],"margin [%.2e,%.2e]"%(s.tp,s.td),flush=True)
            if s.tp>1e-6 or s.td<-1e-7: break
            val=P.A[:,:-1]@(P.Z.T@(y/P.sv-P.y0))+P.b; z=(l>1e-4*l.max())&(val<1e-6); s.implicit+=list(ix[z]); E=np.vstack([E,R[ix[z]]/np.maximum(np.abs(R[ix[z]][:,1:]).max(1),1e-300)[:,None]]); ix=ix[~z]
        s.rowid=ix; s.A=P.A[:,:-1]; s.b=P.b; s.zc=P.Z.T@(y/P.sv-P.y0) if s.td>=0 else None
        s.grp=[]; s.gid={}; s.own=[]; s.C=[]; s.pol=[]; s.active=[]; s.ub=9.
        if verb: print("setup rows",R.shape,"dropped",s.dropped,"implicit equalities",len(s.implicit),"margin [%.1e,%.1e] %.0fs"%(s.tp,s.td,time.time()-s.t0),flush=True)
    def T(s,z): return (s.P.y0+s.P.Z@z)*s.P.sv
    def addcut(s,p,i,ph,ps):
        e=s.Ls[p].row(i,ph,ps); g=e[1:]*s.P.sv; s.C.append(np.r_[e[0]+g@s.P.y0,g@s.P.Z]); s.own.append(s.gid[p,i]); s.pol.append((ph,ps))
    def activate(s,p):
        """placement p enters the master, with its simple cuts"""
        new=[(p,i) for i in s.Ls[p].piv]; s.active.append(p)
        for x in new: s.gid[x]=len(s.grp); s.grp.append(x)
        s.simple(new)
    def simple(s,grp):
        """a, b, ab, a(D+1-a)/D, b(D+1-b)/D, sum_g l, sum_g l(D-l)/(D-1) : always valid"""
        for p,i in grp:
            L=s.Ls[p]; D=L.D; nc=len(L.by[i])
            for d in ({(1,0):1.},{(0,1):1.},{(1,1):1.},{(1,0):1+1./D,(2,0):-1./D},{(0,1):1+1./D,(0,2):-1./D}): s.addcut(p,i,np.zeros((nc,10)),np.array([d.get(m,0.) for m in MON]))
            for d in ({(0,0,1):1.},{(0,0,1):1+1./(D-1),(0,0,2):-1./(D-1)}): s.addcut(p,i,np.tile([d.get(m,0.) for m in PM],(nc,1)),np.zeros(10))
    def sep(s,z,places=None,add=True):
        """value of the placements at z ; adds the best local polynomials of the active ones as cuts"""
        t1=np.r_[1.,s.T(z)]; places=s.active if places is None else places; v=np.zeros(len(places))
        for k,p in enumerate(places):
            for i in s.Ls[p].piv:
                x,ph,ps=s.Ls[p].solve(i,t1); v[k]+=x
                if add: s.addcut(p,i,ph,ps)
        return v
    def csep(s,z,places=None):
        """adds the most violated e0-conditioned cuts ; returns the least value"""
        t1=np.r_[1.,s.T(z)]; w=[]
        for k,Q in enumerate(s.conds):
            if places is not None and k not in places: continue
            for V,e,tag in Q.cuts(t1,s.ncut,th=max(1.02,s.ub if s.ub<8 else 1.2)): g=e[1:]*s.P.sv; s.X.append(np.r_[e[0]+g@s.P.y0,g@s.P.Z]); s.Xtag.append(tag)
            w.append(Q.worst)
        return min(w) if w else 9.
    def tval(s,z):
        v=np.array(s.C)[:,1:]@z+np.array(s.C)[:,0]; t=np.full(len(s.grp),np.inf); np.minimum.at(t,np.array(s.own),v); return t
    def master(s,z,eps):
        n=s.A.shape[1]; q=len(s.grp); np_=len(s.active); C=np.array(s.C); own=np.array(s.own); sc=np.maximum(1,np.abs(C[:,1:]).max(1)); E=np.zeros((len(C),q+1)); E[np.arange(len(C)),own]=-1.; CA=np.c_[C[:,1:],E]/sc[:,None]; Cb=C[:,0]/sc
        S=np.zeros((np_,n+q+1)); S[:,-1]=-1.
        for j,(p,i) in enumerate(s.grp): S[s.active.index(p),n+j]=1.
        X=np.array(s.X).reshape(-1,n+1); xs=np.maximum(1,np.abs(X[:,1:]).max(1)) if len(X) else np.ones(0); XA=np.c_[X[:,1:],np.zeros((len(X),q)),-np.ones(len(X))]/xs[:,None]; Xb=X[:,0]/xs
        c=np.zeros(n+q+1); c[-1]=1.; first=not hasattr(s,"act"); up=np.c_[np.zeros((q,n)),-np.eye(q),np.zeros((q,1))]
        if first: s.act=np.ones(len(s.b),bool)
        while True:
            ix=np.where(s.act)[0]; A=np.vstack([np.c_[s.A[ix],np.zeros((len(ix),q+1))],CA,up,S,XA]); b=np.r_[s.b[ix],Cb,np.full(q,1.5),np.zeros(np_),Xb]; t0=np.minimum(s.tval(z),1.4)-1.; th=min(sum(t0[j] for j,(p,i) in enumerate(s.grp) if p==P) for P in s.active); th=min([th]+list(X[:,0]+X[:,1:]@z))-1.
            x,tau,ub,l,it=ipm(A,b,c,np.r_[z,t0,th],len(ix),M=s.bigM,tol=eps,verb=s.verb>1); s.nit+=it; zn=x[:n]; val=s.A@zn+s.b; bad=np.where((val<-tau-1e-9)&~s.act)[0]
            if l[:len(ix)].sum()>.5*s.bigM: s.bigM*=10; continue
            if not len(bad) or (ub<.9995 and s.stop): s.lam=(ix,l[:len(ix)],l[len(ix):len(ix)+len(C)],l[len(ix)+len(C)+q:-1]); break
            s.act[bad[np.argsort(val[bad])[:1500]]]=True
        if first or s.act.sum()>2*s.nkeep: k=np.zeros(len(s.b),bool); k[np.argsort(val)[:s.nkeep]]=True; k[ix[np.argsort(-l[:len(ix)])[:s.nkeep//2]]]=True; s.act=k
        v0=s.A@s.zc+s.b; a=max(0.,((-val)/(v0-val))[val<0].max(initial=0.)); return zn+min(1.,1.01*a)*(s.zc-zn),x[-1],ub,a
    def run(s,tol=5e-4,maxr=60,tl=1e9,stop=True):
        """returns lower and upper bounds of theta* for all placements (they enter one at a time: the most violated at the current optimum)"""
        if s.td<0: return 0.,0.,"EXCLUDED without cuts"
        s.stop=stop; s.z=z=s.zc; s.vals={}
        if not s.active: s.activate(0)
        while True:
            v=np.r_[s.sep(z),s.csep(z)]; best=v.min(); s.z=z; ub=9.; eps=.3 if len(s.log)==0 else .05
            for r in range(maxr):
                z,val,u,al=s.master(z,eps); ub=min(ub,u); s.ub=ub; v=np.r_[s.sep(z),s.csep(z)]
                if v.min()>best: best,s.z=v.min(),z
                s.log.append((r,val,ub,v.min(),best))
                if s.verb: print("round %d eps %.4f master %.4f ub %.4f | point %s best %.4f | pull %.1e rows %d cuts %d+%d it %d %.0fs"%(r,eps,val,ub," ".join("%.4f"%x for x in v),best,al,s.act.sum(),len(s.C),len(s.X),s.nit,time.time()-s.t0),flush=True)
                if stop and ub<.9995: return best,ub,"EXCLUDED"
                if (stop and best>=1.0005) or ub-best<tol or time.time()-s.t0>tl: break
                eps=max(2e-5,min(eps*.7,.15*(ub-best)))
            rest=[p for p in range(len(s.Ls)) if p not in s.active]; s.ub=ub
            if time.time()-s.t0>tl or not rest: return best,ub,"EXCLUDED" if ub<.9995 else "open" if best>=1 and not rest else "undecided"
            w=s.sep(s.z,rest,add=False); s.vals=dict(zip(rest,w)); j=rest[int(np.argmin(w))]
            if s.verb: print("placements",[s.Ls[p].pos for p in s.active],"theta* in [%.4f,%.4f] ; value of the others there:"%(best,ub)," ".join("%s=%.4f"%(":".join(map(str,s.Ls[p].pos)),x) for p,x in zip(rest,w)),flush=True)
            if w.min()>=(min(best,1.0005) if stop else best-tol): return best,ub,"open" if best>=1 else "undecided"
            s.activate(j); z=.5*s.z+.5*s.zc
def model(a,w=0):
    """a = (n,v,K,d,lo,hi) or (n,v,K,dx,dy,c,lo,hi)"""
    if len(a)==6: from rlp import RLP; n,v,K,d,lo,hi=a; return RLP(n,v,K,d,w,True,d0=lo,rootmax=hi)
    from rlp2 import RLP2; n,v,K,dx,dy,c,lo,hi=a; return RLP2(n,v,K,dx,dy,c,hi,w=w,d0=lo,parts=1)
if __name__=="__main__":
    t=time.time(); g=[x for x in sys.argv[1:] if x[0]!="-" and "=" not in x]; o=dict(x.split("=") for x in sys.argv[1:] if "=" in x); a=[int(x) for x in g[:-1]]; pl=[tuple(int(y) for y in x.split(":")) for x in g[-1].split(",")]; M=model(a,int(o.get("w",0)))
    cp=[tuple(int(y) for y in x.split(":")) for x in o["cond"].split(",")] if "cond" in o else []; S=Theta(M,[Local2(M,p,a[-1]) for p in pl],1 if "-v" in sys.argv else 0,conds=[Cond(M,p,a[-1]) for p in cp],ncut=int(o.get("ncut",20))); print("model %.0fs"%(time.time()-t),flush=True); lb,ub,why=S.run(stop="--full" not in sys.argv,tl=float(o.get("tl",1e9)),tol=float(o.get("tol",5e-4)))
    print(*a,"places",g[-1],"cond",o.get("cond","-"),"w",o.get("w",0),"theta* in [%.4f,%.4f]"%(lb,ub),why,"rounds",len(S.log),"%.0fs"%(time.time()-t),"active",[S.Ls[p].pos for p in S.active],flush=True)
