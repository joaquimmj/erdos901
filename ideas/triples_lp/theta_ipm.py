#!/usr/bin/env python3
"""max theta : all rows >= 0, equalities, every all-blue-edge cut >= theta.  theta* < 1  =>  no such hypergraph (floating point).
Usage: theta_ipm.py n v K dx dy c lo hi [w] [-v] : x (degree dx) first, y (degree dy) last, codegree c, other degrees in [lo,hi]"""
import sys, time, numpy as np, scipy.linalg as sl
from rlp2 import RLP2, Blue3
from ipm import Margin
def ipm(A,b,x,maxit=60,tol=1e-6,verb=False,target=None):
    """max x[-1] : A x + b >= 0 ; infeasible Mehrotra.  returns x, dual bound, lam, z"""
    m,n=A.shape; c=np.zeros(n); c[-1]=-1.; z=A@x+b; s0=max(1e-3,-1.5*z.min()); z=z+s0; l=np.full(m,1./m); ub=np.inf
    for it in range(maxit):
        rp=A@x+b-z; rd=A.T@l-c; mu=l@z/m
        if verb: print("   ",it,"th %.5f mu*m %.1e rp %.1e rd %.1e"%(x[-1],mu*m,np.abs(rp).max(),np.abs(rd).max()),flush=True)
        if np.abs(rd).max()<1e-9: ub=b@l+0.
        if np.abs(rp).max()<1e-9 and np.abs(rd).max()<1e-9 and mu*m<tol: break
        w=l/z; G=(A*w[:,None]).T@A; G[np.diag_indices(n)]+=1e-13*np.trace(G)/n+1e-300
        for reg in (0,1e-11,1e-9,1e-7):
            try: G[np.diag_indices(n)]+=reg*np.trace(G)/n; cf=sl.cho_factor(G,check_finite=False); break
            except sl.LinAlgError: pass
        def step(rc):   # z*dl+l*dz=rc ; dz=A dx+rp ; A^T dl=-rd
            q=rd+A.T@((rc-l*rp)/z); dx=sl.cho_solve(cf,q,check_finite=False); r=q-A.T@(w*(A@dx)); dx+=sl.cho_solve(cf,r,check_finite=False); dz=A@dx+rp; return dx,dz,(rc-l*dz)/z
        al=lambda v,d: min(1.,1./max(1e-300,(-d/v).max()))
        dx,dz,dl=step(-l*z); ap,ad=al(z,dz),al(l,dl); sg=((z+ap*dz)@(l+ad*dl)/m/mu)**3; dx,dz,dl=step(sg*mu-l*z-dz*dl); ap,ad=.99*al(z,dz),.99*al(l,dl); x=x+ap*dx; z=z+ap*dz; l=l+ad*dl
    return x,ub,l,z,it
def run(a,w=0,verb=False,parts=2,maxr=40,warm=None):
    n,v,K,dx,dy,c,lo,hi=a; t0=time.time(); M=RLP2(n,v,K,dx,dy,c,hi,w=w,d0=lo,parts=parts); P=Margin(np.array([e for _,e in M.eq]),np.full(M.N,float(K*K))); P.add(M.R); A=P.A.copy(); A[:,-1]=0; b=P.b
    tp,td,y,l=P.solve(stop=1e-7,maxit=30)
    if td<0: return 0.,0,time.time()-t0,"base"
    G=Blue3(M,hi); G.verb=False
    if verb: print("setup",M.R.shape,"%.0fs t*=%.1e"%(time.time()-t0,tp),flush=True)
    N=A.shape[1]; cuts=[]; cb=[]; T=y; x=np.zeros(N); val=A@np.r_[P.Z.T@(y/P.sv-P.y0),0.]+b; keep=np.zeros(len(A),bool); keep[np.argsort(val)[:2500]]=True; best=np.inf
    def cutrow(e): g=e[1:]*P.sv; return np.r_[g@P.Z,-1.],e[0]+g@P.y0
    for r in range(maxr):
        rows,_=[],0; G.th=1e9; G.tol=-1e9; e=G.cuts(T)[0][0]; e[0]+=G.th; cv=G.last; best_v=cv; q,qb=cutrow(e); cuts.append(q); cb.append(qb)
        if verb: print(f"round {r}: blue value at T {cv:.4f}  {time.time()-t0:.0f}s",flush=True)
        for inner in range(12):
            x0=np.r_[P.Z.T@(T/P.sv-P.y0),0.]; AA=np.vstack([A[keep],np.array(cuts),np.r_[np.zeros(N-1),-1.][None]]); bb=np.r_[b[keep],cb,3.]
            xs,ub,lam,z,it=ipm(AA,bb,x0,tol=1e-4); (verb and print("     inner",inner,"it",it,"th %.4f ub %.4f"%(xs[-1],ub),"%.0fs"%(time.time()-t0),flush=True)); vl=A[:,:-1]@xs[:-1]+b; bad=(vl<-1e-6)&~keep
            if ub<.9995 or not bad.any(): break
            ix=np.where(bad)[0]; keep[ix[np.argsort(vl[ix])[:1500]]]=True
        T=(P.y0+P.Z@xs[:-1])*P.sv
        if verb: print(f"   theta {xs[-1]:.4f} bound {ub:.4f} rows {keep.sum()} inner {inner} it {it}  {time.time()-t0:.0f}s",flush=True)
        if ub<.9995: return ub,r,time.time()-t0,"cuts"
        if cv>=1 and r>0 and xs[-1]-cv<2e-3: break
    return ub,r,time.time()-t0,"open"
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; ub,r,t,why=run(a[:8],a[8] if len(a)>8 else 0,"-v" in sys.argv); print(*a,"theta<=%.4f"%ub,why,"rounds",r,"%.0fs"%t,flush=True)
