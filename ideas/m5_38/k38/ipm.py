"""max z  s.t.  A x >= z (rowwise), E x = r.   Dual: min y.A x0, y>=0, sum y=1, (A Q)^T y=0 (Q = null space of E).
Dense Mehrotra primal-dual method; good when A has ~1e4 rows and ~1e3 columns.  z*<0 proves infeasibility of {A x>=0, E x=r} (up to rounding)."""
import numpy as np, scipy.linalg as sl
np.seterr(all="ignore")
def nullspace(E,r):
    U,S,Vt=np.linalg.svd(E); k=int((S>1e-9*S[0]).sum()); x0=Vt[:k].T@((U.T@r)[:k]/S[:k]); return x0,Vt[k:].T
def solve(A,E,r,tol=1e-9,maxit=80,stop=None,verbose=False,ns=None,e=None):
    x0,Q=ns if ns is not None else nullspace(E,r); G=np.vstack([(A@Q).T,np.ones(len(A)) if e is None else e]); g=np.zeros(len(G)); g[-1]=1; b=A@x0; m=len(b)
    # min b.y : G y=g, y>=0 ;  max g.w : G^T w + s = b, s>=0 ;  w=(-u, z)
    M=G@G.T; L=sl.cho_factor(M+1e-12*np.trace(M)/len(M)*np.eye(len(M))); y=G.T@sl.cho_solve(L,g); w=sl.cho_solve(L,G@b); s=b-G.T@w
    dy=max(-1.5*y.min(),0)+1e-3/m; ds=max(-1.5*s.min(),0)+1e-3; y=y+dy; s=s+ds; q=(y*s).sum(); y=y+.5*q/s.sum(); s=s+.5*q/y.sum()
    for it in range(maxit):
        rp=g-G@y; rd=b-G.T@w-s; mu=(y@s)/m; po=b@y; do=w[-1]
        if verbose and it%5==0: print(f"   ipm {it} primal {po:.3e} dual {do:.3e} mu {mu:.1e} rp {np.abs(rp).max():.1e} rd {np.abs(rd).max():.1e}",flush=True)
        if abs(po-do)<tol*(1+abs(po)) and np.abs(rp).max()<1e-9 and np.abs(rd).max()<1e-9: break
        if stop and stop(po,do,np.abs(rp).max(),np.abs(rd).max()): break
        d=y/s; Gd=G*np.sqrt(d); H=sl.blas.dsyrk(1.,Gd.T,trans=1,lower=1); H=H+np.tril(H,-1).T; H[np.diag_indices_from(H)]*=1+1e-13
        try: F=sl.cho_factor(H)
        except Exception: H[np.diag_indices_from(H)]+=1e-10*np.trace(H)/len(H); F=sl.cho_factor(H)
        def step(rc):
            dw=sl.cho_solve(F,rp+G@(d*rd-rc/s)); dw+=sl.cho_solve(F,rp+G@(d*rd-rc/s)-G@(d*(G.T@dw))); dss=rd-G.T@dw; dyy=(rc-y*dss)/s; return dw,dss,dyy
        a=lambda x,dx: min(1.,.9995*np.min(np.where(dx<0,-x/np.where(dx<0,dx,-1),np.inf)))
        dw,dss,dyy=step(-y*s); ap,ad=a(y,dyy),a(s,dss); sg=(((y+ap*dyy)@(s+ad*dss))/m/mu)**3
        dw,dss,dyy=step(-y*s-dyy*dss+sg*mu); ap,ad=a(y,dyy),a(s,dss); y=y+ap*dyy; w=w+ad*dw; s=s+ad*dss
    return w[-1],x0+Q@(-w[:-1]),y,it
if __name__=="__main__":
    import time; from scipy.optimize import linprog; rng=np.random.default_rng(0); A=rng.normal(size=(300,40)); E=rng.normal(size=(5,40)); r=rng.normal(size=5)*.1
    A=np.vstack([A,np.eye(40)]); z,x,y,it=solve(A,E,r); q=linprog(np.r_[np.zeros(40),-1],A_ub=np.c_[-A,np.ones(len(A))],b_ub=np.zeros(len(A)),A_eq=np.c_[E,np.zeros(5)],b_eq=r,bounds=[(None,None)]*41)
    print("self-test: ipm",z,"linprog",-q.fun,"iterations",it,"residual",np.abs(E@x-r).max()); assert abs(z+q.fun)<1e-7
