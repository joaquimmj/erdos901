# cover6.py: separation by projection: min e.p + |p|^2/2  s.t. p(X)>=0 for all covering X (scaled coordinates); interior point QP + column generation.
from cover5 import *
import scipy.linalg as sl
def qp(A,e,lam=None,tol=1e-9,maxit=80,scale=None,p0=None):
    """min e.p+|p|^2/2, A p>=0. returns p, multipliers"""
    m,n=A.shape; p=np.zeros(n) if p0 is None else p0.copy(); sc=max(1e-12,np.abs(e).max()) if scale is None else scale; s=np.full(m,sc); l=np.full(m,sc) if lam is None else np.maximum(lam,1e-3*sc)
    for it in range(maxit):
        rd=p+e-A.T@l; rp=A@p-s; mu=s@l/m; 
        if mu<tol*sc*sc and np.abs(rp).max()<1e-9*sc and np.abs(rd).max()<1e-9*sc: break
        D=l/s; H=(A.T*D)@A; H[np.diag_indices(n)]+=1; jit=1e-15*np.trace(H)/n
        while True:
            try: cf=sl.cho_factor(H); break
            except sl.LinAlgError: H[np.diag_indices(n)]+=jit; jit*=10

        def step(rc):
            g=-rd+A.T@((rc-l*rp)/s); dp=sl.cho_solve(cf,g)
            for _ in range(2): dp+=sl.cho_solve(cf,g-dp-A.T@(D*(A@dp)))
            dp*1; ds=A@dp+rp; dl=(rc-l*ds)/s; return dp,ds,dl
        dp,ds,dl=step(-s*l); am=lambda x,d: min(1.,.995/max(1e-30,(-d/x).max())) if (d<0).any() else 1.
        a=min(am(s,ds),am(l,dl)); sig=(((s+a*ds)@(l+a*dl))/m/mu)**3; dp,ds,dl=step(-s*l-ds*dl+sig*mu); a1,a2=am(s,ds),am(l,dl); a=min(a1,a2); p=p+a*dp; s=s+a*ds; l=l+a*dl
    return p,l,it,(mu,np.abs(rp).max(),np.abs(rd).max())
class CovQ(CovIO):
    def rows(s,X): P=s.phi(X)/s.sc*s.wt; return P/np.linalg.norm(P,axis=1)[:,None]
    def cut(s,T,verbose=False,tmax=60,rel=.1,add=500,maxrows=6000):
        t0=time.time(); e=s.W@T; one=s.orb[0]
        if not hasattr(s,"wt"): s.wt=np.ones(s.no); s.wt[one]=100.
        if s.pool is None: s.pool=np.vstack([s.X[np.argsort(s.X.sum(1),kind="stable")[:1500]],s.start(2000)[:500]])
        c=e/s.sc*s.wt; we=s.w@e; A=s.rows(s.pool); lam=None; it=0; best=None; r=s.rng
        while True:
            dist=np.linalg.norm(q) if it else 1.; q,lam,ni,res=qp(A,c,tol=1e-8,scale=min(1.,max(1e-4,dist))); p=q*s.wt/s.sc; ob=p@e; it+=1; X,v=s.price(p,0. if it>3 else 1e-9,full=(it%3==0)); d=-v[0] if len(v) else 0.; rep=ob+1.01*d*we
            if best is None or rep/max(1e-300,np.linalg.norm(q))<best[0]: best=(rep/max(1e-300,np.linalg.norm(q)),rep,p+1.01*d*s.w,ob)
            if verbose: print(f"     it {it} rows {len(A)} p.e {ob:.3e} worst {-d:.1e} bad {len(v)} repaired {rep:.3e} qp {ni} {res[0]:.0e} {res[1]:.0e} {res[2]:.0e} |p|^2 {q@q:.3e} [{time.time()-t0:.0f}s]",flush=True)
            if ob>-1e-9 or (rep<0 and rep<ob*(1-rel)) or time.time()-t0>tmax: break
            k=min(len(X),add); n=np.r_[X[:k//2],X[k//2:][r.choice(len(X)-k//2,min(k-k//2,len(X)-k//2),replace=False)]] if len(X)>k else X; s.pool=np.vstack([s.pool,n]); A=np.vstack([A,s.rows(n)])
            if len(A)>maxrows: sl_=A@q; o=np.argsort(sl_)[:maxrows*2//3]; A=A[o]; s.pool=s.pool[o]
        return -best[1],best[2],best[2]@s.W,-ob
if __name__=="__main__":
    import pickle; from l4e import *
    v=int(sys.argv[1]); h=int(sys.argv[2]); sz=int(sys.argv[3]) or None; n0=int(sys.argv[4]); M=LP4(v,41,1); T=np.maximum(pickle.load(open(sys.argv[5],"rb"))["x"],0)*M.col
    from math import comb,factorial as F; T0=np.zeros(M.N); t=time.time()
    for r in (4,3,2,1):
        for m,i in zip(*M.ot[r]):
            p=F(v)
            for q in m: p//=F(int(q))
            f=1.
            for j in range(int(M.dist[i])): f*=(41-j)/(comb(v,5)-j)
            T0[i]=p*f
    C=CovQ(M,h,sz,ref=T0,n0=n0,exact=(h<=2)); print(f"v={v} h={h} s={C.s} true N {C.Nt} configs {len(C.X)} orbits {C.no} [{time.time()-t:.0f}s]",flush=True); r=C.cut(T,verbose=True,tmax=90); print("VALID VIOLATION",r[0],"limit",r[3])
