# cover7.py: separation for three free vertices with a safety margin: min e.p+|p|^2/2 s.t. p(X) >= R(t), R = polynomial in the total t shaped like the violations seen so far; the repair is the cheapest degree-4 polynomial in t.
from cover6 import *
import os,pickle; import itertools; MC=float(os.environ.get('MC','0.985')); MR=int(os.environ.get('MR','12000')); RP=float(os.environ.get('RP','1e-9')); GAP=float(os.environ.get('GAP','0.03')); MARG=float(os.environ.get('MARG','0'))
from rep import tpow,repair,repair_need
def qpb(A,e,b,tol=1e-7,maxit=60,scale=1.,gap=0.,L0=1.):
    m,n=A.shape; p=np.zeros(n); sc=scale; s=np.full(m,sc); l=np.full(m,L0)
    for it in range(maxit):
        rd=p+e-A.T@l; rp=A@p-b-s; mu=s@l/m
        if mu<tol*sc*sc*1e-3 and np.abs(rp).max()<1e-8*sc and np.abs(rd).max()<1e-8*sc: break
        if gap and np.abs(rp).max()<RP*sc and np.linalg.norm(rd)<1e-3*np.linalg.norm(p) and s@l<gap*(p@p) and abs(e@p+p@p-b@l)<2*gap*(p@p): break
        D=l/s; H=(A.T*D)@A; H[np.diag_indices(n)]+=1; cf=None
        for j in (0,1e-15,1e-13,1e-11):
            try: cf=sl.cho_factor(H+np.diag(np.full(n,j*np.trace(H)))) if j else sl.cho_factor(H); break
            except sl.LinAlgError: pass
        if cf is None: break
        def step(rc):
            g=-rd+A.T@((rc-l*rp)/s); dp=sl.cho_solve(cf,g); dp+=sl.cho_solve(cf,g-dp-A.T@(D*(A@dp))); return dp,A@dp+rp,None
        am=lambda x,d: min(1.,.995/max(1e-30,(-d/x).max())) if (d<0).any() else 1.
        def full(rc): dp,ds,_=step(rc); return dp,ds,(rc-l*ds)/s
        dp,ds,dl=full(-s*l); a=min(am(s,ds),am(l,dl)); sig=(((s+a*ds)@(l+a*dl))/m/mu)**3; dp,ds,dl=full(-s*l-ds*dl+sig*mu); a=min(am(s,ds),am(l,dl)); p=p+a*dp; s=s+a*ds; l=l+a*dl
    return p,l,it
from dom import domain,inside
class CovM(CovQ):
    R=None; DG=None
    def cov(s,X):
        ok=CovQ.cov(s,X)
        if s.DG is not None: ok&=inside(X,s.DG,s.Dr)
        return ok
    def restrict(s,K): s.DG,s.Dr=domain(s.h,s.s,s.b,K); s.X=s.X[inside(s.X,s.DG,s.Dr)]; s.X0=s.X; s.nX=s.norm(s.X)
    def jload(s,K,fn):
        """weighted pair-counting rows (jdom.py): the ones already saved in fn"""
        from jdom import J
        s.J=J(s.h,s.s,s.b,K); s.jf=fn; W=pickle.load(open(fn,"rb")) if os.path.exists(fn) else []
        for w in W: s.J.W[tuple(w)]=s.J.row(w)
        s.trim([s.J.W[tuple(w)] for w in W])
    def trim(s,R):
        if R: s.DG=np.vstack([s.DG,np.array([a for a,_ in R])]); s.Dr=np.r_[s.Dr,[b for _,b in R]]
        g=inside(s.X,s.DG,s.Dr); s.X=s.X[g]; s.X0=s.X; s.nX=s.norm(s.X); s.pool=s.pool[inside(s.pool,s.DG,s.Dr)] if s.pool is not None else None
    def learn(s,p,cap=3000):
        """new rows from the pool vectors where p is smallest; number of rows added"""
        P=s.canon(s.pool); P=P[np.argsort(s.phi(P)@p/s.norm(P))]; n=len(s.DG); s.DG,s.Dr,_=s.J.learn(P,s.DG,s.Dr,cap=cap); s.trim([]); new=len(s.DG)-n
        if new: t=s.jf+f".{os.getpid()}"; pickle.dump(list(s.J.W),open(t,"wb")); os.rename(t,s.jf)
        return new
    def canon(s,X):
        """one representative per symmetry class (permutations of the free vertices, colour swap if sym), duplicates removed"""
        if not hasattr(s,"gp"):
            H=1<<s.h; r=np.random.default_rng(5).integers(1,2**63,s.nc,dtype=np.uint64); g=[]
            for pi in itertools.permutations(range(s.h)):
                m=[sum(1<<pi[t] for t in range(s.h) if U>>t&1) for U in range(H)]
                for sw in ((0,1) if s.sym else (0,)): g.append([((c>=H)^sw)*H+m[c%H] for c in range(s.nc)])
            s.gp=np.array(g); s.hr=r
        Y=X.astype(np.uint64); K=np.stack([Y@s.hr[g] for g in s.gp]); k=K.min(0); _,i=np.unique(k,return_index=True); return X[i]
    def big_price(s,p,n=60000,steps=8,keep=3000,beam=2000):
        co=(p/s.osz)[s.orb].astype(float).copy(); f=lambda Z: pev(Z.copy(),s.ml,co)/s.norm(Z); X=s.start(n); o=s.pool[s.pool.sum(1)>s.n0]; X=np.vstack([X,o[-3000:]]); X=s.canon(X); val=f(X); o=np.argsort(val)[:beam]; X,val=X[o],val[o]; I=np.eye(s.nc,dtype=np.int16)
        for t in range(steps):
            D=np.vstack([I,-I]+[I[[a]]-I[[b]] for a in range(s.nc) for b in s.rng.choice(s.nc,2) if a!=b]); Z=(X[:,None].astype(np.int16)+D[None]).reshape(-1,s.nc); Z=Z[(Z>=0).all(1)].astype(np.uint8); Z=Z[s.cov(Z)]; Z=s.canon(np.vstack([X,Z])); v=f(Z); m0=val.min(); o=np.argsort(v)[:beam]; X,val=Z[o],v[o]
            if val[0]>=m0-1e-12 and t>2: break
        g=val<0; return X[g][:keep],val[g][:keep]
    def pick(s,X,k,A=None,mc=.95):
        """greedy: most violated first, skipping rows nearly parallel to the chosen ones"""
        P,n=s.raw(X); free=np.ones(len(X),bool); out=[]
        for i in range(len(X)):
            if free[i]:
                out.append(i); free&=(P@P[i])<mc
                if len(out)==k: break
        return np.array(out,int)
    def raw(s,X): P=s.phi(X)/s.sc*s.wt; n=np.linalg.norm(P,axis=1); return P/n[:,None],n
    def cut(s,T,verbose=False,tmax=60,rel=.4,add=int(os.environ.get("ADD","500")),maxrows=6000):
        """returns (value after repair estimated from the samples, unrepaired polynomial, limit)"""
        t0=time.time(); na=0; e=s.W@T; one=s.orb[0]; r=s.rng; N=s.Nt
        if not hasattr(s,"wt"): s.wt=np.ones(s.no); s.wt[one]=100.
        if not hasattr(s,"U"): s.U=tpow(s)
        if s.pool is None: s.pool=np.vstack([s.X[np.argsort(s.X.sum(1),kind="stable")[:1500]],s.start(2000)[:500]])
        c=e/s.sc*s.wt; A,nr=s.raw(s.pool); tt=s.pool.sum(1).astype(int); it=0; lim=None; best=None; q=np.ones(1); R=s.R
        while True:
            tv=np.zeros(N+1); m=0.
            if MARG and R is not None and lim is not None and lim<np.inf:
                f=MARG*lim/max(1e-300,R[0]); m=MARG*lim; tv=f*R[1]
            ta=time.time(); sc_=min(1.,max(1e-7,np.linalg.norm(q))); q,lam,ni=qpb(A,c,tv[tt]/nr,scale=sc_,gap=GAP)
            for _ in range(2):                                     # tolerances are relative to the scale; retry when the solution is far smaller than the scale or not optimal
                if c@q<0 and np.linalg.norm(q)>.02*sc_: break
                s2=max(1e-7,.05*sc_); q2,l2,n2=qpb(A,c,tv[tt]/nr,scale=s2,gap=GAP); ni+=n2; sc_=s2
                if c@q2<min(0,c@q) or c@q>=0: q,lam=q2,l2
            p=q*s.wt/s.sc; ob=p@e; it+=1; lim=-ob+m if ob+m<0 or m==0 else lim*.7
            tb=time.time(); X,vv=s.price(p,0.,full=False); raw=vv*s.norm(X); cost,rp=repair(s,e,X,raw) if len(X) else (0.,0*p)
            if best is None or ob+cost<best[0]: best=(ob+cost,p,lim); s.need=np.zeros(N+1); np.maximum.at(s.need,X.sum(1).astype(int),-raw)
            if verbose: print(f"     it {it} rows {len(A)} p.e {ob:.3e} margin {m:.2e} bad {len(X)} repaired {ob+cost:.3e} qp {ni} {tb-ta:.1f}s price {time.time()-tb:.1f}s big {int((X.sum(1)>s.n0).sum())} new {len(A)-na} [{time.time()-t0:.0f}s]",flush=True)
            if cost>0 and np.isfinite(cost):
                val=rp_t(s,rp); cu=max(cost,1e-300); R=(1.,val/cu) if R is None else (1.,.6*R[1]+.4*val/cu)
            s.R=R
            if lim<1e-15 or ob+cost<-rel*lim or time.time()-t0>tmax: break
            t1=time.time(); n=X[:4000][s.pick(X[:4000],add,mc=MC)] if len(X) else X; tp=time.time()-t1
            na=len(A)
            if len(n):
                a,b=s.raw(n); s.pool=np.vstack([s.pool,n]); A=np.vstack([A,a]); nr=np.r_[nr,b]; tt=np.r_[tt,n.sum(1).astype(int)]
            if len(A)>MR: la=np.r_[lam,np.full(len(A)-len(lam),np.inf)]; o=np.argsort(-la)[:MR*2//3]; A,nr,tt=A[o],nr[o],tt[o]; s.pool=s.pool[o]
        return best
def rp_t(s,rp):
    """values at t=0..N of the repair polynomial rp = sum_j a_j U_j"""
    a=np.array([rp[(s.U[j]!=0)][0]/s.U[j][s.U[j]!=0][0] if s.U[j].any() else 0. for j in range(5)]); return np.maximum(0,np.polyval(a[::-1],np.arange(s.Nt+1)))
if __name__=="__main__":
    import pickle; from l19 import Drv
    v,K=int(sys.argv[1]),int(sys.argv[2]); q0=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); T0=D.x0*D.M.col; T=np.maximum(q0["x"],0)*D.M.col
    C=CovM(D.M,3,None,ref=T0,n0=8); C.pool=np.load(sys.argv[5]) if len(sys.argv)>5 else None
    if os.environ.get('DOM')=='1':
        C.restrict(K); n=len(C.pool) if C.pool is not None else 0; C.pool=C.pool[inside(C.pool,C.DG,C.Dr)] if n else None; print('pool',n,'->',len(C.pool) if n else 0)
    b=C.cut(T,verbose=True,tmax=float(sys.argv[4])); print("best repaired",b[0],"limit",b[2])
