# cover4.py: cover cuts for h=3,4 free vertices.  Pricing = all configurations with total<=n0 plus a local search over larger count vectors (total<=N); exactness for the larger ones has to be proved afterwards.
from cover3 import *
class CovB(Cov):
    def __init__(s,M,h,sz=None,ref=None,n0=10,maxdeg=4,seed=0):
        v=M.v; z=(v-h)//2 if sz is None else sz; s.Nt=M.K-(-(-z*(v-h-z)//6)); Cov.__init__(s,M,h,sz,Nmax=n0,ref=ref,maxdeg=maxdeg); s.n0=n0; s.big=np.zeros((0,s.nc),np.uint8); s.rng=np.random.default_rng(seed); H=1<<h
        s.cm=[np.array([U for U in range(H) if U&~A==0]+[H+U for U in range(H) if U&A==0]) for A in range(H)]; s.colsc=None
    def cov(s,X):
        ok=np.ones(len(X),bool)
        for c in s.cm: ok&=(X[:,c]>0).any(1)
        return ok&(X.sum(1)<=s.Nt)
    def norm(s,X): return (1+X.sum(1).astype(float)**2/10)**2
    def start(s,n):
        r=s.rng; k=n//3; lam=r.uniform(0,1.6,(k,1)); A=r.poisson(lam,(k,s.nc)); B=r.poisson(r.uniform(0,1.6,(k,1))*r.integers(0,2,(k,s.nc))*2); C=r.poisson(r.uniform(0,2.5,(k,1))*(r.random((k,s.nc))<.3)*2); X=np.vstack([A,B,C]).clip(0,255).astype(np.uint8); return X[s.cov(X)]
    def big_price(s,p,n=120000,steps=6,keep=400):
        co=(p/s.osz)[s.orb].astype(float).copy(); X=s.start(n); X=np.vstack([X,s.big[s.rng.choice(len(s.big),min(len(s.big),400),replace=False)]]) if len(s.big) else X; best=[]
        f=lambda Z: pev(Z.copy(),s.ml,co)/s.norm(Z)
        val=f(X); o=np.argsort(val)[:600]; X,val=X[o],val[o]
        for t in range(steps):
            I=np.eye(s.nc,dtype=np.int16); D=np.vstack([I,-I]+[I[[a]]-I[[b]] for a in range(s.nc) for b in s.rng.choice(s.nc,2) if a!=b]); Z=(X[:,None].astype(np.int16)+D[None]).reshape(-1,s.nc); Z=Z[(Z>=0).all(1)].astype(np.uint8); Z=Z[s.cov(Z)]; Z=np.unique(np.vstack([X,Z]),axis=0); v=f(Z); o=np.argsort(v)[:600]; 
            if len(val) and v[o[0]]>=val.min()-1e-12 and t>2: X,val=Z[o],v[o]; break
            X,val=Z[o],v[o]
        g=val<-1e-7; return X[g][:keep],val[g][:keep]
    def cut(s,T,rounds=60,verbose=False,tmax=60,tol=1e-6):
        t0=time.time(); e=s.W@T; sc=s.sc; one=s.orb[0]
        if s.act is None: tot=s.X.sum(1); s.act=np.argsort(tot,kind="stable")[:1500]; s.big=s.start(3000)[:800]
        ub=np.ones(s.no); ub[one]=1e3; hp=highspy.Highs(); hp.setOptionValue("output_flag",False); hp.setOptionValue("threads",1); inf=highspy.kHighsInf; hp.addVars(s.no,-ub,ub); 
        for j in range(s.no): hp.changeColCost(j,e[j]/sc[j])
        def add(X):
            for a in range(0,len(X),1000):
                P=s.phi(X[a:a+1000])/sc; P/=np.abs(P).max(1)[:,None]; n=len(P); hp.addRows(n,np.zeros(n),np.full(n,inf),n*s.no,(np.arange(n)*s.no).astype(np.int32),np.tile(np.arange(s.no,dtype=np.int32),n),P.ravel())
        add(s.X[s.act]); add(s.big); inn=set(s.act.tolist()); nX=s.norm(s.X)
        for it in range(rounds):
            hp.run(); q=np.array(hp.getSolution().col_value); ob=hp.getInfo().objective_function_value; t1=time.time(); val=s.values(q/sc)/nX; bad=np.nonzero(val<-tol)[0]; bX,bv=s.big_price(q/sc)
            if verbose: print(f"     it {it} rows {len(inn)}+{len(s.big)} obj {ob:.4e} bad {len(bad)} worst {val.min():.1e} big {len(bv)} {bv.min() if len(bv) else 0:.1e} [{time.time()-t0:.0f}s price {time.time()-t1:.1f}]",flush=True)
            if (not len(bad) and not len(bv)) or ob>-1e-6 or time.time()-t0>tmax: break
            nb=bad[np.argsort(val[bad])[:350]]; rest=np.setdiff1d(bad,nb); nb=np.r_[nb,s.rng.choice(rest,min(len(rest),150),replace=False)] if len(rest) else nb; nb=np.array([i for i in nb if i not in inn],int)
            if len(nb): add(s.X[nb]); inn.update(nb.tolist())
            if len(bX): add(bX[:200]); s.big=np.vstack([s.big,bX[:200]])
        p=q/sc; ix=np.array(sorted(inn)); a=(s.phi(s.X[ix])@p)/nX[ix]; s.act=ix[np.argsort(a)[:3000]]; a=(s.phi(s.big)@p)/s.norm(s.big); s.big=s.big[np.argsort(a)[:1500]]
        return -ob,p,p@s.W,min(val.min(),bv.min() if len(bv) else 0.)
if __name__=="__main__":
    import pickle; from l4e import *
    v=int(sys.argv[1]); h=int(sys.argv[2]); sz=int(sys.argv[3]) or None; n0=int(sys.argv[4]); M=LP4(v,41,1); T=np.maximum(pickle.load(open(sys.argv[5],"rb"))["x"],0)*M.col; from l14 import Drv
    t=time.time(); from math import comb,factorial as F; T0=np.zeros(M.N)
    for r in (4,3,2,1):
        for m,i in zip(*M.ot[r]):
            p=F(v)
            for q in m: p//=F(int(q))
            f=1.
            for j in range(int(M.dist[i])): f*=(41-j)/(comb(v,5)-j)
            T0[i]=p*f
    C=CovB(M,h,sz,ref=T0,n0=n0); print(f"v={v} h={h} s={C.s} true N {C.Nt} configs {len(C.X)} orbits {C.no} [{time.time()-t:.0f}s]",flush=True); r=C.cut(T,verbose=True,tmax=80); print("VIOLATION",r[0],"min",r[3])
