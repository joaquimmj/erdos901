# cover5.py: in-out separation for cover cuts (h=2 exact, h>=3 heuristic pricing for large totals). keeps an interior polynomial pin that passed the pricing.
from cover4 import *
class CovIO(CovB):
    def __init__(s,M,h,sz=None,ref=None,n0=10,maxdeg=4,seed=0,exact=False):
        CovB.__init__(s,M,h,sz,ref,n0,maxdeg,seed); s.exact=exact; t=s.nc; w=np.zeros(s.no)      # w = (1+t^2/10)^2 = 1 + t^2/5 + t^4/100, t = total
        from math import factorial
        for j,c in enumerate(s.mono):
            if len(c)==0: w[s.orb[j]]+=1
            elif len(c) in (2,4):
                m=factorial(len(c)); 
                for x in set(c): m//=factorial(c.count(x))
                w[s.orb[j]]+=m*(.2 if len(c)==2 else .01)
        s.w=w; s.X0=s.X; s.nX=s.norm(s.X); a=s.X[np.argsort(s.X.sum(1),kind="stable")[:5]]; assert np.allclose(s.phi(a)@w,s.norm(a)); s.pool=None
    def price(s,p,tol,full=True):
        val=s.values(p)/s.nX; bad=np.nonzero(val<-tol)[0]; bad=bad[np.argsort(val[bad])]
        if s.exact: return s.X[bad],val[bad]
        bX,bv=s.big_price(p,n=60000 if not full else 150000,steps=5 if not full else 10); g=bv<-tol; X=np.vstack([s.X[bad],bX[g]]); v=np.r_[val[bad],bv[g]]; o=np.argsort(v); return X[o],v[o]
    def cut(s,T,verbose=False,tmax=60,tol=1e-9,al=.5,goal=.03,add=300):
        t0=time.time(); e=s.W@T; sc=s.sc; one=s.orb[0]; ub=np.ones(s.no); ub[one]=1e3; r=s.rng
        if s.pool is None: s.pool=np.vstack([s.X[np.argsort(s.X.sum(1),kind="stable")[:1500]],s.start(2000)[:500]])
        hp=highspy.Highs(); hp.setOptionValue("output_flag",False); hp.setOptionValue("threads",1); inf=highspy.kHighsInf; hp.addVars(s.no,-ub,ub)
        for j in range(s.no): hp.changeColCost(j,e[j]/sc[j])
        def addr(X):
            for a in range(0,len(X),1000):
                P=s.phi(X[a:a+1000])/sc; P/=np.abs(P).max(1)[:,None]; n=len(P); hp.addRows(n,np.zeros(n),np.full(n,inf),n*s.no,(np.arange(n)*s.no).astype(np.int32),np.tile(np.arange(s.no,dtype=np.int32),n),P.ravel())
        addr(s.pool); q=s.w*sc; pin=q/np.max(np.abs(q)/ub); cost=e/sc; fresh=True; it=0; fails=0
        if hasattr(s,"last") and s.last is not None: pass
        while True:
            if fresh: hp.run(); pout=np.array(hp.getSolution().col_value); ob=hp.getInfo().objective_function_value; fresh=False
            it+=1; ps=pin+al*(pout-pin); X,v=s.price(ps/sc,tol)
            if len(X)==0: pin=ps; tag="in"; fails=0; al=min(.8,al*1.3)
            else:
                k=min(len(X),add); n=np.r_[X[:k//2],X[k//2:][r.choice(len(X)-k//2,min(k-k//2,len(X)-k//2),replace=False)]] if len(X)>k else X; addr(n); s.pool=np.vstack([s.pool,n]); fresh=True; tag=f"cut {len(X)} {v[0]:.1e}"; fails+=1; al=max(.1,al*.9) if fails>2 else al
            if verbose: print(f"     it {it} pool {len(s.pool)} LP {ob:.3e} inner {pin@cost:.3e} al {al:.2f} {tag} [{time.time()-t0:.0f}s]",flush=True)
            if ob>-1e-6 or time.time()-t0>tmax or (pin@cost<0 and pin@cost<ob*(1-goal)): break
        p=pin/sc
        if pin@cost<0:      # final stronger check of the inner polynomial, repair by a multiple of w
            X,v=s.price(p,0.,full=True); d=-v[0] if len(v) else 0.; p=p+(d*1.01)*s.w if d>0 else p; s.pool=np.vstack([s.pool,X[:200]])
            if verbose: print("     final check worst",-d,"repaired value",p@e)
        a=(s.phi(s.pool)@(pout/sc))/s.norm(s.pool); s.pool=np.unique(s.pool[np.argsort(a)[:3500]],axis=0); return -(p@e),p,p@s.W,-ob
if __name__=="__main__":
    import pickle; from l4e import *; from l14 import Drv
    v=int(sys.argv[1]); h=int(sys.argv[2]); sz=int(sys.argv[3]) or None; n0=int(sys.argv[4]); M=LP4(v,41,1); T=np.maximum(pickle.load(open(sys.argv[5],"rb"))["x"],0)*M.col
    from math import comb,factorial as F; T0=np.zeros(M.N); t=time.time()
    for r in (4,3,2,1):
        for m,i in zip(*M.ot[r]):
            p=F(v)
            for q in m: p//=F(int(q))
            f=1.
            for j in range(int(M.dist[i])): f*=(41-j)/(comb(v,5)-j)
            T0[i]=p*f
    C=CovIO(M,h,sz,ref=T0,n0=n0,exact=(h<=2)); print(f"v={v} h={h} s={C.s} true N {C.Nt} configs {len(C.X)} orbits {C.no} [{time.time()-t:.0f}s]",flush=True); r=C.cut(T,verbose=True,tmax=90); print("VALID VIOLATION",r[0],"LP limit",r[3])
