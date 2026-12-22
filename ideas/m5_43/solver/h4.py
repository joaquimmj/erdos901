# h4.py: cover cuts with h free vertices (h=4: 32 classes), separation by projection on a growing pool of admissible count vectors.  FLOAT ONLY: p>=0 is checked on sampled vectors, nothing here is a proof.
import sys,time,pickle,itertools,os,numpy as np; from math import comb,factorial as F
from cover7 import qpb; from dom import domain,inside; from rep import repair_need
class H4:
    def __init__(o,M,h,s,Tref,seed=1):
        o.M,o.h,o.s=M,h,s; v,K=M.v,M.K; b=v-h-s; H=1<<h; nc=o.nc=2*H; o.N=K+(-s*b//6); o.rng=np.random.default_rng(seed); o.G,o.r=domain(h,s,b,K); g=[]
        for pi in itertools.permutations(range(h)):
            m=[sum(1<<pi[t] for t in range(h) if U>>t&1) for U in range(H)]
            for sw in ((0,1) if s==b else (0,)): g.append([((c>=H)^sw)*H+m[c%H] for c in range(nc)]+[nc])
        o.g=np.array(g); o.mon=np.array(list(itertools.combinations_with_replacement(range(nc+1),4))); pw=(nc+1)**np.arange(4); key=np.min([np.sort(z[o.mon],1)@pw for z in o.g],0); _,rep,o.orb=np.unique(key,return_index=True,return_inverse=True); o.orb=o.orb.ravel(); o.no=len(rep); o.osz=np.bincount(o.orb); o.rep=rep; o.mono=[tuple(int(c) for c in m if c<nc) for m in o.mon]; o.Nt=o.N
        FT=np.array([[comb(a,c) if c>=0 else 0 for c in range(-25,v+1)] for a in range(v+1)],float); base=F(v)/F(v-h)*comb(v-h,s); W=o.W=np.zeros((o.no,M.N))
        for l,i in enumerate(rep):
            cl=[c for c in o.mon[i] if c<nc]; n=len(cl)
            if n==0: W[l,M.one]=1/K; continue
            m,oi=M.ot[n]; m=np.array(m); w=np.ones(len(m))
            for t in range(h): k=sum(1<<j for j in range(n) if cl[j]>>t&1); w*=m[:,k]; m[:,k]-=1
            bl=sum(1<<j for j in range(n) if cl[j]>>h); bad=[k for k in range(1,1<<n) if k&bl and k&~bl]; red=[k for k in range(1,1<<n) if not k&bl]; ok=w>0
            if bad: ok&=(m[:,bad]==0).all(1)
            z=s-m[:,red].sum(1); np.add.at(W[l],np.asarray(oi)[ok],w[ok]*FT[m[ok,0],z[ok]+25]/base)
        o.sc=np.maximum(W@Tref,1e-12); o.sub=[np.array([c for c in range(H) if c&~A==0]+[H+c for c in range(H) if c&A==0]) for A in range(H)]; o.so=np.argsort(o.orb,kind="stable"); o.st=np.r_[0,np.cumsum(o.osz)[:-1]]
        o.mult=np.array([F(4)//np.prod([F(int(c)) for c in np.unique(m,return_counts=True)[1]]) for m in o.mon]); o.hr=np.random.default_rng(5).integers(1,2**62,nc,dtype=np.int64); o.wt=np.ones(o.no); o.wt[o.orb[-1]]=100.
        e=W@Tref; mean=np.array([e[o.orb[np.flatnonzero((o.mon==np.sort([c,nc,nc,nc])).all(1))[0]]] for c in range(nc)]); X=np.vstack([o.rng.poisson(a*mean,(20000,nc)) for a in (.5,1.,1.5,2.5)])
        for _ in range(6): bad=~np.all([(X[:,z]>0).any(1) for z in o.sub],0); i=np.flatnonzero(bad); X[i,o.rng.choice(nc,len(i),p=mean/mean.sum())]+=1
        o.all=o.canon(X[o.cov(X)]); o.pf=f"g4/pool{h}_{v}_{K}_{s}.npy"; o.pool=np.load(o.pf) if os.path.exists(o.pf) else o.all[o.rng.permutation(len(o.all))[:3000]]
    def cov(o,X): return np.all([(X[:,z]>0).any(1) for z in o.sub],0)&(X.sum(1)<=o.N)&inside(X,o.G,o.r)
    def canon(o,X): k=np.min([X.astype(np.int64)@o.hr[z[:o.nc]] for z in o.g],0); return X[np.unique(k,return_index=True)[1]]
    def phi(o,X):
        Y=np.hstack([X,np.ones((len(X),1))]).astype(float); P=np.zeros((len(X),o.no)); m=o.mon[o.so]
        for i in range(0,len(X),400): Z=Y[i:i+400]; P[i:i+400]=np.add.reduceat(Z[:,m[:,0]]*Z[:,m[:,1]]*Z[:,m[:,2]]*Z[:,m[:,3]],o.st,axis=1)/o.osz
        return P
    def tensor(o,p):
        n1=o.nc+1; c=(p/o.osz)[o.orb]/o.mult; Q=np.zeros((n1*n1,n1*n1))
        for z in itertools.permutations(range(4)): Q[o.mon[:,z[0]]*n1+o.mon[:,z[1]],o.mon[:,z[2]]*n1+o.mon[:,z[3]]]=c
        return Q
    def ev(o,Q,X):
        r=np.zeros(len(X))
        for i in range(0,len(X),20000): Y=np.hstack([X[i:i+20000],np.ones((len(X[i:i+20000]),1))]).astype(float); Z=np.einsum("ni,nj->nij",Y,Y).reshape(len(Y),-1); r[i:i+20000]=np.einsum("ni,ni->n",Z@Q,Z)
        return r
    def rows(o,X): P=o.phi(X)/o.sc*o.wt; n=np.linalg.norm(P,axis=1); return P/n[:,None],n
    def price(o,p,rounds=5):
        """admissible vectors with p<0 (scaled by the total), by +-1 moves from the pool"""
        Q=o.tensor(p); I=np.eye(o.nc,dtype=np.int16); w=lambda X: (1+X.sum(1)**2/10.)**2; X=o.canon(np.vstack([o.pool,o.all[o.rng.permutation(len(o.all))[:8000]]]).astype(np.int16)); val=o.ev(Q,X)/w(X); i=o.beam(X,val); X,val=X[i],val[i]; keep=[X[val<0]]
        for t in range(rounds):
            Dl=np.vstack([I,-I]+[I[[a]]-I[[d]] for a in range(o.nc) for d in o.rng.choice(o.nc,3) if a!=d]); Z=(X[:,None]+Dl[None]).reshape(-1,o.nc); Z=Z[(Z>=0).all(1)]; Z=Z[o.cov(Z)]; Z=o.canon(np.vstack([X,Z])); val=o.ev(Q,Z)/w(Z); i=o.beam(Z,val,150); keep.append(Z[i][val[i]<0]); X=Z[o.beam(Z,val)]
        X=o.canon(np.vstack(keep)); raw=o.ev(Q,X); i=np.argsort(raw/w(X)); X,raw=X[i],raw[i]; need=np.zeros(o.N+1)
        if len(X): np.maximum.at(need,X.sum(1).astype(int),-raw)
        return X[:7000],need
    def beam(o,X,val,k=40):
        t=X.sum(1).astype(int); i=np.lexsort((val,t)); r=np.arange(len(i))-np.searchsorted(t[i],t[i]); return i[r<k]
    def cut(o,T,tmax,say=print,rel=.5,add=1200,mrows=13000):
        """(violation after repair, polynomial, limit): p + d*w with w=(1+t^2/10)^2, d from the sampled minimum"""
        t0=time.time(); e=o.W@T; c=e/o.sc*o.wt; A,_=o.rows(o.pool); q=np.ones(1); best=(0.,None,0.)
        while True:
            q,lam,ni=qpb(A,c,np.zeros(len(A)),scale=min(1.,max(1e-7,np.linalg.norm(q))),gap=.03); p=q*o.wt/o.sc; ob=p@e; X,need=o.price(p); co,add_=repair_need(o,e,need); rp=ob+co
            if rp<best[0] : best=(rp,p+add_,ob)
            say(f"   h{o.h} s{o.s} rows {len(A)} limit {-ob:.3e} repaired {rp:.3e} need at t {[int(u) for u in np.argsort(-need)[:3]]} new {len(X)} qp {ni} [{time.time()-t0:.0f}s]")
            if not len(X) or rp<rel*ob or -ob<1e-9 or time.time()-t0>tmax: break
            a,_=o.rows(X); pk=[]; free=np.ones(len(X),bool)
            for i in range(len(X)):
                if free[i]:
                    pk.append(i); free&=(a@a[i])<.985
                    if len(pk)==add: break
            o.pool=np.vstack([o.pool,X[pk]]); A=np.vstack([A,a[pk]])
            if len(A)>mrows: i=np.argsort(np.where(np.arange(len(A))<len(lam),-np.r_[lam,np.zeros(len(A)-len(lam))],-np.inf))[:mrows*3//4]; A=A[i]; o.pool=o.pool[i]
            np.save(o.pf,o.pool)
        return best
    def wpoly(o):
        """orbit coefficients of (1+t^2/10)^2: sum over orbits p_j phi_j, phi_j = mean over the orbit"""
        w=np.zeros(o.no)
        for j,m in enumerate(o.mon):
            c=[x for x in m if x<o.nc]; k=len(c)
            if k in(0,2,4): w[o.orb[j]]+={0:1.,2:.2,4:.01}[k]*F(k)/np.prod([F(c.count(u)) for u in set(c)])
        return w
if __name__=="__main__":                                    # v K state a b out seconds sizes("4:10 4:9"): loop SDP <-> cuts
    from l19 import Drv; import sdp2; from brsolve import brows
    v,K,a,b=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]),int(sys.argv[5]); S=float(sys.argv[7]); t0=time.time(); say=lambda *z: print(*z,f"[{time.time()-t0:.0f}s]",flush=True); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]; tag=brows(D,a,b) if b else None; P=sdp2.SDP(D.ns,D.blocks(D.x0))
    C=[H4(D.M,*map(int,z.split(":")),D.x0*D.M.col) for z in sys.argv[8].split()]; X0=C[0].rng.poisson(.3,(50,C[0].nc)); w=(1+X0.sum(1)**2/10.)**2; assert np.allclose(C[0].phi(X0)@C[0].wpoly(),w) and np.allclose(C[0].ev(C[0].tensor(C[0].wpoly()),X0),w)
    say("ready",[(o.h,o.s,o.N,o.no,len(o.pool)) for o in C],"cuts kept",len(g)); r=0
    while time.time()-t0<S:
        R=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=300,stop_neg=-1e-4); T=np.maximum(R["x"],0)*D.M.col; say(f"v={v} K={K} [{a},{b}] r{r} z {R['z']:.3e} bound {R['bound']:.3e} it {R['it']}"); r+=1
        pickle.dump(dict(v=v,K=K,x=R["x"],act=D.act,cuts=D.cuts,info=D.info,bound=R["bound"],br=(a,b)),open(sys.argv[6],"wb"))
        if R["bound"]<0: say("NEGATIVE (float, sampled cuts: no proof)"); break
        n=0
        for o in C:
            val,p,lim=o.cut(T,1500 if r==1 else 500,say)
            if p is not None and val<0: row=p@o.W; D.addrow(-0.+row,("cov4",(o.h,o.s,o.N),p)); n+=1
        if not n: say("no cut"); break
