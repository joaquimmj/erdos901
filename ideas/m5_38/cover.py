# cover.py: local cover cuts.  If H is not 2-colourable then for every placement (s red, h free, rest blue) the relevant edges cover the cube of colourings A of the free set:
# each A contains some U with r_U>0 or misses some W with b_W>0.  So E[p(X)]>=0 for every polynomial p of degree <=4 which is >=0 on all covering count vectors X.  Separation: linear program over covering X.
import numpy as np, os, subprocess, time
from itertools import permutations, combinations_with_replacement as cwr
from scipy.optimize import linprog
class Cover:
    def __init__(s,M,h,sz=None,nmax=None):
        s.M=M; v=M.v; s.h=h; s.s=sz=(v-h)//2 if sz is None else sz; fn=f"g4/cover_{v}_{h}_{sz}.bin"
        if not os.path.exists(fn): t=fn+f".{os.getpid()}"; subprocess.run(["./cover",M.fn+".ot",str(v),str(h),str(sz),t],check=True); os.rename(t,fn)
        d=np.fromfile(fn,np.dtype([("k","i4"),("i","i4"),("c","f8")])); H=1<<h; nc=2*H; G=[]
        for p in permutations(range(h)):
            q=[sum(1<<p[t] for t in range(h) if m>>t&1) for m in range(H)]; G.append(q+[H+x for x in q])
            if 2*sz==v-h: G.append([H+x for x in q]+q)
        s.G=G; s.nc=nc; s.mono=[()]+[c for r in (1,2,3,4) for c in cwr(range(nc),r)]; ix={c:j for j,c in enumerate(s.mono)}; rep={}; orb=np.zeros(len(s.mono),int)
        for j,c in enumerate(s.mono): k=min(tuple(sorted(g[x] for x in c)) for g in G); orb[j]=rep.setdefault(k,len(rep))
        s.orb=orb; s.no=len(rep); s.osz=np.bincount(orb); r=d["k"]>>20; cl=np.stack([d["k"]>>sh&31 for sh in (15,10,5,0)],1); key=[tuple(int(x) for x in cl[j,:r[j]]) for j in range(len(d))]; j=np.array([ix[k] for k in key])
        s.W=np.zeros((s.no,M.N)); np.add.at(s.W,(orb[j],d["i"]),d["c"]); s.W/=s.osz[:,None]; s.W[orb[0],M.one]=1/M.K      # average of the monomials of the orbit
        s.X=s.configs(nmax or {1:14,2:9,3:6,4:4}[h]); s.P=s.phi(s.X); s.pool=None
    def configs(s,n,lo=1):
        nc=s.nc; out=[]
        for r in range(lo,n+1):
            c=np.array(list(cwr(range(nc),r)),dtype=np.int64).reshape(-1,r); X=np.zeros((len(c),nc),np.int64); np.add.at(X,(np.repeat(np.arange(len(c)),r),c.ravel()),1); out.append(s.keep(X))
        return np.vstack(out)
    def keep(s,X):
        X=X[s.covers(X)]; b=(X.max(initial=0)+1); pw=np.array([float(b)**k for k in range(s.nc)]); k0=X@pw; ok=np.ones(len(X),bool)
        for g in s.G: ok&=k0<=X[:,g]@pw
        return X[ok]
    def covers(s,X):
        H=1<<s.h; ok=np.ones(len(X),bool)
        for A in range(H): ok&=(X[:,[U for U in range(H) if U&~A==0]+[H+U for U in range(H) if U&A==0]]>0).any(1)
        return ok
    def phi(s,X):
        out=np.zeros((len(X),s.no)); X=X.astype(float)
        for r in range(5):
            j=[q for q,c in enumerate(s.mono) if len(c)==r]; c=np.array([s.mono[q] for q in j]).reshape(len(j),r)
            for a in range(0,len(X),4000):
                V=np.ones((len(X[a:a+4000]),len(j)))
                for t in range(r): V*=X[a:a+4000][:,c[:,t]]
                o=s.orb[j]; np.add.at(out[a:a+4000].T,o,V.T)
        return out/s.osz
    def cut(s,T,rounds=12,verbose=False):
        """returns (violation, polynomial coefficients on orbits, row)"""
        E=s.W@T; sc=np.maximum(np.abs(s.W)@(s.ref if hasattr(s,"ref") else T),1e-6); one=s.orb[0]; P=s.P/sc; e=E/sc; keep=np.arange(len(P)) if len(P)<1500 else np.unique(np.r_[np.argsort(s.X.sum(1),kind="stable")[:700],np.random.default_rng(0).choice(len(P),500,replace=False)])
        if s.pool is not None: keep=np.unique(np.r_[keep,s.pool])
        pen=np.ones(s.no); pen[one]=1e3
        for it in range(rounds):
            A=np.hstack([P[keep].T,np.eye(s.no),-np.eye(s.no)]); R=linprog(np.r_[np.zeros(len(keep)),pen,pen],A_eq=A,b_eq=e,bounds=(0,None),method="highs"); y=-R.eqlin.marginals; val=P@y      # y.e = -violation, want val>=0
            bad=np.nonzero(val<-1e-7)[0]
            if verbose: print("    it",it,"cols",len(keep),"obj",R.fun,"bad",len(bad),val.min(),flush=True)
            if R.fun<1e-7 or not len(bad): break
            keep=np.unique(np.r_[keep[(R.x[:len(keep)]>0)|(val[keep]<1e-3)],bad[np.argsort(val[bad])[:600]]])
        s.pool=keep; p=y/sc; return R.fun,p,p@s.W,val.min()
if __name__=="__main__":
    import sys,pickle; from l4e import *; import gold
    from itertools import combinations
    if sys.argv[1]=="t":
        rng=np.random.default_rng(5); v,K=9,7; F=set()
        while len(F)<K: F.add(tuple(sorted(int(q) for q in rng.choice(v,5,replace=False))))
        F=sorted(F); M=LP4(v,K); T=gold.Tvec(M,F)
        for h,sz in ((1,4),(2,3),(3,3)):
            C=Cover(M,h,sz,nmax=2); acc=np.zeros(C.no); n=0
            for fr in permutations(range(v),h):
                rest=[x for x in range(v) if x not in fr]
                for Rd in combinations(rest,sz):
                    Rd=set(Rd); X=np.zeros((1,C.nc),int); n+=1
                    for e in F:
                        o=set(e)-set(fr); m=sum(1<<t for t in range(h) if fr[t] in e)
                        if o<=Rd: X[0,m]+=1
                        elif not o&Rd: X[0,(1<<h)+m]+=1
                    acc+=C.phi(X)[0]
            print("brute",h,sz,"orbits",C.no,"max diff",np.abs(acc/n-C.W@T).max(),"max",(acc/n).max(),flush=True)
    else:
        for v in [int(q) for q in sys.argv[2].split(",")]:
            M=LP4(v,41,1); T=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0)*M.col
            for h in [int(q) for q in sys.argv[3].split(",")]:
                t=time.time(); C=Cover(M,h); t1=time.time(); r=C.cut(T,verbose=False); print(f"v={v} h={h} s={C.s} orbits {C.no} configs {len(C.X)} mean relevant {sum(C.W[C.orb[1+c]]@T for c in range(C.nc)):.2f} VIOLATION {r[0]:.3e} worst {r[3]:.1e} row.T {r[2]@T:.3e} [{t1-t:.0f}+{time.time()-t1:.0f}s]",flush=True)
