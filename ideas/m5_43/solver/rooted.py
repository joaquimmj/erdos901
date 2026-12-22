# rooted.py: cover cuts rooted at one edge e_0 that has a red and a blue vertex outside the free set.  root = (U0 = free vertices in e_0, q0 = its number of red vertices).
#   sum over e_0 with that position of p(X) >= 0, p of degree <= 3 (three more edges), p(X) >= 0 on the admissible X; pair counting is sharpened by the known term of e_0.
import sys,time,itertools,numpy as np; from math import comb,factorial; from scipy.optimize import linprog
from dom import domain,inside
def Cb(n,k):
    n,k=np.asarray(n),np.asarray(k); T=np.array([[comb(a,b) if b>=0 else 0 for b in range(-30,45)] for a in range(45)],float); return T[np.maximum(n,0),k+30]*(n>=0)
def moments(M,h,s,U0,q0,mons):
    """matrix: row = class monomial (<=3 classes), column = orbit; number of placements over (v)_h C(v-h,s)"""
    v=M.v; out=np.zeros((len(mons),M.N)); den=float(np.prod([v-i for i in range(h)]))*comb(v-h,s)
    for l,cl in enumerate(mons):
        r=len(cl); m,ix=M.ot[r+1]; m=np.asarray(m).copy(); ix=np.asarray(ix); w=np.ones(len(m)); R=1<<r
        for t in range(h):
            k=sum(1<<j for j in range(r) if cl[j]>>t&1)|(R if U0>>t&1 else 0); w*=m[:,k]; m[:,k]-=1
        blue=sum(1<<j for j in range(r) if cl[j]>>h); g=w>0; red=np.zeros(len(m),int); rin=np.zeros(len(m),int)
        for k in range(2*R):
            kk=k&(R-1)
            if not kk: continue
            if kk&blue and kk&~blue: g&=m[:,k]==0
            elif not kk&blue: red+=m[:,k]; rin+=m[:,k]*(k>=R)
        need=q0-rin; np.add.at(out[l],ix[g],(w*Cb(m[:,R],need)*Cb(m[:,0],s-red-need))[g]/den)
    return out
class Root:
    def __init__(o,M,h,s,U0,q0):
        o.M,o.h,o.s,o.U0,o.q0=M,h,s,U0,q0; b=M.v-h-s; o.mons=[c for d in range(4) for c in itertools.combinations_with_replacement(range(2<<h),d)]; G,r=domain(h,s,b,M.K); n0=bin(U0).count("1"); r=r.copy()
        for i,g in enumerate(itertools.product((0,1,2),repeat=h)):
            a=sum(1 for t in range(h) if g[t]==1 and U0>>t&1); c=sum(1 for t in range(h) if g[t]==2 and U0>>t&1); r[i]-=6-(q0+a)*(5-n0-q0+c)
        o.G,o.r=G,r; o.W=moments(M,h,s,U0,q0,o.mons)
    def points(o):
        """all admissible X"""
        c=2<<o.h; X=np.zeros((1,0),np.int8); H=1<<o.h
        for j in range(c):                                     # partial sums must respect every inequality (coefficients >= 0)
            top=min(int((o.r[o.G[:,j]>0]//o.G[o.G[:,j]>0,j]).min()),60); L=[]
            for a in range(top+1):
                Y=np.hstack([X,np.full((len(X),1),a,np.int8)]); L.append(Y[(Y.astype(np.int32)@o.G[:,:j+1].T<=o.r).all(1)])
            X=np.vstack(L)
        ok=np.ones(len(X),bool)
        for A in range(H): ok&=X[:,[U for U in range(H) if U&~A==0]+[H+U for U in range(H) if U&A==0]].any(1)
        return X[ok]
    def ev(o,X):
        X=X.astype(np.float32); return np.stack([np.prod(X[:,list(m)],1) if m else np.ones(len(X),np.float32) for m in o.mons],1)
    def sep(o,T,T0,X,rounds=60,seed=0):
        """min p.e with p >= 0 on the admissible points and p.e0 = 1"""
        e,e0=o.W@T,o.W@T0; sc=np.maximum(np.abs(o.ev(X[:: max(1,len(X)//20000)])).max(0),1.); rng=np.random.default_rng(seed); P=X[rng.choice(len(X),min(3000,len(X)),replace=False)]
        for it in range(rounds):
            z=linprog(e/sc,A_ub=-(o.ev(P)/sc),b_ub=np.zeros(len(P)),A_eq=[e0/sc],b_eq=[1.],bounds=(-1e4,1e4),method="highs"); 
            if z.status: return None,None
            p=z.x/sc; val=np.concatenate([o.ev(X[i:i+400000])@p.astype(np.float32) for i in range(0,len(X),400000)]); i=np.argpartition(val,min(1500,len(val)-1))[:1500]; i=i[val[i]<-1e-6]
            if not len(i) or z.fun>-1e-7: break
            P=np.vstack([P,X[i]])
        return z.fun-0.,p,float(min(val.min(),0)),it
if __name__=="__main__" and sys.argv[1]!="test":
    import pickle; from l19 import Drv
    v,K,h=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); T=np.maximum(q["x"],0)*D.M.col; T0=D.x0*D.M.col; t0=time.time()
    for s in ((v-h)//2,(v-h)//2-1):
        for j in range(h+1):
            for q0 in range(1,5-j):
                o=Root(D.M,h,s,(1<<j)-1,q0); X=o.points(); z=o.sep(T,T0,X); print(f"v={v} h={h} s={s} root free {j} red {q0}: points {len(X)} value {z[0]:.3e} worst point {z[2]:.1e} rounds {z[3]} [{time.time()-t0:.0f}s]" if z[0] is not None else "lp failed",flush=True)
elif __name__=="__main__":                                    # moments against direct counting on a small hypergraph
    import random; from collections import Counter
    v,K=9,5; E=[frozenset(e) for e in random.Random(3).sample(list(itertools.combinations(range(v),5)),K)]
    class M: pass
    M.v,M.K=v,K; tup={}; M.ot={}
    for r in(1,2,3,4):
        C=Counter()
        for t in itertools.product(E,repeat=r): C[tuple(sum(1 for x in range(v) if sum((x in t[j])<<j for j in range(r))==k) for k in range(16))]+=1
        ks=list(C); M.ot[r]=(np.array(ks),np.arange(len(tup),len(tup)+len(ks))); tup.update({(r,k):C[k] for k in ks})
    M.N=len(tup); T=np.array(list(tup.values()),float); n=0
    for h,s,U0,q0 in((1,4,0,2),(1,4,1,1),(2,3,1,2),(2,4,3,1),(2,3,0,3)):
        mons=[(),(0,),(1,),(2<<h>>1,),(0,(2<<h)-1),(1,1<<h),(1,1,(1<<h)+1),(0,1,1<<h)]; W=moments(M,h,s,U0,q0,mons)@T; S=np.zeros(len(mons)); c=0
        for F in itertools.permutations(range(v),h):
            rest=[x for x in range(v) if x not in F]
            for R in map(set,itertools.combinations(rest,s)):
                X=np.zeros(2<<h); B=set(rest)-R; c+=1
                for e in E:
                    U=sum(1<<t for t in range(h) if F[t] in e)
                    if not e&B: X[U]+=1
                    elif not e&R: X[(1<<h)+U]+=1
                y=sum(1 for e in E if sum(1<<t for t in range(h) if F[t] in e)==U0 and len(e&R)==q0); S+=y*np.array([np.prod(X[list(m)]) for m in mons])
        assert np.allclose(W,S/c),(h,s,U0,q0,W,S/c); n+=1
    print("rooted moments equal direct counting:",n,"cases")
