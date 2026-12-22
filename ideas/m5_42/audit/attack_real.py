"""Real non-2-colourable hypergraphs with every pair covered, at every v = 17..29, against the ROWS AND BLOCKS OF THE REAL CERTIFICATE of that v
(same parameters and multipliers, K = number of edges of the example): each row, each block must be >= 0, each equality 0, VALUE >= 0.   real.py v seed"""
import sys, os, json, math, random, itertools; from fractions import Fraction as F; from collections import Counter, defaultdict
import numpy as np; from direct import ck, num, here
def toft():
    P=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]; E=[tuple(f)+(7+i,12+i) for f in P for i in range(5)]
    return E+[tuple((7 if s>>i&1 else 12)+i for i in range(5)) for s in range(32) if bin(s).count("1")%2]
def noncol(E,v):
    ms=[sum(1<<x for x in e) for e in E]; good=0
    for lo in range(0,1<<(v-1),1<<22):
        S=np.arange(lo,min(lo+(1<<22),1<<(v-1)),dtype=np.int64); bad=np.zeros(len(S),bool)
        for m in ms: a=S&m; bad|=(a==m)|(a==0)
        if not bad.all(): return False
    return True
def example(v,seed):
    rng=random.Random(seed); perm=rng.sample(range(v),v); E={tuple(sorted(perm[x] for x in e)) for e in toft()}
    while True:
        cov={p for e in E for p in itertools.combinations(e,2)}; un=[p for p in itertools.combinations(range(v),2) if p not in cov]; deg=Counter(x for e in E for x in e); low=[x for x in range(v) if deg[x]<math.ceil((v-1)/4)]
        if not un and not low: return sorted(E)
        best=None                                   # add one edge through an uncovered pair, the best of 40 random ones
        for _ in range(40):
            p=set(rng.choice(un)) if un else {low[0]}
            e=tuple(sorted(p|set(rng.sample([x for x in range(v) if x not in p],5-len(p))))); g=sum(q not in cov for q in itertools.combinations(e,2))
            if e not in E and (best is None or g>best[0]): best=(g,e)
        E.add(best[1])
def Tvec(X,E):
    K,v=len(E),X.v; e=[sum(1<<x for x in q) for q in E]; cnt=Counter(); pc=np.array([bin(i).count("1") for i in range(1<<15)],np.int64); P=lambda a: pc[a&32767]+pc[a>>15&32767]; A=np.array(e,np.int64)
    for a in range(K):
        for b in range(K):
            reg=[~(A[a]|A[b]),A[a]&~A[b],A[b]&~A[a],A[a]&A[b]]; code=np.zeros((K,K),np.int64)
            for q in range(1,4): code=(code*6+P(reg[q]&A)[:,None])*6+P(reg[q]&A)[None,:]; code=code*6+P(reg[q]&A[:,None]&A[None,:])
            code=code*6+P(reg[0]&A[:,None]&A[None,:]); u,c=np.unique(code,return_counts=True); ab=int(P(A[a]&A[b]))
            for x,y in zip(u.tolist(),c.tolist()): cnt[ab,x]+=y
    T=[None]*X.n; seen=0
    for (i,x),y in cnt.items():
        t0=x%6; x//=6; m=[0]*16; sz=[v-10+i,5-i,5-i,i]; J=L=0
        for q in (3,2,1): t=x%6; x//=6; l=x%6; x//=6; j=x%6; x//=6; m[12+q]=t; m[4+q]=j-t; m[8+q]=l-t; m[q]=sz[q]-j-l+t; J+=j; L+=l
        m[12]=t0; m[4]=5-J-t0; m[8]=5-L-t0; m[0]=sz[0]-m[4]-m[8]-t0; m=tuple(m); o=X.orb[m]; assert T[o] in (None,y); T[o]=y; seen+=y
    assert seen==K**4; T=[t or 0 for t in T]; assert all(t<=math.perm(K,d) for t,d in zip(T,X.d)); return T
def placements(E,v,h,s,n,rng):
    """(i) and (ii) of the cover rows on random placements"""
    K=len(E); N=K-math.ceil(F(s*(v-h-s),6)); worst=0
    for _ in range(n):
        p=rng.sample(range(v),h+s); fr,red=p[:h],set(p[h:]); X=[0]*(2<<h)
        for e in E:
            o=[x for x in e if x not in fr]; U=sum(1<<i for i,x in enumerate(fr) if x in e)
            if all(x in red for x in o): X[U]+=1
            elif not any(x in red for x in o): X[(1<<h)+U]+=1
        assert sum(X)<=N; worst=max(worst,F(sum(X),N))
        for A in range(1<<h): assert any(X[U] and U&~A==0 or X[(1<<h)+U] and U&A==0 for U in range(1<<h))
    return float(worst)
if __name__=="__main__":
    v,seed=map(int,sys.argv[1:3]); E=example(v,seed); K=len(E); assert len(set(E))==K and noncol(E,v)
    X=ck.Ctx(v,K); T=Tvec(X,E); C=json.load(open(os.path.join(here,"../certs/c_%d_41.json"%v))); dot=lambda c: sum((a*t for a,t in zip(c,T) if a and t),F(0)); ck.cov_test=lambda *a: None
    n=defaultdict(int); low={}; tot=[F(0)]*X.n; bad=0
    def rec(f,c,sign=True):
        global bad
        x=dot(c); n[f]+=1; low[f]=min(low.get(f,x),x)
        if sign and x<0: bad+=1; print("  NEGATIVE",v,f,float(x),flush=True)
        for i,a in enumerate(c): tot[i]+=a
    c=[F(0)]*X.n
    for a,mu in C["eq"]: e=[F(0)]*X.n; ck.fold_rows(X,[(num(mu),ck.eq(X,tuple(a)))],e); assert dot(e)==0; n["eq"]+=1; tot=[p+q for p,q in zip(tot,e)]
    for o in C["rows"]: e=[F(0)]*X.n; ck.fold_rows(X,[ck.read_row(X,o,C["covering"],"")],e); rec(o["f"],e,o["f"]!="cov")   # the sign of p is only claimed for N of K=41
    bl=[ck.read_block(X,o,C["covering"],"") for o in C["blocks"]]
    g=defaultdict(list)
    for b in bl: g[b[0]].append(b)
    for f,L in g.items():
        if f in("loc","panel"):
            for i in range(0,len(L),25): e=[F(0)]*X.n; ck.fold_blocks(X,L[i:i+25],e); rec(f,e)          # groups of 25 blocks, for time
        else:
            for b in L: e=[F(0)]*X.n; ck.fold_blocks(X,[b],e); rec(f,e)
    val=X.value(tot); ct=dot(tot); rng=random.Random(seed); w=[placements(E,v,h,(v-h)//2,3000,rng) for h in (1,2,3)]
    print("v %d K %d non-2-colourable, all pairs covered: negative rows/blocks %d; checked %s; c.T %.4e <= VALUE %.4e (not negative: %s); 9000 placements cover, max total/N %.3f"%(v,K,bad,dict(n),ct,val,val>=ct and val>=0,max(w)),flush=True)
