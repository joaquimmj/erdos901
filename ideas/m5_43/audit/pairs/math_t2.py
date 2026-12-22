import sys, random, itertools as I, collections
from fractions import Fraction as F
from math import comb, perm
import numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,sys.argv[1]); import check42 as C
C.THREADS=1
rng=random.Random(4242)
pc=lambda x:bin(x).count('1')
def part(h): return [(A,B) for A in range(1<<h) for B in range(1<<h) if not A&B]
def ineq(h,s,b,K):
    out=[]
    for A,B in part(h):
        w=[]
        for col in (0,1):
            for U in range(1<<h):
                o=5-pc(U); red=pc(U&A)+(o if col==0 else 0); blu=pc(U&B)+(o if col==1 else 0)
                w.append(6-red*blu)
        out.append((w,6*K-(s+pc(A))*(b+pc(B))))
    return out
def classes(E,Fr,S,Bl):
    r=[]
    for e in E:
        out=e-set(Fr)
        assert out
        U=sum(1<<i for i,x in enumerate(Fr) if x in e)
        if out<=S: r.append((e,U))
        elif out<=Bl: r.append((e,U+(1<<len(Fr))))
    return r
def direct(E,Fr,S,Bl,stat,must=True):
    """from the definition: actual sets R',B', actual intersections"""
    h=len(Fr); rel=classes(E,Fr,S,Bl); X=[0]*(2<<h)
    for e,c in rel: X[c]+=1
    q=ineq(h,len(S),len(Bl),len(E)); viol=0
    for (A,B),(w,r) in zip(part(h),q):
        R=S|{Fr[t] for t in range(h) if A>>t&1}; L=Bl|{Fr[t] for t in range(h) if B>>t&1}
        lhs=sum(6-len(e&R)*len(e&L) for e,_ in rel)
        assert lhs==sum(a*x for a,x in zip(w,X)) and r==6*len(E)-len(R)*len(L) and min(w)>=0
        if lhs>r: viol+=1
        stat[h,'n']+=1
        if lhs==r: stat[h,'eq']+=1; stat[h,'eq with relevant edges']+=bool(rel); stat[h,'eq, some vertex uncoloured']+=(A|B)!=(1<<h)-1
    if must: assert viol==0
    assert not must or sum(X)<=len(E)-(-(-len(S)*len(Bl)//6))
    return X,viol
def randcov(v,extra=0):
    P=set(I.combinations(range(v),2)); E=set()
    while P:
        x,y=rng.choice(sorted(P)); best=None
        for _ in range(15):
            e=frozenset([x,y]+rng.sample([z for z in range(v) if z not in(x,y)],3)); g=sum(p in P for p in I.combinations(sorted(e),2))
            if best is None or g>best[0]: best=(g,e)
        E.add(best[1]); P-=set(I.combinations(sorted(best[1]),2))
    for _ in range(extra): E.add(frozenset(rng.sample(range(v),5)))
    return list(E)
# Checker's admissible set = mine: exact max over my brute set of random G-symmetric quadratics
def allX(n,N):
    def rec(n,N):
        if n==1: return np.arange(N+1)[:,None]
        out=[]
        for t in range(N+1):
            r=rec(n-1,N-t); out.append(np.hstack([np.full((len(r),1),t),r]))
        return np.vstack(out)
    return rec(n,N)
cache={}; cnt=collections.Counter()
def adm(h,s,b,K):
    N=(6*K-s*b)//6
    if (h,N) not in cache: cache[h,N]=allX(2<<h,N)
    X=cache[h,N]; k1=np.ones(len(X),bool)
    for A in range(1<<h):
        idx=[U for U in range(1<<h) if U&~A==0]+[(1<<h)+U for U in range(1<<h) if U&A==0]; k1&=X[:,idx].sum(1)>0
    k3=k1.copy()
    for w,r in ineq(h,s,b,K): k3&=X@np.array(w)<=r
    return X,k1,k3,N
CASES=[(2,12,12,42),(2,11,13,42),(2,12,12,43),(2,12,13,43)]+[(3,s,b,-(-s*b//6)+n) for n in (4,5,6,7) for s,b in ((1,1),(1,3),(2,2),(2,3),(3,3),(4,3),(6,5),(5,5))]
cases=[(1,rng.randint(1,12),rng.randint(1,12)) for _ in range(40)]+[(2,rng.randint(1,12),rng.randint(1,12)) for _ in range(40)]+[(3,rng.randint(1,12),rng.randint(1,12)) for _ in range(30)]
cases+=[(h,t,t) for h in(1,2,3) for t in(4,5,6,7,11)]
for h,s,b,K in CASES:
    X,k1,k3,N=adm(h,s,b,K); ex=s==b
    if not k3.any():
        assert C.cov_test(h,N,ex,[((),-1)],K,s,b) is None; cnt[h,'empty set: anything accepted']+=1; continue
    for _ in range(6):
        p=[((c,),rng.randint(-9,9)) for c in range(2<<h)]+[(tuple(rng.choices(range(2<<h),k=2)),rng.randint(-3,3)) for _ in range(rng.choice([0,6]))]
        # my own symmetrisation, times |G|
        val=np.zeros(len(X),dtype=np.int64); G=[]
        for pi in I.permutations(range(h)):
            g=[sum(1<<pi[t] for t in range(h) if U>>t&1) for U in range(1<<h)]; g=g+[(1<<h)+u for u in g]; G.append(g)
            if ex: G.append(g[1<<h:]+g[:1<<h])
        for k,co in p:
            for g in G:
                t=np.full(len(X),co,dtype=np.int64)
                for c in k: t=t*X[:,g[c]]
                val+=t
        m=int(val[k3].min()); cnt[h,'(iii) matters']+=m>int(val[k1].min())
        assert C.cov_test(h,N,ex,p+[((),F(-m,len(G)))],K,s,b) is None
        bad=C.cov_test(h,N,ex,p+[((),F(-m-1,len(G)))],K,s,b); assert bad is not None and any((X[k3]==bad).all(1)); cnt[h,'tests']+=1
print('checker set == brute set:',dict(cnt))
