# (c) random covered 5-uniform hypergraphs: exact average over ALL placements of X^k and of p(X), against sum_m phi_r(m) T_r[m] (mine and the checker's folded form)
import sys,json,random,importlib
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import comb,perm
import mine
sys.dont_write_bytecode=True
base='SCRATCH/m38lp/'
sys.path.insert(0,base+'exact42/check'); import check42 as C
rng=random.Random(7)
cert=[r['p'] for r in json.load(open(base+'exact42/certs/c_25_42.json'))['rows'] if r['f']=='cov'][0]
def covered(v):
    P=set(combinations(range(v),2));E=set()
    while P:
        p=rng.choice(sorted(P)); e=max((tuple(sorted(p+tuple(rng.sample([x for x in range(v) if x not in p],3)))) for _ in range(30)),key=lambda e:sum(q in P for q in combinations(e,2)))
        E.add(e);P-=set(combinations(e,2))
    return [frozenset(e) for e in sorted(E)]
def typ(t,v):
    m=[0]*(1<<len(t))
    for x in range(v): m[sum(1<<i for i,e in enumerate(t) if x in e)]+=1
    return tuple(m)
tot=0;ineq=0;tight=0
for trial in range(int(sys.argv[1])):
    v=rng.choice([9,9,10,10,11]);E=covered(v);K=len(E);h=rng.choice([2,3,3,3]);s=rng.randint(1,v-h-1);b=v-h-s
    if trial%4==0 and (v-h)%2==0: s=b=(v-h)//2
    H=1<<h
    N=K-(-(-s*b//6))
    # exact law of X
    law=Counter()
    for f in permutations(range(v),h):
        rest=[x for x in range(v) if x not in f]
        for S in combinations(rest,s):
            S=set(S);X=[0]*(2*H)
            for e in E:
                U=0;red=blue=False
                for x in e:
                    if x in f: U|=1<<f.index(x)
                    elif x in S: red=True
                    else: blue=True
                if red!=blue: X[U+(H if blue else 0)]+=1
            law[tuple(X)]+=1
    n=sum(law.values());assert n==perm(v,h)*comb(v-h,s)
    pc=lambda z:bin(z).count('1')
    for X in law:
        assert sum(X)<=N
        for A in range(H):
            for B in range(H):
                if A&B: continue
                # definition of (iii)
                l=sum((6-(5-pc(U)+pc(U&A))*pc(U&B))*X[U]+(6-pc(U&A)*(5-pc(U)+pc(U&B)))*X[H+U] for U in range(H))
                r=6*K-(s+pc(A))*(b+pc(B)); assert l<=r; ineq+=1; tight+=l==r
    # T_r
    T=[None]+[Counter(typ(t,v) for t in product(E,repeat=r)) for r in (1,2,3,4)]
    laws={m:mine.law(m,h,s) for r in (1,2,3,4) for m in T[r]}
    Ek=defaultdict(int)
    for m,c in ((m,c) for r in (1,2,3,4) for m,c in T[r].items()):
        for k,x in laws[m].items(): Ek[k]+=c*x
    ks=[tuple(rng.randrange(2*H) for _ in range(rng.randint(1,4))) for _ in range(150)]+rng.sample(sorted(Ek),min(150,len(Ek)))
    items=list(law.items())
    for k in ks:
        a=0
        for X,c in items:
            for q in k: c*=X[q]
            a+=c
        assert a==Ek.get(k,0),(v,K,h,s,k); tot+=1
    # full polynomial through the checker's folding: certificate p for h=3, random p for h=2
    p=[(tuple(k),F(x)) for k,x in cert] if h==3 else [(tuple(rng.randrange(8) for _ in range(rng.randint(0,4))),F(rng.randint(-50,50),rng.randint(1,9))) for _ in range(80)]
    XX=C.Ctx(v,K);vec=[F(0)]*XX.n;C.fold_rows(XX,[(F(1),C.row_cov(XX,h,s,p))],vec)
    To=[0]*XX.n
    for m in XX.orb: To[XX.orb[m]]=T[4].get(m,0)
    lhs=sum(a*b for a,b in zip(vec,To))
    rhs=F(0)
    for X,c in items:
        t=F(0)
        for k,x in p:
            for q in k: x=x*X[q]
            t+=x
        rhs+=t*c
    assert lhs==rhs/n,(v,K,h,s); 
    # G-average has the same mean
    q=C.cov_symmetrised(h,s==b,p)
    rq=F(0)
    for X,c in items:
        t=0
        for k,x in q.items():
            for z in k: x=x*X[z]
            t+=x
        rq+=t*c
    nzk=[(k,x) for k,x in q.items()]
    ratio=(rq/rhs) if rhs else None
    print('v',v,'K',K,'h',h,'s',s,'b',b,'placements',n,'distinct X',len(law),'E p',float(lhs),'ok; symmetrised/raw ratio',ratio,flush=True)
print('monomial means equal:',tot,'; (iii) instances',ineq,'tight',tight)
