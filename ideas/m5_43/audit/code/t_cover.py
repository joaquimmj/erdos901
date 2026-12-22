"""independent brute force of the cover test (h=1,2,3), definition from SPEC 3.6; compares with cov_test of check42"""
import sys, itertools, random, numpy as np
from fractions import Fraction as F
sys.dont_write_bytecode=True
import check42 as C
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 5)
def dom(h,N,K,s,b):
    n=2<<h; H=1<<h
    # all X with total<=N : compositions
    if n<=8 and N<=14 or n<=4:
        A=np.array([ [b-a-1 for a,b in zip((-1,)+c,c)] for c in itertools.combinations(range(N+n),n)],dtype=np.int64)
    else:
        A=np.array([ [b-a-1 for a,b in zip((-1,)+c,c)] for c in itertools.combinations(range(N+n),n)],dtype=np.int64)
    ok=np.ones(len(A),bool)
    for col in range(H):          # colouring: x_t red iff bit
        some=np.zeros(len(A),bool)
        for U in range(H):
            if all(col>>t&1 for t in range(h) if U>>t&1): some|=A[:,U]>0
            if all(not col>>t&1 for t in range(h) if U>>t&1): some|=A[:,H+U]>0
        ok&=some
    ok1=ok.copy()
    for st in itertools.product('rbu',repeat=h):
        lhs=0
        for U in range(H):
            mem=[t for t in range(h) if U>>t&1]; o=5-len(mem); r=sum(st[t]=='r' for t in mem); bl=sum(st[t]=='b' for t in mem)
            lhs=lhs+A[:,U]*(6-(o+r)*bl)+A[:,H+U]*(6-r*(o+bl))
        ok&= lhs<=6*K-(s+st.count('r'))*(b+st.count('b'))
    return A,ok1,ok
def sym(h,exch,k):
    out=[]
    H=1<<h
    for pi in itertools.permutations(range(h)):
        f=lambda c:(c&H)|sum(1<<pi[t] for t in range(h) if c>>t&1)
        out.append(tuple(f(c) for c in k))
        if exch: out.append(tuple(f(c)^H for c in k))
    return out
tot=neg=iii=0
cases=[(1,rng.randint(2,6),rng.randint(2,6)) for _ in range(12)]+[(2,rng.randint(2,6),rng.randint(2,6)) for _ in range(12)]+[(2,4,4),(2,5,5),(1,4,4)]+[(3,3,3),(3,4,4),(3,3,5),(3,4,3)]
for h,s,b in cases:
    top={1:14,2:9,3:5}[h]
    N=rng.randint(2,top); K=N+(s*b+5)//6
    assert C.cov_N(type('X',(),{'K':K,'v':h+s+b}),h,s)==N
    A,ok1,ok=dom(h,N,K,s,b); n=2<<h; exch=s==b
    D=A[ok]
    for rep in range(40):
        # p: random low-degree symmetrised poly shifted to be borderline on the domain
        ks=[tuple(rng.randrange(n) for _ in range(rng.randint(1,4))) for _ in range(rng.randint(1,6))]
        P=[(k,F(rng.randint(-9,9),rng.randint(1,7))) for k in ks]
        L=1
        for _,c in P: L=L*c.denominator//C.gcd(L,c.denominator)
        g=sym(h,exch,())and len(sym(h,exch,()))
        def ev(M):
            tv=np.zeros(len(M),dtype=np.int64)
            for k,c in P:
                for kk in sym(h,exch,k):
                    t=np.full(len(M),int(c*L),dtype=np.int64)
                    for x in kk: t=t*M[:,x]
                    tv+=t
            return tv            # = L*g*p
        if len(D)==0: mn=0
        else: mn=int(ev(D).min())
        eps=rng.choice([0,1])
        Q=P+[((),F(-mn-eps,L*g))]     # min on the domain is exactly 0 (eps=0) or -1/(Lg)
        got=C.cov_test(h,N,exch,Q,K,s,b)
        want= eps==1 and len(D)>0
        assert (got is not None)==want,(h,s,b,K,N,Q,got,want)
        if got is not None:
            i=np.where((A==np.array(got)).all(1))[0][0]; assert ok[i]
            Dv=ev(np.array([got]))[0]-mn-eps; assert Dv<0
        tot+=1; neg+=want
        if len(D) and int(ev(A[ok1]).min())<mn: iii+=1
print('agree',tot,'negative',neg,'where (iii) changes the minimum',iii)
