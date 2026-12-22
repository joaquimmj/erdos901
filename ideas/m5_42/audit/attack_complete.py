"""No type is missing: the complete hypergraph has C(v,5)^r ordered r-tuples, each r-type m accounts for v!/prod m_u! of them.
Also T <= (K)_d and d(o) against explicit edges, and the reduction arithmetic of section 1 for every v and K=41."""
import sys, os, math, random; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../check"))
import check41 as ck; from direct import realize
for v in range(17,30):
    X=ck.Ctx(v,41)
    for r in range(1,5): assert len(set(X.types[r]))==len(X.types[r]) and sum(math.factorial(v)//math.prod(map(math.factorial,m)) for m in X.types[r])==math.comb(v,5)**r
    assert set(X.orb)==set(X.types[4]) and sum(X.size)==len(X.types[4]) and X.dmin==math.ceil((v-1)/4)
    for m in X.types[4]: assert len(set(realize(m)))==X.d[X.orb[m]]
    for m in X.types[4][::7]:
        E=realize(m); p=random.sample(range(4),4); t=[0]*16
        for x in range(v): t[sum(1<<i for i in range(4) if x in E[p[i]])]+=1
        assert X.orb[tuple(t)]==X.orb[m]
    print("v",v,"complete, orbits",X.n,flush=True)
ok=[v for v in range(9,300) if v*math.ceil((v-1)/4)<=205]; print("v allowed by v*dmin<=205:",ok[0],"..",ok[-1]); assert ok[-1]==29 and ok==list(range(9,30))
