"""the full certificate on random hypergraphs with exactly 41 distinct edges on v vertices: K*c[ONE]+sum c T must be <= VALUE < 0"""
import sys; from real import *; from direct import checker_c
for v in map(int,sys.argv[1:]):
    C=json.load(open(here+"/../certs/c_%d_41.json"%v)); X=ck.Ctx(v,41); res=checker_c(X,C); c=[sum(q,F(0)) for q in zip(*res.values())]; val=X.value(c); out=[]
    for seed in range(4):
        rng=random.Random(seed); E=set()
        while len(E)<41: E.add(tuple(sorted(rng.sample(range(v),5))))
        T=Tvec(X,sorted(E)); dot=lambda c: sum((a*t for a,t in zip(c,T) if a and t),F(0)); assert dot(res["eq"])==0; x=dot(c); assert x<=val<0
        assert all(dot(res[f])>=0 for f in("A","B1","G1") if f in res); out.append("%.3e"%x)
    print("v",v,"K 41: VALUE %.4e, c.T on 4 random hypergraphs"%val,out,"equalities 0, A/B1/G1 >= 0",flush=True)
