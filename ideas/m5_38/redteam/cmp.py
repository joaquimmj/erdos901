import sys, json, time
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from ref import *
for v in map(int,sys.argv[1:]):
    t=time.time(); cert=json.load(open(f'../../ideas/m5_38/certs/m5_{v}_37.json'),parse_float=Fr)
    R=Ref(v,37); sp=C.Space(v,37)
    assert set(R.types)==set(sp.orbit) and len(R.types)==len(set(R.types))
    o2c={}
    for m,o in sp.orbit.items(): assert o2c.setdefault(o,R.can[m])==R.can[m]
    assert len(set(o2c.values()))==len(o2c)==len(sp.size); assert all(R.ndist(o2c[o])==sp.distinct[o] for o in o2c)
    c={}
    def acc(row,y):
        for o,q in row.items(): c[o]=c.get(o,0)+y*q
    nb=0
    for tag,y in cert['base']:
        a=R.base(tag); n,d=sp.base_row(tag); b={o2c[o]:Fr(q,d) for o,q in n.items() if q}
        assert {o:q for o,q in a.items() if q}==b,tag; acc(a,Fr(y)); nb+=1; assert Fr(y)>=0
    for sig,mu in cert['eq']:
        a=R.eq(sig); b={o2c[o]:q for o,q in sp.eq_row(sig).items() if q}; assert {o:q for o,q in a.items() if q}==b; acc(a,Fr(mu))
    worst=0
    for o in cert['order']:
        a=R.order(o); b={o2c[x]:q/C.UNIT for x,q in sp.order_row(o).items()}
        s=max(map(abs,b.values())); w=max(abs(a.get(x,0)-b.get(x,0)) for x in set(a)|set(b)); worst=max(worst,w/s); acc({x:Fr(q) for x,q in a.items()},Fr(o['y']))
    val=c[R.one]*37+sum(q*37**R.ndist(o) for o,q in c.items() if q>0 and o!=R.one)
    print(v,'types',len(R.types),'orbits',len(o2c),'base rows equal',nb,'order max rel diff %.1e'%worst,'my value %.12g'%float(val),'checker %.12g'%float(C.check(cert)),'%.0fs'%(time.time()-t),flush=True)
