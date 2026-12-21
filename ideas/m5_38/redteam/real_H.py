import sys, json, time, random
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from hyper import *
D='../../ideas/m5_38/certs/m5_%d_37.json'
v=int(sys.argv[1]); rng=random.Random(v); t0=time.time()
E=set(fano51())                                         # non-2-colourable on 0..16; adding edges keeps that
for x in range(v):                                      # one padding edge per pair still uncovered (no search)
    for y in range(x):
        if not any(x in e and y in e for e in E):
            E.add(tuple(sorted([x,y]+rng.sample([z for z in range(v) if z not in (x,y)],3))))
E=sorted(E); K=len(E); assert all(any(x in e and y in e for e in E) for x in range(v) for y in range(x))
cert=json.load(open(D%v),parse_float=Fr); cert['K']=K; sp=C.space(v,K); T=T_vec(E,sp.orbit,sp.size,v)
assert T[sp.one]==K and all(0<=t<=K**d for t,d in zip(T,sp.distinct)); print('v',v,'K',K,'T done %.0fs'%(time.time()-t0),flush=True)
tot=Fr(0); neg=[]; pos=0
for tag,y in cert['base']:
    r,d=sp.base_row(tag); x=Fr(sum(q*T[o] for o,q in r.items()),d); pos+=x>0; tot+=Fr(y)*x
    if x<0: neg.append((tag,float(x)))
assert not neg,neg
for s,mu in cert['eq']: assert sum(q*T[o] for o,q in sp.eq_row(s).items())==0
occ=sum(T[sp.orb((v-sum(s),)+tuple(s))]>0 for s,mu in cert['eq'])
ov=[]
for o in cert['order']:
    x=sum(q*T[a] for a,q in sp.order_row(o).items())/C.UNIT; ov.append((o['k'],round(x/K,4))); assert x>=0; tot+=Fr(o['y'])*Fr(x)
val=C.check(cert); print('  base rows',len(cert['base']),'all >=0, strictly positive',pos,'; eq all 0, occurring',occ,'; order (k, row/K)',ov,'; sum y.row.T %.3g'%float(tot),'; checker value with this K %.3g'%float(val)); assert val>=float(tot)-1e-9>=0
# lemma (*) on random orders
t=np.random.default_rng(1).random((3000,v)); M=[set(e) for e in E]; bad=0
for q in t:
    last=[max(e,key=lambda z:q[z]) for e in E]; f_ok=False
    F={}
    for e,l in zip(M,last): F.setdefault(l,[]).append(e)
    ok=any(all(any(e&f=={y} for e in F.get(y,())) for y in f) for f in M); bad+=not ok
print('  lemma (*) fails on',bad,'of 3000 random orders  %.0fs'%(time.time()-t0),flush=True); assert not bad
