import json,sys; sys.dont_write_bytecode=True
from fractions import Fraction as F
import check42 as C
C.THREADS=1
f=sys.argv[1]; c=json.load(open('certs/'+f)); o=[o for o in c['rows'] if o['f']=='cov'][0]; h,s=o['h'],o['s']; b=c['v']-h-s; N=C.cov_N(type('X',(),{'K':42,'v':c['v']}),h,s); ex=s==b
p=[(tuple(k),F(x)) for k,x in o['p']]; print(f,h,s,b,N,ex)
def pv(X): 
    r=F(0); G=C.cov_group(h,ex)
    for k,x in p:
        for g in G:
            t=x
            for q in k: t*=X[g[q]]
            r+=t/len(G)
    return r
Y=C.cov_test(h,N,ex,p,10**6,s,b); print('without (iii):',Y, Y and float(pv(Y)))
c0=dict(p).get((),F(0)); print('p_()',float(c0))
for d in (F(1,10),F(1,100),F(1,1000),F(1,10**5)):
    q=p+[((),-abs(c0)*d)]; Y=C.cov_test(h,N,ex,q,42,s,b); print('constant lowered by',float(d),'->',Y, Y and float(pv(Y)),flush=True)
    if Y is None: break
