import sys,json,time,importlib
from fractions import Fraction as F
import mine
base='SCRATCH/m38lp/'
sys.dont_write_bytecode=True
K=int(sys.argv[1]); f=sys.argv[2]
sys.path.insert(0,base+'exact%d/check'%K); C=importlib.import_module('check%d'%K)
c=json.load(open(f)); v=c['v']; rows=[r for r in c['rows'] if r['f']=='cov']
print([len(mine.types(v,r)) for r in (1,2,3,4)],flush=True)
t=time.time()
s=rows[0]['s']; assert all(r['h']==3 and r['s']==s for r in rows)
acc=mine.folded(v,K,3,s,[r['p'] for r in rows]); print('mine',time.time()-t,flush=True)
X=C.Ctx(v,K); rep={}
for m,o in X.orb.items(): rep.setdefault(o,mine.canon(m))
assert len(set(rep.values()))==X.n
bad=0;nz=0
for i,r in enumerate(rows):
    vec=[F(0)]*X.n
    C.fold_rows(X,[(F(1),C.row_cov(X,3,s,[(tuple(k),F(x)) for k,x in r['p']]))],vec)
    for o in range(X.n):
        bad+= vec[o]!=acc[i].get(rep[o],0); nz+=vec[o]!=0
    print('row',i,'orbits',X.n,'four-edge orbits',X.d.count(4),'mismatches so far',bad,'nonzero',nz,flush=True)
print('total time',time.time()-t)
