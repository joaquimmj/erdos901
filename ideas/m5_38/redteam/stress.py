import sys, random, time, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from ref import *
v,K,seed=map(int,sys.argv[1:4]); rng=random.Random(seed); R=Ref(v,K); sp=C.Space(v,K); o2c={o:R.can[m] for m,o in sp.orbit.items()}; t0=time.time()
worst=0; nz=0; n=0
for rep in range(int(sys.argv[4])):
  for k in range(5):
    G=rng.choice([1,2,3,7,20]); top=rng.choice([.01,.5,3,40]); lo=rng.choice([0,-1])
    L=lambda n:['%.5f'%rng.uniform(lo,top) for _ in range(n)]; J=5 if k else 1; pv=rng.choice([0,.5,1])
    ks=rng.choice(['0','1','2','012','12'])
    o=dict(k=k,G=G,y='1',useV=[int(rng.random()<pv) for _ in range(G)],LX=L(G),LY=L(G),L1=[L(G) for _ in range(J)],L2=[L(G) for _ in range(min(J,4))],kind=[[''.join(rng.choice(ks) for _ in range(a,G)) for a in range(G)] for _ in range(min(J,4))])
    a=R.order(o); b={o2c[x]:q/C.UNIT for x,q in sp.order_row(o).items()}
    for x in set(a)|set(b):
        p,q=a.get(x,0),b.get(x,0); d=abs(p-q)/max(abs(p),abs(q),1e-9); nz+=q!=0; n+=1
        if d>worst: worst=d; arg=(k,G,top,lo,ks,p,q,x)
print('order: coefficients',n,'nonzero',nz,'worst per-coefficient rel diff %.1e'%worst,arg,'%.0fs'%(time.time()-t0),flush=True)
subs={nf:list({R.sub(m,nf) for m in R.types}) for nf in (1,2,3)}; m=0
for rep in range(int(sys.argv[5])):
  for fam,nf in dict(P=3,I=2,T=1,F=0,D=3,DD=2,C=3,CC=2).items():
    k=rng.randint(-2,12); r=rng.choice(subs[nf]) if nf else (v,)
    if fam in 'PITF': c=tuple(rng.choice([rng.randint(0,x),0,x]) for x in r)
    elif fam[0]=='D': c=(rng.choice([i for i,x in enumerate(r) if x]),)
    else: c=rng.choice([(a,b) for a in range(len(r)) for b in range(len(r)) if r[a] and r[b]-(a==b)>0])
    tag='F:%d,%d,%d'%(c[0],k,rng.randint(-2,12)) if fam=='F' else '%s%s:%s|%s'%(fam,k if fam in('I','T','DD','CC') else '',','.join(map(str,r)),','.join(map(str,c)))
    a=R.base(tag); x,d=sp.base_row(tag); assert {o:q for o,q in a.items() if q}=={o2c[o]:Fr(q,d) for o,q in x.items() if q},tag; m+=1
print('base rows equal',m,'%.0fs'%(time.time()-t0))
