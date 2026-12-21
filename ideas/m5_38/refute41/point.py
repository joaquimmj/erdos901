# pointwise validity on real non-2-colourable hypergraphs: complete 5-graph on 9 points and toft; module blocks/rows at T(toft) with an independent T
import sys; sys.path.insert(0,"../refute41")
from common import *; from r_panel import Bcount; from r_path2 import rhs,pats,frame,randpar; import time
rng=np.random.default_rng(9); r=random.Random(9); t0=time.time()
for name,(E,v) in (("K_9^5",(list(itertools.combinations(range(9),5)),9)),("toft",toft())):
    m=msk(E); K=len(E); S=np.arange(1<<v); bad=np.zeros(len(S),bool)
    for x in m.tolist(): bad|=((S&x)==x)|((S&x)==0)
    assert bad.all(); deg=min(sum(x in e for e in E) for x in range(v)); lo=9; n1=0; lb={}
    for h in range(0,6):
        for s in range(0,v-h+1):
            L=np.argsort(rng.random((60 if v==9 else 300,v)),1); red=(1<<L[:,:s]).sum(1) if s else np.zeros(len(L),np.int64)
            if v==9 and h>3: continue
            B,_=Bcount(E,m,v,L[:,s:s+h],red); lb[h]=min(lb.get(h,9),B.min()); n1+=len(B)
    print(name,"panel: min over",n1,"orders of B, by h:",lb,f"[{time.time()-t0:.0f}s]",flush=True)
    lo=9; n1=eq=0
    for _ in range(25 if v==9 else 60):
        b,w=randpar((v-5,5),r) if r.random()<.5 else randpar((v,0),r); D=(v-5,5) if max(w)==1 or b[1] else (v,0); ch={p:r.randrange(0,len(p[0])*(len(p[0])+1)//2+1) for p in pats(len(w))}; rank,c1=frame(D,b,w)
        L=np.argsort(rng.random((40,v)),1); x=rhs(E,v,L,rank,w,c1,ch,K-deg); lo=min(lo,x.min()); n1+=len(x); eq+=(x<1+1e-9).sum()
    print(name,"path2: min right side",lo,"over",n1,"orders, equal to 1:",eq,f"[{time.time()-t0:.0f}s]",flush=True)
