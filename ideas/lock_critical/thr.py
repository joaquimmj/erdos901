"""Least K not excluded by wlp2 (bisection), per r.  thr.py n v mode lo hi r..."""
import sys, numpy as np
from wlp2 import W2
n,v,mode,lo,hi=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5])
for r in map(int,sys.argv[6:]):
    a,b=lo-1,hi+1
    while b-a>1:
        K=(a+b)//2; M=W2(n,v,K,r,mode); M.pairs(np.random.default_rng(1),1500); t,_=M.solve()
        if t<-1e-6: a=K
        else: b=K
    print(v,mode,"r",r,"least open K",b,flush=True)
