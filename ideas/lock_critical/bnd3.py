"""smallest K not excluded by lp3 (+pairs) with / without lock rows. bnd3.py n v w K0"""
import sys,os,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../triples_lp"))
from lp3 import LP
from lock3 import lockrows
n,v,w,K0=map(int,sys.argv[1:5]); M=LP(n,v,w,True); R0=M.R.copy(); t0=list(M.tags)
for lock in (0,1):
    M.R=R0; M.tags=list(t0)
    if lock: R,tg=lockrows(M); M.R=np.vstack([R0,R]); M.tags+=tg
    K=K0
    while M.dual(K)[0]<-1e-8: K+=1
    z,mult,y=M.dual(K-1); print(v,"lock" if lock else "base","least open K",K,"margin(K-1) %.2e"%z,{k:round(x,6) for k,x in mult.items() if k[0]=="L" and k[1] in "ABRO"},flush=True)
