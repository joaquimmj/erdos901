import sys,time,numpy as np
from rlp2 import RLP2
from ipm import Margin
a=sys.argv[1:]; n,v,K,dx,dy,c,lo,hi,w=map(int,a[:9]); t=time.time(); M=RLP2(n,v,K,dx,dy,c,hi,w=w,d0=lo,parts=2); P=Margin(np.array([e for _,e in M.eq]),np.full(M.N,float(K*K)))
try: P.add(M.R)
except AssertionError as e: print(*a,"EXCLUDED",e); sys.exit()
tp,td,y,l=P.solve(stop=1e-7,maxit=40); print(*a,"t* [%.1e,%.1e]"%(tp,td),"EXCLUDED" if td<0 else "open","it",P.it,"rows",len(M.R),"dropped",len(M.R)-len(P.A),"%.0fs"%(time.time()-t),flush=True)
