import sys; sys.path.insert(0,"../refute41")
from common import *; import time
for v,K in ((9,10),(10,10),(11,10),(12,10)):
    t=time.time(); M=model(v,K); print(v,K,"types",{r:len(M.ot[r][1]) for r in M.ot},"orbits",M.N,"dmin",M.dmin,time.time()-t)
    T=tvec(M,rnd(v,K,v)); print("  T ok, nonzero",(T>0).sum())
