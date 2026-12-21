import sys, time
from theta import Theta, solve_clarabel
from local import Place
from blocks import pivot_family
import numpy as np
v,d=int(sys.argv[1]),int(sys.argv[2]); opts=dict(a.split("=") for a in sys.argv[3:])
t0=time.time(); Th=Theta(5,v,37,d,int(opts.get("w",0))); P=Place(Th.M,"first")
c=opts.get("c","q"); c=c if c in ("q","one") else int(c)
fam=pivot_family(P,Th.M,pvars=opts.get("p","ab"),gvars=opts.get("g","l"),classes=c)
t1=time.time(); Th.add_family(fam); th,T=solve_clarabel(Th,verb="v" in opts)
print(v,d,opts,"theta* %.5f"%th,Th.status,"setup %.0fs solve %.0fs"%(t1-t0,Th.time),flush=True)
