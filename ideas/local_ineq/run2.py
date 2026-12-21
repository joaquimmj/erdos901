import sys, time
from theta import Theta, solve_cg
from local import Place
from blocks import pivot_family
import numpy as np
v,d=int(sys.argv[1]),int(sys.argv[2]); opts=dict(a.split("=") for a in sys.argv[3:])
t0=time.time(); Th=Theta(5,v,37,d,int(opts.get("w",0))); P=Place(Th.M,"first")
fam=pivot_family(P,Th.M,pvars=opts.get("p","ab"),gvars=opts.get("g","l"),classes=opts.get("c","q") if opts.get("c","q") in("q","one") else int(opts["c"]),mu0=opts.get("mu0","1")=="1")
t1=time.time(); Th.add_family(fam); from theta import CG; G=CG(Th,verb="v" in opts); th,T=G.run(); it=0; Th.status=G.status; Th.time=G.time; print("slack max",G.slackmax)
print(v,d,opts,"theta* %.5f"%th,Th.status,"it",it,"setup %.0fs solve %.0fs"%(t1-t0,Th.time),flush=True)
