import sys, time
from theta import Theta
from local import Place
from blocks import pivot_family
from base_rows import active, solve_rows
import numpy as np
v,d=int(sys.argv[1]),int(sys.argv[2]); opts=dict(a.split("=") for a in sys.argv[3:])
t0=time.time(); Th=Theta(5,v,37,d,int(opts.get("w",0))); roots=opts.get("r","first").split(","); Ps={r:Place(Th.M,r) for r in roots}
Th.actkey="5_%d_37_%d_w%s"%(v,d,opts.get("w","0")); ract=active(Th,Ps[roots[0]] if "first" not in Ps else Ps["first"],Th.actkey); t1=time.time()
c=opts.get("c","q"); c=c if not c.isdigit() else int(c)
for r in roots: Th.add_family(pivot_family(Ps[r],Th.M,pvars=opts.get("p","ab"),gvars=opts.get("g","l"),classes=c),r)
t2=time.time(); th,T,tt=solve_rows(Th,ract,verb="v" in opts)
print(v,d,opts,"theta* %.5f"%th,Th.status,"rows",len(Th.ract),"base %.0fs fam %.0fs solve %.0fs"%(t1-t0,t2-t1,tt),flush=True)
