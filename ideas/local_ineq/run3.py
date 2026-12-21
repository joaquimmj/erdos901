import sys, time
from theta import Theta, CG
from local import Place
from blocks import pivot_family
import numpy as np
v,d=int(sys.argv[1]),int(sys.argv[2]); opts=dict(a.split("=") for a in sys.argv[3:])
t0=time.time(); Th=Theta(5,v,37,d,int(opts.get("w",0))); P=Place(Th.M,"first"); Rfull=Th.R
# base active set from a cheap run (no local family): theta row is vacuous, so use one-class blue family
fam=pivot_family(P,Th.M,pvars=opts.get("p","ab"),gvars=opts.get("g","l"),classes="one")
Th.add_family(fam); G=CG(Th); th0,T=G.run(); ract=np.where(G.ract)[0]; print("one-class theta %.5f base rows %d  %.0fs"%(th0,len(ract),time.time()-t0),flush=True)
Th.fams=[]; Th.add_family(pivot_family(P,Th.M,pvars=opts.get("p","ab"),gvars=opts.get("g","l"),classes=opts.get("c","q") if opts.get("c","q") in("q","one") else int(opts["c"])))
for r in range(5):
    Th.R=Rfull[ract]; th,T=Th.solve(solver=opts.get("s","ipm")); Rn=Rfull/np.maximum(np.abs(Rfull[:,1:]).max(1)*Th.sv,np.abs(Rfull[:,0]))[:,None]; val=Rn[:,0]+Rn[:,1:]@T; bad=np.setdiff1d(np.where(val<-1e-9)[0],ract)
    print("  round",r,"theta %.5f"%th,Th.status,"rows",len(ract),"violated",len(bad),"min %.1e"%val.min(),"%.0fs"%Th.time,flush=True)
    if not len(bad): break
    ract=np.union1d(ract,bad)
print(v,d,opts,"theta* %.5f"%th,"total %.0fs"%(time.time()-t0))
