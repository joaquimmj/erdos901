#!/usr/bin/env python3
"""Feasibility version: rooted triple LP + exponential/polynomial cuts F(T) >= 1, column generation with the dual simplex code of rlp.py.
Usage: run_rooted.py n v K d [w] [--max] [-v] [-tSECONDS] [-Hmaxcodegree] [-hTHRESHOLD: test F >= threshold]"""
import sys, time, numpy as np
from rooted import Rooted
def run(n,v,K,d,w=0,rootmax=True,verb=False,tmax=80,th=1.,**kw):
    t0=time.time(); M=Rooted(n,v,K,d,w,rootmax=rootmax,**kw); L=M.L; L.R=L.R[M.ok]; L.tags=[L.tags[i] for i in M.ok]; best=[-9.]; st={"n":0}
    class Out(Exception): pass
    def cuts(T):
        T=np.maximum(T,0); r,g=M.mom3.cuts(T)
        if time.time()-t0>tmax: raise Out
        if r: return r,g
        f,e=M.F(T); st["n"]+=1; st["last"]=f; st["T"]=T; best[0]=max(best[0],f); M.nF+=1
        if verb: print(st["n"],"F %.5f"%f,"".join(M.src),"moment cuts",M.mom3.n,"%.0fs"%(time.time()-t0),flush=True)
        if time.time()-t0>tmax: raise Out
        if f>=th-1e-6: return [],[]
        e=e.copy(); e[0]-=th; return [e],["F%d"%st["n"]]
    try: z,l,mu=L.run(cuts=cuts,maxr=2000)
    except Out: return "undecided",best[0],st["n"],time.time()-t0,M,None
    return ("EXCLUDED (floating) margin %.1e"%z if z<-1e-8 else "open"),best[0],st["n"],time.time()-t0,M,(l if z<-1e-8 else None)
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=[x for x in sys.argv if x[:2]=="-t"]; th=([float(x[2:]) for x in sys.argv if x[:2]=="-h"]+[1.])[0]; Hm=([int(x[2:]) for x in sys.argv if x[:2]=="-H"]+[None])[0]; r=run(*a,rootmax="--max" in sys.argv,Hm=Hm,verb="-v" in sys.argv,tmax=float(o[0][2:]) if o else 80,th=th); print(*a,"H",Hm,"th",th,r[0],"best F %.4f cuts %d %.0fs"%r[1:4],flush=True)
