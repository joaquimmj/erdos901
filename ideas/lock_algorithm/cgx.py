#!/usr/bin/env python3
"""cg.py with EXHAUSTIVE pricing: greedy families use all states (total <= K); hard windows of size 2 are priced by price.cpp over all
failing states of total <= K.  When it stops, the dual solution is a valid (floating point) certificate that theta_g <= value.
Usage: cgx.py v K [s,k,...]+...  (s <= 2 for exhaustive pricing)"""
import sys, time, subprocess, os, itertools, numpy as np
from cg import CG, Window, LP
H=os.path.dirname(os.path.abspath(__file__))
def all_points(w,tot):
    X=[]
    for c in itertools.product(range(tot+1),repeat=w.m):
        if sum(c)<=tot: X.append(c)
    return np.array(X)
class CGX(CG):
    def price(s,tol=1e-7):
        y=np.array(s.h.getSolution().row_dual); new=0; worst=0
        for f,(w,X,P,vl,r0,act,ob) in enumerate(s.F):
            if ob or w.s<2: continue
            sc=1/np.maximum(1.,np.array([4.**len(mo)/4 for mo in w.mon])); coef=-(sc*y[r0:r0+len(w.mon)]); terms={}
            for r,o in enumerate(w.orb):
                for mo in o: terms[mo]=terms.get(mo,0)+coef[r]/len(o)
            txt="%d %d %d %d\n"%(w.s,w.m,s.K,len(terms))+"".join("%d %d\n"%x for x in w.st)+"".join("%.17g %d %s\n"%(c,len(mo)," ".join(map(str,mo))) for mo,c in terms.items())
            out=subprocess.run([H+"/price"],input=txt,capture_output=True,text=True).stdout.split("\n"); pts=[list(map(float,l.split())) for l in out[1:] if l]
            worst=min(worst,pts[0][0]); bad=np.array([p[1:] for p in pts if p[0]<-tol],int)
            if len(bad):
                bad=np.unique(np.array([sorted_rep(w,b) for b in bad]),axis=0); key={tuple(r) for r in X}; bad=np.array([b for b in bad if tuple(b) not in key])
                if len(bad):
                    F=s.F[f]; F[1]=np.vstack([X,bad]); Pn=w.feat(bad)*sc; F[2]=np.vstack([P,Pn]); F[3]=np.r_[vl,np.zeros(len(bad))]; F[5]=np.r_[act,np.zeros(len(bad),bool)]; s.cols(f,np.arange(len(X),len(X)+len(bad))); new+=len(bad)
        return new,worst
def sorted_rep(w,b): return np.array(b)
def add_greedy_full(M):
    M.objective(); L=M.L
    for k in range(L.n-1,L.v-L.n+1):
        w=Window(L,1,k,keep=[(0,1),(1,1)]); X=all_points(w,M.K); M.family(w,X,(X[:,w.idx[0,1]]>0)&(X[:,w.idx[1,1]]>0))
if __name__=="__main__":
    v=int(sys.argv[1]); K=int(sys.argv[2]); L=LP(5,v,0,True)
    for a in sys.argv[3:]:
        if a[0]=="-" and a!="-": continue
        t0=time.time(); M=CGX(L,K); add_greedy_full(M)
        if a!="-":
            for b in a.split("+"):
                s_,k,tot=map(int,b.split(",")); w=Window(L,s_,k); X=w.points(tot,(8,16)); X=X[w.fails(X)]; M.family(w,X)
        for r in range(30):
            th,p=M.solve("-v" in sys.argv,tl=40)
            if isinstance(th,str): break
            new,worst=M.price()
            if "-v" in sys.argv: print("  pricing round",r,"theta %.5f"%th,"new",new,"worst %.2e"%worst,"%.0fs"%(time.time()-t0),flush=True)
            if not new: break
        print("v",v,"K",K,"windows",a,"theta_g",th if isinstance(th,str) else "%.5f"%th,"pen %.1e"%p,"priced-exact" if not new else "NOT converged","%.0fs"%(time.time()-t0),flush=True)
