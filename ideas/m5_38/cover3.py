# cover3.py: local cover cuts with exact pricing over ALL covering count vectors with total <= Nmax = K - ceil(s*b/6)  (every edge not monochromatic outside the free set covers at most 6 of the s*b red-blue pairs, and all pairs are covered)
import numpy as np, os, subprocess, time, ctypes, sys, highspy
from itertools import permutations, combinations_with_replacement as cwr
lib=ctypes.CDLL("./libpolyev.so")
def pev(X,mono,co,nt=4):
    out=np.zeros(len(X)); lib.pev(X.ctypes.data_as(ctypes.c_void_p),ctypes.c_long(len(X)),X.shape[1],mono.ctypes.data_as(ctypes.c_void_p),co.ctypes.data_as(ctypes.c_void_p),len(mono),out.ctypes.data_as(ctypes.c_void_p),nt); return out
class Cov:
    def __init__(s,M,h,sz=None,Nmax=None,ref=None,maxdeg=4):
        s.M=M; v=M.v; s.h=h; s.s=sz=(v-h)//2 if sz is None else sz; b=v-h-sz; s.b=b; s.N=Nmax or M.K-(-(-sz*b//6)); s.sym=int(b==sz); fn=f"g4/cover_{v}_{h}_{sz}.bin"
        if not os.path.exists(fn): t=fn+f".{os.getpid()}"; subprocess.run(["./cover",M.fn+".ot",str(v),str(h),str(sz),t],check=True); os.rename(t,fn)
        d=np.fromfile(fn,np.dtype([("k","i4"),("i","i4"),("c","f8")])); H=1<<h; nc=s.nc=2*H; G=[]
        for p in permutations(range(h)):
            q=[sum(1<<p[t] for t in range(h) if m>>t&1) for m in range(H)]; G.append(q+[H+x for x in q])
            if s.sym: G.append([H+x for x in q]+q)
        s.G=G; s.mono=[()]+[c for r in range(1,maxdeg+1) for c in cwr(range(nc),r)]; s.ml=np.array([list(c)+[nc]*(4-len(c)) for c in s.mono],np.int32); ix={c:j for j,c in enumerate(s.mono)}; rep={}; orb=np.zeros(len(s.mono),int)
        for j,c in enumerate(s.mono): k=min(tuple(sorted(g[x] for x in c)) for g in G); orb[j]=rep.setdefault(k,len(rep))
        s.orb=orb; s.no=len(rep); s.osz=np.bincount(orb); r=d["k"]>>20; ok=r<=maxdeg; d=d[ok]; r=r[ok]; cl=np.stack([d["k"]>>sh&31 for sh in (15,10,5,0)],1); key=[tuple(int(x) for x in cl[j,:r[j]]) for j in range(len(d))]; j=np.array([ix[k] for k in key])
        s.W=np.zeros((s.no,M.N)); np.add.at(s.W,(orb[j],d["i"]),d["c"]); s.W/=s.osz[:,None]; s.W[orb[0],M.one]=1/M.K; s.rep={v:k for k,v in rep.items()}
        g=f"g4/cg_{h}_{s.N}_{s.sym}.bin"
        if not os.path.exists(g): t=g+f".{os.getpid()}"; subprocess.run(["./covgen",str(h),str(s.N),str(s.sym),t],check=True,stderr=subprocess.DEVNULL); os.rename(t,g)
        s.X=np.fromfile(g,np.uint8).reshape(-1,nc); s.sc=np.maximum(np.abs(s.W)@ref,1e-9) if ref is not None else None; s.act=None
    def phi(s,X):
        V=np.c_[X.astype(float),np.ones(len(X))]; F=V[:,s.ml[:,0]]*V[:,s.ml[:,1]]*V[:,s.ml[:,2]]*V[:,s.ml[:,3]]; out=np.zeros((len(X),s.no)); 
        for o in range(0): pass
        np.add.at(out.T,s.orb,F.T); return out/s.osz
    def values(s,p,nt=4): return pev(s.X,s.ml,(p/s.osz)[s.orb].astype(float).copy(),nt)      # polynomial sum_o p_o * average monomial of the orbit
    def cut(s,T,rounds=40,verbose=False,tmax=60,tol=1e-6):
        """min p.e, |p_o sc_o|<=1 (constant: 1e3), p>=0 on all configurations.  returns (violation, p, row, min over configurations of p/colscale)"""
        t0=time.time(); e=s.W@T; sc=s.sc if s.sc is not None else np.maximum(np.abs(e),1e-9); one=s.orb[0]
        if s.act is None: tot=s.X.sum(1); s.act=np.unique(np.r_[np.argsort(tot,kind="stable")[:800],np.random.default_rng(0).choice(len(s.X),min(len(s.X),800),replace=False)])
        ub=np.ones(s.no); ub[one]=1e3; hp=highspy.Highs(); hp.setOptionValue("output_flag",False); hp.setOptionValue("threads",1); hp.setOptionValue("time_limit",150.)
        inf=highspy.kHighsInf; hp.addVars(s.no,-ub,ub); 
        for j in range(s.no): hp.changeColCost(j,e[j]/sc[j])
        def add(ix):
            P=s.phi(s.X[ix])/sc; P/=np.abs(P).max(1)[:,None]; n=len(P); st=np.arange(n)*s.no; hp.addRows(n,np.zeros(n),np.full(n,inf),n*s.no,st.astype(np.int32),np.tile(np.arange(s.no,dtype=np.int32),n),P.ravel())
        add(s.act); inn=set(s.act.tolist()); cs=np.maximum.reduce([np.ones(1)]) if False else None
        if not hasattr(s,"colsc"):      # column scale, chunked
            s.colsc=np.concatenate([np.abs(s.phi(s.X[a:a+20000])/sc).max(1) for a in range(0,len(s.X),20000)]) if len(s.X)<3e5 else None
        for it in range(rounds):
            hp.run(); q=np.array(hp.getSolution().col_value); ob=hp.getInfo().objective_function_value; val=s.values(q/sc); nrm=s.colsc if s.colsc is not None else np.maximum(1,s.X.sum(1).astype(float)**2/10)**2; rv=val/nrm; bad=np.nonzero(rv<-tol)[0]
            if verbose: print(f"     it {it} rows {len(inn)} obj {ob:.4e} bad {len(bad)} worst {rv.min():.1e} [{time.time()-t0:.0f}s]",flush=True)
            if not len(bad) or ob>-1e-7 or time.time()-t0>tmax: break
            nb=bad[np.argsort(rv[bad])[:400]]; rest=np.setdiff1d(bad,nb); nb=np.r_[nb,np.random.default_rng(it).choice(rest,min(len(rest),200),replace=False)] if len(rest) else nb; nb=np.array([i for i in nb if i not in inn]); 
            if not len(nb): break
            add(nb); inn.update(nb.tolist())
        P=s.phi(s.X[np.array(sorted(inn))])@(q/sc); s.act=np.array(sorted(inn))[np.argsort(np.abs(P)/np.maximum(1,1))[:3000]]; p=q/sc
        return -ob,p,p@s.W,float(rv.min())
if __name__=="__main__":
    import pickle; from l4e import *
    v=int(sys.argv[1]); M=LP4(v,41,1); T=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0)*M.col
    for a in sys.argv[2:]:
        h,sz=[int(q) for q in a.split(",")]; t=time.time(); C=Cov(M,h,sz or None); print(f"v={v} h={h} s={C.s} Nmax {C.N} configs {len(C.X)} orbits {C.no} [{time.time()-t:.0f}s]",flush=True); r=C.cut(T,verbose=True); print("  VIOLATION",r[0],"row.T",r[2]@T,"min",r[3],f"[{time.time()-t:.0f}s]",flush=True)
        o=np.argsort(-np.abs(r[1]*(C.W@T)))[:10]; print("  ",[(C.rep[q],round(float(r[1][q]),4),round(float((C.W@T)[q]),4)) for q in o])
