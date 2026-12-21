# kd.py v K secs [sep]: LP = all base rows + persistent pool g4/pk_v_K.pkl; each round adds order rows (Trip k=0, ChainE k=1..4 with free base level) and optionally separated base rows.
# The IPM runs on a working subset of the rows (a subset can only make exclusion harder); the subset grows by violated rows.
import sys,time,pickle; from l4s import *; from rige import RigE; from trip import Trip; from psd import Psd
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); sepr="sep" in sys.argv; t0=time.time(); M=setup(v,K); pf=f"g4/pk_{v}_{K}.pkl"; SQ=Psd(M); O=[Trip(M,60)]+[RigE(M,k,160) for k in (1,2,3,4)]
    def orows(T): a=[c.row(T) for c in O]; return [x for x,_ in a],np.array([r*M.col*(1 if i==0 else 1/K) for i,(_,r) in enumerate(a)])   # order row at x = value-1
    if os.path.exists(pf): P=pickle.load(open(pf,"rb"))
    else:
        old=pickle.load(open(f"g4/pe_{v}_{K}.pkl","rb")) if os.path.exists(f"g4/pe_{v}_{K}.pkl") else dict(rows=[],tags=[]); P=dict(R=np.vstack(old["rows"]) if old["rows"] else np.zeros((0,M.N)),tags=list(old["tags"]),act=None); P["R"]=np.zeros((0,M.N)); Ts=[t[1] for t in P["tags"] if t[0]=="chain"][-4:]; P["tags"]=[]
        for T in Ts: _,R=orows(T); P["R"]=np.vstack([P["R"],R]); P["tags"]+=[(f"o{k}",T) for k in range(5)]
    if "rig" not in P:     # pools written with the midpoint rows: keep the separated base rows, recompute the order rows with upper-bound discretisation
        o=np.array([not isinstance(t,str) for t in P["tags"]],bool); Ts=[t[1] for t in P["tags"] if t[0]=="o1"][-7:]; P["R"]=P["R"][~o]; P["tags"]=[t for t in P["tags"] if isinstance(t,str)]; P["rig"]=1
        for T in Ts: _,R=orows(T); P["R"]=np.vstack([P["R"],R]); P["tags"]+=[(f"o{k}",T) for k in range(5)]
    MARG=float(os.environ.get('MARG','0.02')); nb=len(M.A); act=P["act"]; M.seed=P.get("seed",0); print(f"v={v} ready pool={len(P['tags'])} [{time.time()-t0:.0f}s]",flush=True); stop=lambda po,do,rp,rd: (abs(po-do)<4e-4 and rp<1e-6 and rd<1e-6); r=0; tl=8
    while time.time()-t0+tl<S:
        A=np.vstack([M.A,P["R"]]); ix=np.arange(len(A)) if act is None else np.union1d(act,np.arange(nb-M.N,len(A))); t=time.time()
        e=np.r_[np.zeros(nb),[1. if not isinstance(t,str) and t[0][0]=='o' else 0. for t in P['tags']]]; z,x,y,it=ipm.solve(A[ix],M.E,M.rhs,ns=M.ns,tol=1e-5,maxit=60,stop=stop,e=e[ix] if e.any() else None,verbose='verb' in sys.argv); po=y@(A[ix]@M.ns[0]); r+=1; ti=time.time()-t; sl=A@x; viol=np.nonzero(sl[:nb]<-1e-8)[0]; 
        res=np.abs((A[ix]@M.ns[1]).T@y).max()
        if e.any() and po<-1e-4 and res<1e-5:
            print(f"v={v} K={K} EXCLUDED (float) dual {po:.2e} z={z:.2e} residual {res:.1e} rows={len(ix)} pool={len(P['tags'])} [{time.time()-t0:.0f}s]",flush=True); pickle.dump(dict(v=v,K=K,ix=ix,y=y,tags=P["tags"],R=P["R"],base=nb),open(f"g4/certk_{v}_{K}.pkl","wb"))
            if po<-MARG: open(f"g4/done_{v}_{K}","w").close(); break
        if e.any() and abs(po-z)>1e-2:   # no finite optimum: the rows without the order rows may already be infeasible -> plain max-min-slack problem on all rows
            z,x,y,it=ipm.solve(A[ix],M.E,M.rhs,ns=M.ns,tol=3e-7,maxit=60,stop=lambda po,do,rp,rd: po<-1e-6 and rp<1e-10); po=y@(A[ix]@M.ns[0]); res=np.abs((A[ix]@M.ns[1]).T@y).max(); sl=A@x; viol=np.nonzero(sl[:nb]<-1e-8)[0]; print(f"  v={v} K={K} plain problem: z in [{z:.2e},{po:.2e}] residual {res:.1e} order multipliers {(y*e[ix]).sum():.1e}",flush=True)
            if po<-2e-7 and res<1e-9: print(f"v={v} K={K} EXCLUDED (float, plain) dual {po:.2e} [{time.time()-t0:.0f}s]",flush=True); pickle.dump(dict(v=v,K=K,ix=ix,y=y,tags=P["tags"],R=P["R"],base=nb,plain=1),open(f"g4/certk_{v}_{K}.pkl","wb")); open(f"g4/done_{v}_{K}","w").close(); break
        act=np.union1d(ix[np.argsort(sl[ix])[:2500]],np.r_[ix[y>1e-7],viol]); act=act[act<nb]
        T=np.maximum(x,0)*M.col; val,R=orows(T); new=[R]; tg=[(f"o{k}",T) for k in range(5)]; ns=0
        if sepr:
            for nf,n in (("2",int(os.environ.get("NS","3000"))),("3",12000)): M.env.update(NF=nf,SCR="1e-2",NT="2"); Rs,ts=seprows(M,x,n,300); new.append(Rs); tg+=ts; ns+=len(ts)
        Rq,tq,lo=SQ.sep(x,per=int(os.environ.get('PER','4'))); new.append(Rq); tg+=tq
        P["R"]=np.vstack([P["R"]]+new); P["tags"]+=tg; P["act"]=act; P["seed"]=M.seed
        print(f"  v={v} r{r}: z in [{z:.5f},{po:.5f}] it={it} rows={len(ix)} viol={len(viol)} order {np.round(val,4)} sep {ns} sq {len(tq)} eig {lo[0][0]:.2f} [{time.time()-t0:.0f}s, ipm {ti:.0f}s]",flush=True)
        pickle.dump(P,open(pf,"wb")); tl=1.2*(time.time()-t)+1
        if min(val)>1+z-1e-4 and len(viol)==0 and ns==0: print(f"v={v} K={K} NOT excluded by these rows"); break
