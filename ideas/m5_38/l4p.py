# l4p.py v K secs [ns] : like l4s.py, but the extra rows persist in g4/pool_v_K.pkl between runs
import sys,time,pickle; from l4s import *
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); ns=int(sys.argv[4]) if len(sys.argv)>4 else 1000; t0=time.time(); M=setup(v,K); m3=M3(M); C=chain2.Chain(m3,K); pf=f"g4/pool_{v}_{K}.pkl"
    P=pickle.load(open(pf,"rb")) if os.path.exists(pf) else dict(rows=[],tags=[],seed=0); M.seed=P["seed"]; stop=lambda po,do,rp,rd: po<-1e-6 and rp<1e-10; r=0; hist=[]
    while True:
        A=np.vstack([M.A]+P["rows"]) if P["rows"] else M.A; t=time.time(); z,x,y,it=ipm.solve(A,M.E,M.rhs,ns=M.ns,tol=3e-7,maxit=45,stop=stop); T=np.maximum(x,0)*M.col; po=y@(A@M.ns[0]); r+=1; dt=time.time()-t
        if po<-2e-7:
            print(f"v={v} K={K} EXCLUDED (float) dual {po:.2e} z={z:.2e} rounds={r} [{time.time()-t0:.0f}s]",flush=True); pickle.dump(dict(v=v,K=K,tags=P["tags"],y=y,base=len(M.A)),open(f"g4/cert_{v}_{K}.pkl","wb")); break
        val,cr=crow(M,C,T); R,tg=seprows(M,x,ns,250); P["rows"].append(np.vstack([R,cr[None]])); P["tags"]+=[*tg,("chain",T)]; P["seed"]=M.seed; pickle.dump(P,open(pf,"wb"))
        print(f"  v={v} K={K} r{r}: z in [{z:.2e},{po:.2e}] it={it} chain {val:.4f} new {len(R)} N0..4={[round(T[m3.Nv(i)]/2) if i>=m3.i0 else 0 for i in range(5)]} [{time.time()-t0:.0f}s, ipm {dt:.0f}s]",flush=True)
        if time.time()-t0+1.3*(dt+10)>S: break
