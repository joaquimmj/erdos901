# l4e.py v K secs : level-4 LP + chain rows + chain rows with one edge placed (k=1..4), re-linearised at each LP optimum; rows persist in g4/pe_v_K.pkl
import sys,time,pickle; from l4s import *; from chaine import ChainE
def erow(M,C,T): x,r=C.row(T); r=r*M.col; return x,r/np.abs(r).max()
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); M=setup(v,K); m3=M3(M); C=chain2.Chain(m3,K); CE=[ChainE(M,k) for k in (1,2,3,4)]; pf=f"g4/pe_{v}_{K}.pkl"
    def rows(T):
        a=[crow(M,C,T)]+[erow(M,c,T) for c in CE]; return [x for x,_ in a],np.array([r for _,r in a]),[("chain",T)]+[(f"e{c.k}",T) for c in CE]
    if os.path.exists(pf): P=pickle.load(open(pf,"rb"))
    else:
        P=dict(rows=[],tags=[]); old=f"g4/pool_{v}_{K}.pkl"
        for T in ([t[1] for t in pickle.load(open(old,"rb"))["tags"] if isinstance(t,tuple)][-3:] if os.path.exists(old) else []): _,R,tg=rows(T); P["rows"].append(R); P["tags"]+=tg
    print(f"v={v} ready [{time.time()-t0:.0f}s]",flush=True); stop=lambda po,do,rp,rd: po<-1e-6 and rp<1e-10; r=0
    while True:
        A=np.vstack([M.A]+P["rows"]) if P["rows"] else M.A; t=time.time(); z,x,y,it=ipm.solve(A,M.E,M.rhs,ns=M.ns,tol=3e-7,maxit=45,stop=stop); T=np.maximum(x,0)*M.col; po=y@(A@M.ns[0]); r+=1; dt=time.time()-t
        if po<-2e-7: print(f"v={v} K={K} EXCLUDED (float) dual {po:.2e} z={z:.2e} rounds={r} [{time.time()-t0:.0f}s]",flush=True); pickle.dump(dict(v=v,K=K,tags=P["tags"],rows=P["rows"],y=y,base=len(M.A)),open(f"g4/certe_{v}_{K}.pkl","wb")); break
        val,R,tg=rows(T); P["rows"].append(R); P["tags"]+=tg; pickle.dump(P,open(pf,"wb"))
        print(f"  v={v} K={K} r{r}: z in [{z:.2e},{po:.2e}] it={it} order values {np.round(val,4)} N0..4={[round(T[m3.Nv(i)]/2) if i>=m3.i0 else 0 for i in range(5)]} [{time.time()-t0:.0f}s, ipm {dt:.0f}s]",flush=True)
        if min(val)>1-1e-5: print(f"v={v} K={K} NOT excluded by these rows"); break
        if time.time()-t0+1.4*dt+3>S: break
