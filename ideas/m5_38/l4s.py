# l4s.py v K secs [nochain] : level-4 LP + chain rows + randomly separated rows, repeated until a dual certificate appears; saves the certificate rows
import sys,time,pickle; from l4c import *
def seprows(M,x,ns,keep):
    (np.maximum(x,0)*M.col).tofile(M.tmp+".T"); M.seed+=1
    subprocess.run(["./gen4","sep","5",str(M.v),str(M.K),"1",str(M.dmin),M.tmp,M.tmp+".T",str(ns),str(M.seed),str(keep)],check=True,capture_output=True,env=M.env)
    R=np.fromfile(M.tmp+".bin").reshape(-1,M.N)*M.col; tg=open(M.tmp+".tag").read().split("\n")[:-1]
    if len(R): R=R/np.abs(R).max(1)[:,None]
    return R,tg
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); ch="nochain" not in sys.argv; t0=time.time(); M=setup(v,K); m3=M3(M); C=chain2.Chain(m3,K); keep=[t for t in M.tags]; A=M.A; nb=len(A); xt=[]; r=0
    stop=lambda po,do,rp,rd: po<-3e-7 and rp<1e-10
    while time.time()-t0<S:
        z,x,y,it=ipm.solve(A,M.E,M.rhs,ns=M.ns,tol=1e-6,maxit=40,stop=stop); T=np.maximum(x,0)*M.col; po=y@(A@M.ns[0]); r+=1
        if po<-3e-7: print(f"v={v} K={K} EXCLUDED (float) dual {po:.2e} rounds={r} extra rows={len(xt)} [{time.time()-t0:.0f}s]",flush=True); pickle.dump((v,K,[t for t in xt],y),open(f"g4/cert_{v}_{K}{'' if ch else '_nochain'}.pkl","wb")); break
        R,tg=seprows(M,x,1500,300); new=[R]; xt+=tg; val=0
        if ch: val,cr=crow(M,C,T); new.append(cr[None]); xt.append(("chain",T))
        A=np.vstack([A]+new)
        print(f"  v={v} K={K} r{r}: z={z:.2e} dual {po:.2e} it={it} chain {val:.4f} new {len(R)} N0..4={[round(T[m3.Nv(i)]/2) if i>=m3.i0 else 0 for i in range(5)]} [{time.time()-t0:.0f}s]",flush=True)
        # keep the matrix bounded: drop separated rows with zero multiplier and large slack every few rounds
    else: print(f"v={v} K={K} undecided after {r} rounds z={z:.2e} rows={len(A)}")
