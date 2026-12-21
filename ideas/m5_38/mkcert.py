# mkcert.py v K [G]: LP with base rows + rigorous order rows; sparse dual certificate written to certs/m5_v_K.json (format: SPEC.md section 5)
import sys,time,json,pickle; from l4e import *; from rig import Ord
def sparsify(R,y,b,batch=250):
    """y>=0 with R^T y = g fixed: kill entries along null vectors, never increasing b.y ; R rows scaled. returns y with at most rank(R)+few nonzeros"""
    y=y.copy(); act=list(np.nonzero(y>0)[0]); act.sort(key=lambda i:-y[i]); d=R.shape[1]; pend=act; cur=[]
    while pend:
        n=batch if len(cur) else 1200; take=pend[:n]; pend=pend[n:]; cur=np.array(list(cur)+take); X=R[cur]                       # |cur| x d
        
        if len(X)>d:
            import scipy.linalg as sl; q,rr=sl.qr(X,check_finite=False); dg=np.abs(np.diag(rr)); r=d if dg.min()>1e-10*dg.max() else -1
        else: r=-1
        if r<0: q,s,_=np.linalg.svd(X,full_matrices=True); r=int((s>1e-11*s[0]).sum())
        N=q[:,r:].copy(); yc=y[cur].copy(); bc=b[cur]
        while N.shape[1]:
            v=N[:,0].copy(); 
            if bc@v>0 or (bc@v==0 and v.min()>=0): v=-v
            if v.min()>=0: v=-v                       # unbounded direction cannot occur when sum y is fixed
            neg=v<0; t=np.where(neg,-yc/np.where(neg,v,-1),np.inf); i=int(t.argmin()); yc=np.maximum(yc+t[i]*v,0); yc[i]=0
            p=N[i].copy(); j=int(np.abs(p).argmax()); piv=N[:,j].copy(); N-=np.outer(piv/piv[i],p); N=np.delete(N,j,1); N[i]=0
        y[cur]=yc; cur=cur[yc>0]
    return y
if __name__=="__main__":
    v,K=int(sys.argv[1]),int(sys.argv[2]); G=int(sys.argv[3]) if len(sys.argv)>3 else 200; t0=time.time(); M=setup(v,K); O=[Ord(M,k,G) for k in range(5)]; nb=len(M.R); keep=np.abs(M.R).max(1)>0; rows=[]; par=[]; seen=0
    raw=np.fromfile(M.fn+".bin").reshape(-1,M.N)*M.col; scale=np.abs(raw).max(1)
    def add(T):
        for o in O: P=o.params(T); r=o.row(P)*M.col; c=np.abs(r).max(); rows.append(r/c); par.append((P,c))
    Ts=[]
    for f in (f"g4/certe_{v}_{K}.pkl",f"g4/pe_{v}_{K}.pkl"):
        if os.path.exists(f) and not Ts: Ts=[t[1] for t in pickle.load(open(f,"rb"))["tags"] if t[0]=="chain"][-3:]
    for T in Ts: add(T)
    stop=lambda po,do,rp,rd: po<-2e-6 and rp<1e-11
    for it in range(12):
        A=np.vstack([M.A]+([np.array(rows)] if rows else [])); z,x,y,n=ipm.solve(A,M.E,M.rhs,ns=M.ns,tol=1e-7,maxit=50,stop=stop); po=y@(A@M.ns[0]); T=np.maximum(x,0)*M.col
        print(f"v={v} K={K} G={G} it={it} z in [{z:.2e},{po:.2e}] rows={len(A)} [{time.time()-t0:.0f}s]",flush=True)
        if po<-1e-7: break
        n0=len(rows); add(T); val=[(r@x) for r in rows[n0:]]
        if min(val)>-1e-9: print(f"v={v} K={K} NOT excluded with rigorous rows G={G}"); sys.exit(1)
    else: print(f"v={v} K={K} undecided"); sys.exit(1)
    # equalities eliminated through the null space; T>=0 rows are part of A
    Q=M.ns[1]; X=np.c_[A@Q,np.ones(len(A))]; b=A@M.ns[0]; y=sparsify(X,y,b); ix=np.nonzero(y)[0]; print(f"  sparse: {len(ix)} rows, objective {y@b:.3e}, null residual {np.abs(X[:,:-1].T@y).max():.1e} [{time.time()-t0:.0f}s]",flush=True)
    c=A.T@y; mu=np.linalg.lstsq(M.E.T,-c,rcond=None)[0]; mu+=np.linalg.lstsq(M.E.T,-c-M.E.T@mu,rcond=None)[0]; mu=mu[:-1]; res=c+M.E[:-1].T@mu; oth=np.delete(res,M.one)
    print(f"  c[ONE] {res[M.one]:.3e}, sum of positive parts elsewhere {np.maximum(oth,0).sum():.1e}")
    # write: undo scalings
    tagk=[t for t,k in zip(M.tags,keep) if k]; sck=scale[keep]; nbk=len(tagk); base=[[tagk[i],repr(float(y[i]/sck[i]))] for i in ix if i<nbk]; od=[]
    for i in ix:
        if i>=nbk+M.N:
            P,cc=par[i-nbk-M.N]; J=range(5) if P["k"] else range(1); kd=[]
            for j in J:
                if j<4: s=np.asarray(P["kind"][j]); a=O[0].a; kd.append(["".join(map(str,s[a==q])) for q in range(G)])
            od.append(dict(k=P["k"],G=G,y=repr(float(y[i]/cc)),useV=[int(q) for q in P["useV"]],LX=[repr(float(q)) for q in P["LX"]],LY=[repr(float(q)) for q in P["LY"]],L1=[[repr(float(q)) for q in l] for l in P["L1"]],L2=[[repr(float(q)) for q in l] for l in P["L2"]],kind=kd))
    m3,i3=M.ot[3]; m4,i4=M.ot[4]; t3={tuple(int(q) for q in m[:8]):i for m,i in zip(m3,i3)}; EE={}
    for m,i in zip(m4,i4): EE.setdefault(tuple(int(q) for q in m[:8]+m[8:]),np.zeros(M.N))[i]+=1
    rowsE={}
    for q,e in EE.items(): e=e.copy(); e[t3[q]]-=K; e*=M.col; f=np.abs(e).max(); rowsE.setdefault(tuple(np.round(e/f,10)),(q,f))
    eq=[[list(q[1:8]),repr(float(m/f))] for (q,f),m in zip(rowsE.values(),mu) if m]
    os.makedirs("certs",exist_ok=True); json.dump(dict(v=v,K=K,dmin=M.dmin,base=base,eq=eq,order=od),open(f"certs/m5_{v}_{K}.json","w"),separators=(",",":")); print(f"  written certs/m5_{v}_{K}.json: {len(base)} base rows, {len(od)} order rows, {len(eq)} equalities, {os.path.getsize(f'certs/m5_{v}_{K}.json')//1024} kB [{time.time()-t0:.0f}s]")
