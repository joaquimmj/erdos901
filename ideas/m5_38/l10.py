# l5.py v K secs [G]: level-4 LP = base rows + rigorous order rows (rig.py) + sum-of-squares rows (psd.py), cutting planes with an active set of base rows
import sys,time,pickle; from l4e import *; from rig import Ord; from psd2 import Psd2 as Psd; from loc import Loc; from integ import Integ; from path import Path
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); G=int(sys.argv[4]) if len(sys.argv)>4 else 100; t0=time.time(); M=setup(v,K); O=[Ord(M,k,G) for k in range(5)]; Q=Psd(M); L=Loc(M); I=Integ(M); H=Path(M); nA=len(M.A); pf=f"g4/pa_{v}_{K}.pkl"
    cuts=[]; info=[]                                   # extra rows (normalised) and how to rebuild them
    def add(T,order=True):
        n0=len(cuts); c,w=Q.cuts(T,per=15)
        for r,b,a in c: r=r*M.col; f=np.abs(r).max(); cuts.append(r/f); info.append(("psd",b,a,f))
        if order:
            for o in O: P=o.params(T); r=o.row(P)*M.col; f=np.abs(r).max(); cuts.append(r/f); info.append(("ord",P,None,f))
        c2,w2=L.cuts(T,per=6)
        for r,b,a in c2: r=r*M.col; f=np.abs(r).max(); cuts.insert(n0,r/f); info.insert(n0,("loc",b,a,f))
        c3,w3=I.cuts(T)
        for r,b,a in c3:
            r=r*M.col; f=np.abs(r).max()
            if f>0: cuts.insert(n0,r/f); info.insert(n0,(b[0],b,a,f))
        c4=H.cuts(T)
        for r,b,a in c4: r=r*M.col; f=np.abs(r).max(); cuts.insert(n0,r/f); info.insert(n0,("path",b,a,f))
        return f"{len(c)}+{len(c2)}+{len(c3)}+{len(c4)}",w3
    act=np.ones(nA,bool)
    if os.path.exists(pf): D=pickle.load(open(pf,"rb")); cuts,info,act=D["cuts"],D["info"],D["act"]
    else:
        f=f"g4/pe_{v}_{K}.pkl"
        for T in ([t[1] for t in pickle.load(open(f,"rb"))["tags"] if t[0]=="chain"][-3:] if os.path.exists(f) else []): add(T)
    stop=lambda po,do,rp,rd: po<-2e-6 and rp<1e-11
    r=0; print(f"v={v} K={K} ready, {nA} base rows, {len(cuts)} cuts [{time.time()-t0:.0f}s]",flush=True)
    while True:
        ia=np.nonzero(act)[0]; A=np.vstack([M.A[ia]]+([np.array(cuts)] if cuts else [])); t=time.time(); z,x,y,it=ipm.solve(A,M.E,M.rhs,ns=M.ns,tol=1e-7,maxit=45,stop=stop); po=y@(A@M.ns[0]); T=np.maximum(x,0)*M.col; r+=1; dt=time.time()-t
        if po<-1e-7: print(f"v={v} K={K} EXCLUDED (float) dual {po:.2e} z={z:.2e} rounds={r} rows={len(A)} [{time.time()-t0:.0f}s]",flush=True); pickle.dump(dict(v=v,K=K,G=G,ia=ia,y=y,info=info,cuts=cuts),open(f"g4/ca_{v}_{K}.pkl","wb")); break
        sl=A@x-z; k=len(ia); full=M.A@x; keep=np.zeros(nA,bool); keep[ia[(y[:k]>1e-7)]]=True
        keep[-M.N:]=True                                # T>=0 always kept
        bad=np.nonzero(full<min(z,0)-1e-9)[0]; keep[bad]=True; act=keep
        yc=y[k:]; n0=len(cuts); good=[i for i in range(n0) if yc[i]>1e-9 or i>=n0-400]; cuts=[cuts[i] for i in good]; info=[info[i] for i in good]
        n,w=add(T); last=T; no=5; M.env["NT"]="4"; M.env["NF"]=os.environ.get("NF","2233"); M.seed=int(time.time()*10)%10**8; R,tg=seprows(M,x,int(os.environ.get("NS","1500")),80)
        for q,t in zip(R,tg): cuts.insert(len(cuts)-no,q); info.insert(len(info)-no,("sep",t,None,None))
        n=f"{n}/{len(R)}"; vals=np.array([c@x for c in cuts[-5:]])
        print(f"  v={v} K={K} r{r}: z in [{z:.2e},{po:.2e}] it={it} base {k} (violated {len(bad)}) cuts {len(cuts)}, +{n} sq/int, {w} order {np.round(vals,6)} [{time.time()-t0:.0f}s, ipm {dt:.0f}s]",flush=True)
        pickle.dump(dict(cuts=cuts,info=info,act=act,T=T),open(pf,"wb"))
        if n=='0+0+0+0/0' and vals.min()>-1e-9: print(f"v={v} K={K} NOT excluded"); break
        if time.time()-t0+1.4*dt+5>S: break
