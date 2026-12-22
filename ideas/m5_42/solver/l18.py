# l17.py v K secs : l16 with exact pricing of the h=3 polynomial (posall) before a cut is accepted
import sys,time,pickle,os,subprocess; from l14 import *; from cover3 import Cov; from cover6 import CovQ,CovB
import numpy as np
def exact(C,p,tag,nt=10):
    """exhaustive check in integers. returns (d, negatives): p + d*w >= 0 on all covering vectors with total <= C.Nt"""
    N=getattr(C,"Nt",C.N); c=(p/C.osz)[C.orb]; S=2.**60/sum(abs(x)*float(N)**len(m) for x,m in zip(c,C.mono)); z=np.rint((p/C.osz)*S).astype(object)[C.orb]; fn=f"g4/ex_{tag}.txt"
    open(fn,"w").write(f"{C.h} {C.sym} {len(C.mono)}\n"+"\n".join(f"{len(m)} "+" ".join(map(str,l))+f" {int(x)}" for m,l,x in zip(C.mono,C.ml,z))+"\n"); o=subprocess.run(["./posall",fn,str(N),str(nt),fn+".bad"],capture_output=True,text=True,check=True).stdout
    return -float(o.split("worst_ratio ")[1].split()[0])/S,np.fromfile(fn+".bad",np.uint8).reshape(-1,C.nc)
if __name__=="__main__":
    TG=float(os.environ.get("TARGET","1e-7")); v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); D=Drv(v,K,1); say=lambda *a: print(f"v={v} K={K}",*a,f"[{time.time()-t0:.0f}s]",flush=True); tag=f"{v}_{K}"
    pf=f"g4/ph_{tag}.pkl"; src=next(f for f in (pf,f"g4/pg_{tag}.pkl",f"g4/pf_{tag}.pkl",f"g4/pd_{tag}.pkl") if os.path.exists(f)); q=pickle.load(open(src,"rb")); T0=D.x0*D.M.col; D.cuts,D.info,D.act=q["cuts"],q["info"],q["act"]; x=q["x"]
    if src!=pf: g=[i for i,a in enumerate(D.info) if a[0]!="cov3"]; D.cuts=[D.cuts[i] for i in g]; D.info=[D.info[i] for i in g]      # drop the unproved cuts
    CV=[Cov(D.M,1,None,ref=T0),Cov(D.M,2,None,ref=T0)]; C3=CovQ(D.M,3,None,ref=T0,n0=8); C3.pool=q.get("pool"); P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); zl=5e-7; r=0; rng=np.random.default_rng(1); say("ready",src)
    save=lambda: pickle.dump(dict(cuts=D.cuts,info=D.info,act=D.act,x=x,pool=C3.pool),open(pf,"wb"))
    while time.time()-t0<S:
        T=np.maximum(x,0)*D.M.col; vv=[]; we=C3.w@(C3.W@T)
        for c in CV:
            viol,p,row,mn=c.cut(T,tmax=25)
            if viol>1e-6:
                d,_=exact(c.__class__ and c,p,tag+"h2",8) if c.h==2 else (max(0.,-mn)*1.01,0)
                if c.h==2: 
                    from cover5 import CovIO
                    if not hasattr(c,"w"): cc=CovIO.__new__(CovIO); w=np.zeros(c.no); from math import factorial as F
                    if not hasattr(c,"w"):
                        for j,m in enumerate(c.mono):
                            if len(m)==0: w[c.orb[j]]+=1
                            elif len(m) in (2,4):
                                k=F(len(m)); 
                                for u in set(m): k//=F(m.count(u))
                                w[c.orb[j]]+=k*(.2 if len(m)==2 else .01)
                        c.w=w
                    p=p+1.01*max(d,0)*c.w; row=p@c.W; viol=-(row@T)
                if viol>1e-6: D.addrow(row,("cov",(c.h,c.s,c.N),p))
            vv.append(f"{viol:.1e}")
        ok=False
        for k in range(12):
            viol,p,row,lim=C3.cut(T,tmax=150 if k==0 else 40,rel=.5); d,bad=exact(C3,p,tag); val=p@(C3.W@T)+1.01*max(d,0)*we; say(f"  h3 try {k}: limit {lim:.2e} sampled {-viol:.2e} exact defect {d:.1e} listed {len(bad)} -> value {val:.2e}")
            if val<-.35*lim and val<0: p=p+1.01*max(d,0)*C3.w; D.addrow(p@C3.W,("cov3",(3,C3.s,C3.Nt),p)); ok=True; break
            if len(bad): n=np.vstack([bad[:300],bad[rng.choice(len(bad),min(len(bad),500),replace=False)]]); C3.pool=np.unique(np.vstack([C3.pool,n]),axis=0)
            if time.time()-t0>S: break
        save(); say("cuts",vv,"h3 proved" if ok else "h3 none"); A=D.A(); R=P.solve(A,w=w0,gap=max(3e-8,.06*abs(zl)),tmax=240,stop_neg=-TG); x=R["x"]; zl=R["z"]; r+=1; pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act,cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(f"g4/cj_{tag}_{r}.pkl","wb")); say(f"r{r} z {R['z']:.2e} bound {R['bound']:.2e} it {R['it']} rows {len(A)}")
        if R["bound"]<-TG: say("EXCLUDED (float SDP, cover polynomials checked exhaustively)",R["bound"]); pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act,cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(f"g4/ci_{tag}.pkl","wb")); break
        y=R["dual"][0]; D.prune(y,1e-6*y.max()); D.separate(x); save()
