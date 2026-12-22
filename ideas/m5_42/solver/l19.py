# l19.py v K secs start.pkl out.pkl : re-solve with cover polynomials that are nonnegative on EVERY admissible configuration (repaired by w), no order rows (exp/ln), until bound < -TARGET
# env: TARGET (1e-5), COV "h,s h,s" (default "1,0 2,0"), H3=1 to add three free vertices (posall), NT threads.  The best dual so far is always kept in out.pkl
import sys,time,pickle,os; from l18 import *; from math import factorial as F
def weight(c):
    w=np.zeros(c.no)                         # (1+t^2/10)^2 = 1 + t^2/5 + t^4/100 in the orbit basis
    for j,m in enumerate(c.mono):
        if len(m) in (0,2,4):
            k=F(len(m))
            for u in set(m): k//=F(m.count(u))
            w[c.orb[j]]+=k*{0:1.,2:.2,4:.01}[len(m)]
    return w
def staged(C,p,tag,nt,lim,we,val):
    """exact() on growing totals: stops at the first total where the repair costs more than 40% of the limit.  returns (defect, bad, total reached)"""
    full=C.Nt
    try:
        for n in [q for q in (14,17,20,23) if q<full]+[full]:
            if n>17 and val>-.35*lim: return d,bad,n      # not yet a cut: do not pay for the full enumeration
            C.Nt=n; d,bad=exact(C,p,tag,nt)
            if n==full or 1.01*max(d,0)*we>.4*lim: return d,bad,n
    finally: C.Nt=full
def proved(c,T,say,tries=8):
    """cut whose polynomial is >=0 on all of c.X: float minimum of p/w over the full list, then p += 1.02*defect*w"""
    lim=None
    for k in range(tries):
        ob,p,row,_=c.cut(T,tmax=60); lim=ob if lim is None else min(lim,ob)
        if ob<1e-6: return None
        d=max(0.,-float((c.values(p,NT)/c.wX).min())); val=ob-1.02*d*c.we
        if k or val<.5*ob: say(f"  h{c.h} s{c.s} try {k}: limit {ob:.2e} defect {d:.1e} -> {val:.2e}")
        if val>.5*ob:
            p=p+(1.02*d+1e-12)*c.w; assert c.values(p,NT).min()>=0; return p,p@c.W
    return None
if __name__=="__main__":
    H3T=int(os.environ.get("H3T","6")); TG=float(os.environ.get("TARGET","1e-5")); NT=int(os.environ.get("NT","4")); v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); D=Drv(v,K,1); D.O=[]; tag=f"{v}_{K}"
    say=lambda *a: print(f"v={v} K={K}",*a,f"[{time.time()-t0:.0f}s]",flush=True); q=pickle.load(open(sys.argv[4],"rb")); D.act=q["act"] if len(q["act"])==len(D.act) else D.act; T0=D.x0*D.M.col
    h3=os.environ.get("H3")=="1"; same=q.get("K",K)==K; g=[i for i,a in enumerate(q["info"]) if same and a[0]!="ord" and (q.get("proved") or not a[0].startswith("cov"))]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]
    x=(q["x"] if "x" in q else D.ns[0]+D.ns[1]@q["wv"]) if same else D.x0; CV=[]
    for a in os.environ.get("COV","1,0 2,0").split():
        h,s=map(int,a.split(",")); c=Cov(D.M,h,s or None,ref=T0); c.w=weight(c); t=c.X.sum(1).astype(float); c.wX=(1+t*t/10)**2; CV.append(c)
    if h3: C3=CovQ(D.M,3,None,ref=T0,n0=8); C3.pool=np.load(f"g4/pool3_{tag}.npy") if os.path.exists(f"g4/pool3_{tag}.npy") else q.get("pool"); rng=np.random.default_rng(1)
    P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); zl=5e-7; r=0; best=0.; hist=[]; say("ready",sys.argv[4],[(c.h,c.s,c.N,len(c.X)) for c in CV],"without order rows and old covers",len(D.cuts))
    while time.time()-t0<S:
        T=np.maximum(x,0)*D.M.col; vv=[]
        for c in CV:
            c.we=c.w@(c.W@T); o=proved(c,T,say)
            if o: D.addrow(o[1],("cov",(c.h,c.s,c.N),o[0])); vv.append(f"{-(o[1]@T):.1e}")
            else: vv.append("-")
        if h3 and (r%2==1 or q.get("proved")):
            we=C3.w@(C3.W@T)
            for k in range(H3T):
                viol,p,row,lim=C3.cut(T,tmax=150 if k==0 else 40,rel=.5); d,bad,nn=staged(C3,p,tag,NT,lim,we,p@(C3.W@T)); val=p@(C3.W@T)+1.01*max(d,0)*we; say(f"  h3 try {k}: limit {lim:.2e} total {nn} defect {d:.1e} -> value {val:.2e}")
                if nn==C3.Nt and val<0 and (val<-.35*lim or k==H3T-1): p=p+1.01*max(d,0)*C3.w; D.addrow(p@C3.W,("cov3",(3,C3.s,C3.Nt),p)); vv.append("h3"); break
                if len(bad): n=np.vstack([bad[:300],bad[rng.choice(len(bad),min(len(bad),500),replace=False)]]); C3.pool=n if C3.pool is None else np.unique(np.vstack([C3.pool,n]),axis=0); np.save(f'g4/pool3_{tag}.npy',C3.pool)
        A=D.A(); R=P.solve(A,w=w0,gap=max(2e-8,.03*abs(zl)),tmax=300,stop_neg=-TG); x=R["x"]; zl=R["z"]; r+=1; say(f"r{r} covers {vv} z {R['z']:.2e} bound {R['bound']:.2e} it {R['it']} rows {len(A)}")
        if R["bound"]<best: best=R["bound"]; pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act.copy(),cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(sys.argv[5],"wb"))
        hist.append(zl); pickle.dump(dict(v=v,K=K,x=x,act=D.act,cuts=D.cuts,info=D.info,pool=C3.pool if h3 else None,proved=1),open(sys.argv[5]+".st","wb"))
        if best<-TG or (len(hist)>4 and not h3 and abs(hist[-4]-zl)<.01*abs(zl)): break
        y=R["dual"][0]; D.prune(y,1e-6*y.max()); n=D.separate(x)
    say("EXCLUDED (float SDP, covers nonnegative on every configuration, no order rows)" if best<-1e-7 else "OPEN",best)
