# l20.py: l19 with the separation of cover7.py and the cheapest repair in the total t.  v K secs start.pkl out.pkl : re-solve with cover polynomials that are nonnegative on EVERY admissible configuration (repaired by w), no order rows (exp/ln), until bound < -TARGET
# env: TARGET (1e-5), COV "h,s h,s" (default "1,0 2,0"), H3=1 to add three free vertices (posall), NT threads.  The best dual so far is always kept in out.pkl
import sys,time,pickle,os; from l18 import *; from cover7 import CovM,repair,repair_need; from math import factorial as F
def weight(c):
    w=np.zeros(c.no)                         # (1+t^2/10)^2 = 1 + t^2/5 + t^4/100 in the orbit basis
    for j,m in enumerate(c.mono):
        if len(m) in (0,2,4):
            k=F(len(m))
            for u in set(m): k//=F(m.count(u))
            w[c.orb[j]]+=k*{0:1.,2:.2,4:.01}[len(m)]
    return w
def exact2(C,p,tag,nt,N):
    """posall2: exhaustive integer check up to total N.  returns (worst -p at each total, violators)"""
    c=(p/C.osz)[C.orb]; S=2.**60/sum(abs(x)*float(N)**len(m) for x,m in zip(c,C.mono)); z=np.rint((p/C.osz)*S).astype(object)[C.orb]; fn=f"g4/ex_{tag}.txt"
    open(fn,"w").write(f"{C.h} {C.sym} {len(C.mono)}\n"+"\n".join(f"{len(m)} "+" ".join(map(str,l))+f" {int(x)}" for m,l,x in zip(C.mono,C.ml,z))+"\n"); o=subprocess.run(["./posall2",fn,str(N),str(nt),fn+".bad"],capture_output=True,text=True,check=True).stdout
    need=np.zeros(C.Nt+1); need[:N+1]=-np.array([float(u) for u in o.split("by_total")[1].split()])/S; return need,np.fromfile(fn+".bad",np.uint8).reshape(-1,C.nc)
def staged(C,p,tag,nt,lim,e,top):
    """growing totals; stops when the repair already costs too much.  returns (repair cost, repair, violators, total reached)"""
    ob=p@e; full=min(top,C.Nt); B=[]
    for n in [q for q in (12,15,18,21,24) if q<full]+[full]:
        need,bad=exact2(C,p,tag,nt,n); B.append(bad[rng.choice(len(bad),min(len(bad),3000),replace=False)] if len(bad) else bad); cost,r=repair_need(C,e,np.maximum(need,C.need))
        if ob+cost>-.25*lim: break
    return cost,r,np.vstack(B),n
rng=np.random.default_rng(1)
def proved(c,T,say,tries=8):
    """cut whose polynomial is >=0 on all of c.X: float minimum of p at each total over the full list, then the cheapest repair in the total"""
    lim=None; e=c.W@T; t=c.X.sum(1).astype(int); c.Nt=int(c.N)
    for k in range(tries):
        ob,p,row,_=c.cut(T,tmax=60); lim=ob if lim is None else min(lim,ob)
        if ob<1e-6: return None
        z=c.values(p,NT); need=np.zeros(c.Nt+1); np.maximum.at(need,t,-z); cost,r=repair_need(c,e,need*1.02); val=ob-cost
        if k or val<.5*ob: say(f"  h{c.h} s{c.s} try {k}: limit {ob:.2e} -> {val:.2e}")
        if val>.5*ob:
            p=p+r+1e-12*c.w; assert c.values(p,NT).min()>=0; return p,p@c.W
    return None
if __name__=="__main__":
    H3T=int(os.environ.get("H3T","6")); TG=float(os.environ.get("TARGET","1e-5")); NT=int(os.environ.get("NT","4")); v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); D=Drv(v,K,1); D.O=[]; tag=f"{v}_{K}"
    say=lambda *a: print(f"v={v} K={K}",*a,f"[{time.time()-t0:.0f}s]",flush=True); q=pickle.load(open(sys.argv[4],"rb")); D.act=q["act"] if len(q["act"])==len(D.act) else D.act; T0=D.x0*D.M.col
    h3=os.environ.get("H3")=="1"; same=q.get("K",K)==K; g=[i for i,a in enumerate(q["info"]) if same and a[0]!="ord" and (q.get("proved") or not a[0].startswith("cov"))]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]
    x=(q["x"] if "x" in q else D.ns[0]+D.ns[1]@q["wv"]) if same else D.x0; CV=[]
    for a in os.environ.get("COV","1,0 2,0").split():
        h,s=map(int,a.split(",")); c=Cov(D.M,h,s or None,ref=T0); c.w=weight(c); t=c.X.sum(1).astype(float); c.wX=(1+t*t/10)**2; CV.append(c)
    if h3: C3=CovM(D.M,3,None,ref=T0,n0=8); C3.pool=np.load(f"g4/pool3_{tag}.npy") if os.path.exists(f"g4/pool3_{tag}.npy") else q.get("pool")
    P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); zl=5e-7; full=set(); done=False; r=0; best=0.; hist=[]; say("ready",sys.argv[4],[(c.h,c.s,c.N,len(c.X)) for c in CV],"without order rows and old covers",len(D.cuts))
    while time.time()-t0<S:
        T=np.maximum(x,0)*D.M.col; vv=[]
        for c in CV:
            c.we=c.w@(c.W@T); o=proved(c,T,say)
            if o: D.addrow(o[1],("cov",(c.h,c.s,c.N),o[0])); vv.append(f"{-(o[1]@T):.1e}")
            else: vv.append("-")
        if h3 and (r%2==1 or q.get("proved")):
            e3=C3.W@T
            for k in range(H3T):
                rv,p,lim=C3.cut(T,tmax=400 if k==0 else 120,rel=.45)
                np.save(f'g4/pool3_{tag}.npy',C3.pool)
                if lim<1e-5: say(f"  h3 limit {lim:.1e}: nothing left"); break
                if rv>0 and k<H3T-1: say(f"  h3 try {k}: limit {lim:.2e} sampled {rv:.2e}"); continue
                cost,rp,bad,nn=staged(C3,p,tag,NT,lim,e3,21); val=p@e3+cost; say(f"  h3 try {k}: limit {lim:.2e} sampled {rv:.2e} total {nn} -> value {val:.2e}")
                if nn==min(21,C3.Nt) and val<-.2*lim: p=p+rp; D.addrow(p@C3.W,("cov3",(3,C3.s,C3.Nt),p)); vv.append(f"h3 {val/lim:.2f}"); break
                if len(bad): bad=C3.canon(bad); w=C3.norm(bad); from cover4 import pev; o=np.argsort(pev(bad.copy(),C3.ml,(p/C3.osz)[C3.orb].astype(float).copy())/w)[:4000]; C3.pool=np.vstack([C3.pool,bad[o][C3.pick(bad[o],800,mc=.985)]])
            np.save(f'g4/pool3_{tag}.npy',C3.pool)
        A=D.A(); R=P.solve(A,w=w0,gap=max(2e-8,.03*abs(zl)),tmax=300,stop_neg=-TG); x=R["x"]; zl=R["z"]; r+=1; say(f"r{r} covers {vv} z {R['z']:.2e} bound {R['bound']:.2e} it {R['it']} rows {len(A)}")
        if R["bound"]<best:
            best=R["bound"]; done=False; nb=int(D.act.sum()); yc=R["dual"][0][nb+D.M.N:]; new=False
            if best<-TG or (best<-1e-6 and time.time()-t0>S-1500):      # full enumeration of every three-vertex polynomial in use, once
                for i,(a,yy) in enumerate(zip(D.info,yc)):
                    if a[0]!="cov3" or yy<=1e-9*yc.max() or a[2].tobytes() in full: continue
                    need,bad=exact2(C3,a[2],tag,NT,C3.Nt); cost,rp=repair_need(C3,C3.W@T,need); say(f"  full check cut {i} dual {yy:.1e}: worst {need.max():.2e} repair cost {cost:.2e}"); p=a[2]
                    if need.max()>0: p=p+rp; row=p@C3.W; row=row*D.M.col; f=np.abs(row).max(); D.info[i]=(a[0],a[1],p,f); D.cuts[i]=row/f; new=True; C3.pool=np.vstack([C3.pool,C3.canon(bad)[:1500]])
                    full.add(p.tobytes())
                done=not new
            if done: pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act.copy(),cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(sys.argv[5],"wb"))
            else: best=0.
        hist.append(zl); pickle.dump(dict(v=v,K=K,x=x,act=D.act,cuts=D.cuts,info=D.info,pool=C3.pool if h3 else None,proved=1),open(sys.argv[5]+".st","wb"))
        if (best<-TG and done) or (len(hist)>4 and not h3 and abs(hist[-4]-zl)<.01*abs(zl)): break
        y=R["dual"][0]; D.prune(y,1e-6*y.max()); n=D.separate(x)
    say("EXCLUDED (float SDP, covers nonnegative on every configuration, no order rows)" if done and best<-1e-7 else "OPEN",best)
