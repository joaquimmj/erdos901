# l20.py: l19 with the separation of cover7.py and the cheapest repair in the total t.  v K secs start.pkl out.pkl : re-solve with cover polynomials that are nonnegative on EVERY admissible configuration (repaired by w), no order rows (exp/ln), until bound < -TARGET
# env: TARGET (1e-5), COV "h,s h,s" (default "1,0 2,0"), H3=1 to add three free vertices (posall), NT threads.  The best dual so far is always kept in out.pkl
import sys,time,pickle,os; from l18 import *; from dom import domain,inside; from cover7 import CovM,repair,repair_need; from math import factorial as F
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
    open(fn,"w").write(f"{C.h} {C.sym} {len(C.mono)}\n"+"\n".join(f"{len(m)} "+" ".join(map(str,l))+f" {int(x)}" for m,l,x in zip(C.mono,C.ml,z))+"\n"+("" if getattr(C,"DG",None) is None else f"{len(C.DG)}\n"+"".join(" ".join(map(str,g))+f" {r}\n" for g,r in zip(C.DG,C.Dr)))); o=subprocess.run(["./posall4",fn,str(N),str(nt),fn+".bad"],capture_output=True,text=True,check=True,env=dict(os.environ,PRUNE="1")).stdout
    bt=[int(u) for u in o.split("by_total")[1].split()]; mn=int(o.split(" min ")[1].split()[0]); assert len(bt)==N+1 and min(bt)==min(mn,0),"by_total does not agree with the minimum"; need=np.zeros(C.Nt+1); need[:N+1]=-np.array(bt,float)/S; return need,np.fromfile(fn+".bad",np.uint8).reshape(-1,C.nc)
def staged(C,p,tag,nt,lim,e,top):
    """growing totals; stops when the repair already costs too much.  returns (repair cost, repair, violators, total reached)"""
    ob=p@e; full=min(top,C.Nt); B=[]
    for n in [q for q in (15,21,24) if q<full]+[full]:
        need,bad=exact2(C,p,tag,nt,n); B.append(bad[rng.choice(len(bad),min(len(bad),3000),replace=False)] if len(bad) else bad); cost,r=repair_need(C,e,np.maximum(need,C.need))
        if ob+cost>-.25*lim: break
    return cost,r,np.vstack(B),n
rng=np.random.default_rng(1)
def proved(c,T,say,tries=8):
    """cut whose polynomial is >=0 on all of c.X: float minimum of p at each total over the full list, then the cheapest repair in the total"""
    lim=None; e=c.W@T; t=c.X.sum(1).astype(int); c.Nt=int(c.N)
    for k in range(tries):
        ob,p,row,_=c.cut(T,tmax=60); lim=ob if lim is None else min(lim,ob)
        if ob<1e-8: return None
        z=c.values(p,NT); need=np.zeros(c.Nt+1); np.maximum.at(need,t,-z); cost,r=repair_need(c,e,need*1.02); val=ob-cost
        if k or val<.5*ob: say(f"  h{c.h} s{c.s} try {k}: limit {ob:.2e} -> {val:.2e}")
        if val>.5*ob:
            p=p+r+1e-12*c.w; assert c.values(p,NT).min()>=0; return p,p@c.W
    return None
if __name__=="__main__":
    DOM=os.environ.get("DOM")=="1"; LMIN=float(os.environ.get("LMIN","1e-12")); H3T=int(os.environ.get("H3T","6")); TG=float(os.environ.get("TARGET","1e-5")); NT=int(os.environ.get("NT","4")); v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); D=Drv(v,K,1); XB=os.environ.get('XB',''); __import__('xb').add(D,XB); D.O=D.O if os.environ.get("ORD")=="1" else []; tag=f"{v}_{K}"
    BR=tuple(int(z) for z in os.environ["BR"].split(",")) if os.environ.get("BR") else None; BF=__import__("brsolve").brows(D,*BR) if BR else []; tag+=f"_{BR[0]}" if BR else ""      # case a<=L<=b
    OT=1e-9      # order rows: violation threshold at this precision
    say=lambda *a: print(f"v={v} K={K}",*a,f"[{time.time()-t0:.0f}s]",flush=True); q=pickle.load(open(sys.argv[4],"rb")); D.act=q["act"] if len(q["act"])==len(D.act) else D.act; T0=D.x0*D.M.col
    # SPECONLY: rows without a specification (integrality, I, T, F, CC, DD, two-blocker paths) are never used, so that the dual converts to an exact certificate
    good=np.array([z.split(":")[0] in("P","C","D") for z in D.tag]) if os.environ.get("SPECONLY")=="1" else np.ones(len(D.tag),bool); D.base,D.tag,D.act=D.base[good],D.tag[good],D.act[good].copy()
    def fullact(z): f=np.zeros(len(good),bool); f[good]=z; return f
    if not good.all(): D.I.cuts=lambda T: ([],None); D.H2.cuts=lambda T: []; q["act"]=D.act
    h3=os.environ.get("H3")=="1"; same=q.get("K",K)==K; g=[i for i,a in enumerate(q["info"]) if same and a[0]!="ord" and (good.all() or a[0] in("path","dist","cov","cov3")) and (q.get("proved") or not a[0].startswith("cov"))]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]
    x=(q["x"] if "x" in q else D.ns[0]+D.ns[1]@q["wv"]) if same else D.x0; CV=[]
    for a in os.environ.get("COV","1,0 2,0").split():
        h,s=map(int,a.split(",")); c=Cov(D.M,h,s or None,ref=T0); c.w=weight(c)
        if DOM: c.DG,c.Dr=domain(c.h,c.s,c.b,K); c.X=c.X[inside(c.X,c.DG,c.Dr)]
        t=c.X.sum(1).astype(float); c.wX=(1+t*t/10)**2; CV.append(c)
    C3S=[]
    for a in (os.environ.get("H3S","0").split() if h3 else []):      # red sizes for three free vertices, 0 = balanced
        C3=CovM(D.M,3,int(a) or None,ref=T0,n0=8); C3.pf=f"g4/pool3_{tag}.npy" if a=="0" else f"g4/pool3_{tag}_{a}.npy"; pf0=next((f for f in (C3.pf,f'g4/pool3_{v}_{K}.npy' if a=='0' else '') if f and os.path.exists(f)),None); C3.pool=np.load(pf0) if pf0 else None; C3S.append(C3)
        if DOM: C3.restrict(K); C3.pool=C3.pool[inside(C3.pool,C3.DG,C3.Dr)] if C3.pool is not None else None; (C3.jload(K,f'g4/jw_{v}_{K}_{C3.s}.pkl') if os.environ.get('IV')=='1' else None)
    P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); zl=5e-7; full=set(); done=False; r=0; best=0.; hist=[]; eased=False; say("ready",sys.argv[4],[(c.h,c.s,c.N,len(c.X)) for c in CV],"without order rows and old covers",len(D.cuts))
    while time.time()-t0<S:
        T=np.maximum(x,0)*D.M.col; vv=[]
        for c in CV:
            c.we=c.w@(c.W@T); o=proved(c,T,say)
            if o: D.addrow(o[1],("cov",(c.h,c.s,c.N),o[0])); vv.append(f"{-(o[1]@T):.1e}")
            else: vv.append("-")
        for C3 in (C3S if r>=2 or q.get("proved") else []):
            e3=C3.W@T
            for k in range(H3T):
                rv,p,lim=C3.cut(T,tmax=400 if k==0 else 120,rel=.45)
                np.save(C3.pf,C3.pool)
                nw=0
                for _ in range(12):      # smaller domain first: rows violated by the tight vectors, then separate again
                    m=C3.learn(p) if DOM and os.environ.get("IV")=="1" else 0; nw+=m
                    if not m: break
                    rv,p,lim=C3.cut(T,tmax=120,rel=.45)
                if nw: say(f"  h3 s{C3.s} {nw} new pair rows, {len(C3.DG)} in all: limit {lim:.2e} sampled {rv:.2e}")
                if lim<LMIN: say(f"  h3 s{C3.s} limit {lim:.1e}: nothing left"); break
                if rv>0 and k and abs(rv-prv)<1e-3*rv: say(f"  h3 s{C3.s} stalled at limit {lim:.1e} sampled {rv:.1e}"); break
                prv=rv
                if rv>0 and k<H3T-1: say(f"  h3 s{C3.s} try {k}: limit {lim:.2e} sampled {rv:.2e}"); continue
                cost,rp,bad,nn=staged(C3,p,tag,NT,lim,e3,99); val=p@e3+cost; say(f"  h3 s{C3.s} try {k}: limit {lim:.2e} sampled {rv:.2e} total {nn} -> value {val:.2e}")
                if nn==C3.Nt and val<-.2*lim: p=p+rp; full.add(p.tobytes()); D.addrow(p@C3.W,("cov3",(3,C3.s,C3.Nt),p)); vv.append(f"h3 {val/lim:.2f}"); break
                if len(bad): bad=C3.canon(bad); w=C3.norm(bad); from cover4 import pev; o=np.argsort(pev(bad.copy(),C3.ml,(p/C3.osz)[C3.orb].astype(float).copy())/w)[:4000]; C3.pool=np.vstack([C3.pool,bad[o][C3.pick(bad[o],800,mc=.985)]])
            np.save(C3.pf,C3.pool)
        A=D.A(); R=P.solve(A,w=w0,gap=max(1e-9,.03*abs(zl)),tmax=300,stop_neg=-TG); x=R["x"]; zl=R["z"]; r+=1; say(f"r{r} covers {vv} z {R['z']:.2e} bound {R['bound']:.2e} it {R['it']} rows {len(A)}")
        if R["bound"]<best:
            best=R["bound"]; done=False; nb=int(D.act.sum()); yc=R["dual"][0][nb+D.M.N:]; new=False
            if best<-TG or (best<-1e-6 and time.time()-t0>S-1500):      # full enumeration of every three-vertex polynomial in use, once
                for i,(a,yy) in enumerate(zip(D.info,yc)):
                    if a[0]!="cov3" or yy<=1e-9*yc.max() or a[2].tobytes() in full: continue
                    C3=next(z for z in C3S if z.s==a[1][1]); need,bad=exact2(C3,a[2],tag,NT,C3.Nt); cost,rp=repair_need(C3,C3.W@T,need); say(f"  full check cut {i} dual {yy:.1e}: worst {need.max():.2e} repair cost {cost:.2e}"); p=a[2]
                    if need.max()>0: p=p+rp; row=p@C3.W; row=row*D.M.col; f=np.abs(row).max(); D.info[i]=(a[0],a[1],p,f); D.cuts[i]=row/f; new=True; C3.pool=np.vstack([C3.pool,C3.canon(bad)[:1500]])
                    full.add(p.tobytes())
                done=not new
            done=done or all(a[2].tobytes() in full for a,yy in zip(D.info,yc) if a[0]=="cov3" and yy>1e-9*yc.max())
            if done: pickle.dump(dict(v=v,K=K,w=1,Rmax=2,xb=XB,br=BR,brf=BF,jw={z.s:list(z.J.W) for z in C3S if hasattr(z,'J')},act=fullact(D.act),cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(sys.argv[5],"wb"))
            else: best=0.
        hist.append(zl); pickle.dump(dict(v=v,K=K,x=x,act=fullact(D.act),cuts=D.cuts,info=D.info,proved=1),open(sys.argv[5]+".st","wb"))
        if len(hist)>6 and max(hist[-5:])-min(hist[-5:])<1e-3*abs(zl):
            if zl>-3e-7 or eased: break
            TG=.6*abs(zl); eased=True; hist=[]; best=0.; say(f"  plateau: target lowered to {TG:.1e}"); continue          # the next bound triggers the full check
        if (best<-TG and done) or (len(hist)>4 and not h3 and abs(hist[-4]-zl)<.01*abs(zl)): break
        y=R["dual"][0]; D.prune(y,1e-6*y.max()); n=D.separate(x)
        for o in D.O:
            p_=o.params(np.maximum(x,0)*D.M.col); r_=o.row(p_); v_=r_@(np.maximum(x,0)*D.M.col)/np.abs(r_*D.M.col).max()
            if -1e-7<=v_<-OT: D.addrow(r_,("ord",p_,None))
    say("EXCLUDED (float SDP, covers nonnegative on every configuration, no order rows)" if done and best<-1e-7 else "OPEN",best)
