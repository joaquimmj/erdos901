# l15.py v K secs "h,s h,s ..." : l14 driver + exact local cover cuts (cover3)
import sys,time,pickle,os; from l14 import *; from cover3 import Cov
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); hs=[tuple(int(q) for q in a.split(",")) for a in sys.argv[4].split()]; t0=time.time(); D=Drv(v,K,1); say=lambda *a: print(f"v={v} K={K}",*a,f"[{time.time()-t0:.0f}s]",flush=True); tag=sys.argv[5] if len(sys.argv)>5 else "pf"
    pf=f"g4/{tag}_{v}_{K}.pkl"; src=pf if os.path.exists(pf) else f"g4/pd_{v}_{K}.pkl"; q=pickle.load(open(src,"rb")); D.cuts,D.info=q["cuts"],q["info"]; D.act=q["act"]; x=q["x"]; T0=D.x0*D.M.col
    CV=[Cov(D.M,h,s or None,ref=T0) for h,s in hs]; say("covers",[(c.h,c.s,c.N,len(c.X),c.no) for c in CV]); P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); zl=2e-6; r=0
    while True:
        T=np.maximum(x,0)*D.M.col; vv=[]
        for c in CV:
            viol,p,row,mn=c.cut(T,tmax=25); vv.append(f"{viol:.1e}")
            if viol>1e-6: D.addrow(row,("cov",(c.h,c.s,c.N),p))
        A=D.A(); R=P.solve(A,w=w0,gap=max(3e-8,.06*abs(zl)),tmax=240); x=R["x"]; zl=R["z"]; r+=1; say(f"r{r} viol {vv} -> z {R['z']:.2e} bound {R['bound']:.2e} it {R['it']} ({R['t']:.0f}s) rows {len(A)}")
        if R["bound"]<-1e-7: say("EXCLUDED (float)",R["bound"]); pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act,cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(f"g4/cf_{v}_{K}.pkl","wb")); break
        y=R["dual"][0]; D.prune(y,1e-6*y.max()); n=D.separate(x); pickle.dump(dict(cuts=D.cuts,info=D.info,act=D.act,x=x),open(pf,"wb"))
        if time.time()-t0+R["t"]>S: break
