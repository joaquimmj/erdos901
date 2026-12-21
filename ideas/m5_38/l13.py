# l11.py v K secs [w]: SDP over all square blocks (psd2 + loc) with linear cutting planes (base rows with cut sizes up to w off half, order, path, integrality, distinctness, separated products)
import sys,time,pickle; from l4e import *; from rig import Ord; from psd2 import Psd2; from loc import Loc; from integ import Integ; from path import Path; import sdp2
class Drv:
    def __init__(s,v,K,w=2,G=100,Rmax=2,thr=3):
        s.v,s.K,s.w,s.G=v,K,w,G; M=s.M=LP4(v,K,w,thr); keep=np.abs(M.R).max(1)>0; s.base=M.R[keep]; s.tag=np.array([t for t,k in zip(M.tags,keep) if k]); s.ns=ipm.nullspace(M.E,M.rhs); M.R=None
        s.O=[Ord(M,k,G) for k in range(5)]; h=v//2; s.P=Psd2(M); s.L=Loc(M,sizes=[h,h-1] if w else [h],Rmax=Rmax); s.I=Integ(M); s.H=Path(M); from panel import Panel; s.N=Panel(M,jobs=((1,None),(2,None),(3,None),(4,None),(5,None)),kernels=(0,)); from path2 import Path2; s.H2=Path2(M); from blocks3 import Blocks3; s.G1=Blocks3(M,groups=('G1',)); s.cuts=[]; s.info=[]; s.act=np.zeros(len(s.base),bool); s.X=[]
        half=(v+1)//2; s.act[:]=[(t[0]!="P" or sum(int(q) for q in t.split("|")[1].split(","))==half) for t in s.tag]; s.x=None
        from math import factorial as F, comb; m4,i4=M.ot[4]; C=comb(v,5); T0=np.zeros(M.N)
        for r in (4,3,2,1):
            for m,i in zip(*M.ot[r]):
                p=F(v)
                for q in m: p//=F(int(q))
                d=int(M.dist[i]); f=1.
                for j in range(d): f*=(K-j)/(C-j)
                T0[i]=p*f
        s.x0=T0/M.col; assert np.abs(M.E@s.x0-M.rhs).max()<1e-9
    def blocks(s,x):
        out=[]; s.names=[]; T4=s.K**4.; 
        for name,k,A,B,co,i in s.P.blk+s.L.blk+s.N.blk+s.G1.blk+s.X:
            n=len(k); T=s.x0*s.M.col; dg=np.bincount(A[A==B],np.abs(co[A==B])*T[i[A==B]],n); d=np.sqrt(np.maximum(dg,1e-7*dg.max())); out.append((n,A,B,co*s.M.col[i],i,d)); s.names.append((name,d))
        return out
    def addrow(s,r,info): r=r*s.M.col; f=np.abs(r).max(); s.cuts.append(r/f); s.info.append(info+(f,)) if f>0 else s.cuts.pop()
    def separate(s,x,sep=False,ns=1500):
        T=np.maximum(x,0)*s.M.col; n=dict(ord=0,int=0,path=0,base=0,sep=0)
        for o in s.O:
            P=o.params(T); r=o.row(P)
            if r@T<-1e-7*np.abs(r*s.M.col).max(): s.addrow(r,("ord",P,None)); n["ord"]+=1
        for r,b,a in s.I.cuts(T)[0]: s.addrow(r,(b[0],b,a)); n["int"]+=1
        for r,b,a in s.H.cuts(T): s.addrow(r,("path",b,a)); n["path"]+=1
        for r,b,a in s.H2.cuts(T): s.addrow(r,("path2",b,a)); n["path2"]=n.get("path2",0)+1
        val=s.base@x; bad=np.nonzero((val<-1e-9)&~s.act)[0]; bad=bad[np.argsort(val[bad])][:400]; s.act[bad]=True; n["base"]=len(bad)
        if sep:
            s.M.env["NT"]="3"; s.M.env["NF"]="2233"; s.M.seed=int(time.time()*10)%10**8; R,tg=seprows(s.M,x,ns,80)
            for q,t in zip(R,tg): s.addrow(q/s.M.col,("sep",t,None)); n["sep"]+=1
        return n
    def A(s): return np.vstack([s.base[s.act],np.eye(s.M.N)]+([np.array(s.cuts)] if s.cuts else []))
    def prune(s,y,thr):
        nb=int(s.act.sum()); ix=np.nonzero(s.act)[0]; s.act[ix[y[:nb]<thr]]=False; yc=y[nb+s.M.N:]; g=[i for i in range(len(yc)) if yc[i]>=thr]; s.cuts=[s.cuts[i] for i in g]; s.info=[s.info[i] for i in g]
if __name__=="__main__":
    v,K,S=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); w=int(sys.argv[4]) if len(sys.argv)>4 else 1; Rm=int(sys.argv[5]) if len(sys.argv)>5 else 2; t0=time.time(); D=Drv(v,K,w,Rmax=Rm); pf=f"g4/pd_{v}_{K}.pkl"; say=lambda *a: print(f"v={v} K={K}",*a,f"[{time.time()-t0:.0f}s]",flush=True)
    if os.path.exists(pf):
        q=pickle.load(open(pf,"rb")); D.cuts,D.info=q["cuts"],q["info"]
        if len(q["act"])==len(D.act): D.act=q["act"]
        else: D.act=D.base@q["x"]<2e-5
    else: z,x,y,it=ipm.solve(D.A(),D.M.E,D.M.rhs,ns=D.ns,tol=1e-6,maxit=40); D.act=D.base@x<2e-5; say("LP start z",f"{z:.1e}",D.separate(x))
    P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); r=0; zl=1e-5; say("ready, rows",len(D.A()),"blocks",len(P.bl),"dims",sum(b[0] for b in P.bl))
    while True:
        A=D.A(); R=P.solve(A,w=w0,gap=max(3e-8,.04*abs(zl)),tmax=240); x=R["x"]; zl=R["z"]; r+=1
        if R["bound"]<-1e-7: say(f"EXCLUDED (float) bound {R['bound']:.2e} rounds {r} rows {len(A)}"); pickle.dump(dict(v=v,K=K,w=w,Rmax=Rm,act=D.act,cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(f"g4/cd_{v}_{K}.pkl","wb")); break
        y=R["dual"][0]; D.prune(y,3e-6*y.max()); n=D.separate(x,sep=(r%2==0)); pickle.dump(dict(cuts=D.cuts,info=D.info,act=D.act,x=x),open(pf,"wb"))
        say(f"r{r} z {R['z']:.2e} bound {R['bound']:.2e} it {R['it']} ({R['t']:.0f}s) rows {len(A)} kept {int(D.act.sum())}+{len(D.cuts)} new {n}")
        if time.time()-t0+R["t"]>S: break
