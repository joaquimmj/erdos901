# deep.py v K in.pkl out.pkl : re-solve an excluded case to optimality (larger margin for rounding), after repairing the h=2 polynomials with w and dropping negligible cuts
import sys,pickle,time; from l17 import *; from cover5 import CovIO
v,K=int(sys.argv[1]),int(sys.argv[2]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.act=q["act"]; y=q["dual"][0]; nb=int(D.act.sum()); yc=y[nb+D.M.N:nb+D.M.N+len(q["cuts"])]; T0=D.x0*D.M.col; say=lambda *a: print(f"v={v} K={K}",*a,flush=True)
for r,i,w in zip(q["cuts"],q["info"],yc):
    if i[0]=="ord" or w<1e-6*y.max(): continue
    if i[0]=="cov" and i[1][0]==2:
        C=CovIO(D.M,2,i[1][1],ref=T0,n0=6); C.Nt=i[1][2]; d,b=exact(C,i[2],f"dp{v}",3)
        if d>0: p=i[2]+1.05*d*C.w; d2,b2=exact(C,p,f"dp{v}",3); say("repaired",i[1],f"{d:.1e}","negatives now",len(b2)); D.addrow(p@C.W,(i[0],i[1],p)); continue
    D.cuts.append(r); D.info.append(i)
P=sdp2.SDP(D.ns,D.blocks(D.x0)); A=D.A(); R=P.solve(A,w=q["wv"],gap=1e-12,stop_neg=-1.,maxit=70,tmax=500); say("rows",len(A),"cuts",[i[0] for i in D.info],"z",R["z"],"bound",R["bound"],"it",R["it"],f"{R['t']:.0f}s (before {q['bound']:.2e})")
pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act,cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(sys.argv[4],"wb"))
