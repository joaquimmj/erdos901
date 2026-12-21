import sys,pickle,time,numpy as np; from l14 import *; from rlt import Rlt; from var import pairstat
v,K,W=int(sys.argv[1]),int(sys.argv[2]),[int(q) for q in sys.argv[3].split(",")]; D=Drv(v,K,1); q=pickle.load(open(f"g4/pd_{v}_{K}.pkl","rb")); D.cuts,D.info,D.act=q["cuts"],q["info"],q["act"]; x=np.maximum(q["x"],0)
a,b,i,two=pairstat(D.M); N=np.array([x[two[j]]*D.M.col[two[j]] for j in range(6)]); P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0])
for w in W:
    R=Rlt(D.M,[(tuple(int(q==j) for q in range(6)),max(0,int(N[j])-w),int(N[j])+w) for j in range(5)]); D.box=np.array([r for r,n in zip(R.R,R.names) if any(m[0] in ("lo","up") for m in n[1:])]); S=P.solve(D.A(),w=w0,gap=5e-8,tmax=150); print(f"v={v} box half-width {w} z {S['z']:.2e} bound {S['bound']:.2e} it {S['it']} ({S['t']:.0f}s) rows {len(D.box)}",flush=True)
