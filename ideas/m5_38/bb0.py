import sys,pickle,time,numpy as np; from l14 import *; from rlt import Rlt; from var import pairstat
v,K=int(sys.argv[1]),int(sys.argv[2]); sel=[int(q) for q in sys.argv[3].split(",")]; D=Drv(v,K,1); q=pickle.load(open(f"g4/pd_{v}_{K}.pkl","rb")); D.cuts,D.info,D.act=q["cuts"],q["info"],q["act"]; x=np.maximum(q["x"],0)
a,b,i,two=pairstat(D.M); N=np.array([x[two[j]]*D.M.col[two[j]] for j in range(6)]); P=sdp2.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0])
CS=[(1,0,0,0,0,0),(0,1,0,0,0,0),(0,0,1,0,0,0),(0,0,0,1,0,0),(0,0,0,0,1,0),(0,1,2,3,4,5),(0,0,2,6,12,20)]
for k in sel:
    c=CS[k]; m=float(np.dot(c,N)); hi=K*K*max(c); mid=2*int(m//2)
    for l,u in ((0,mid),(mid,hi)):
        R=Rlt(D.M,[(c,l,u)]); D.box=np.array([r for r,n in zip(R.R,R.names) if "lo" in (n[1][0],n[2][0]) or "up" in (n[1][0],n[2][0])]); S=P.solve(D.A(),w=w0,gap=1e-7,tmax=150); print(f"v={v} c={c} [{l},{u}] z {S['z']:.2e} bound {S['bound']:.2e} it {S['it']} ({S['t']:.0f}s) rows {len(D.box)}",flush=True)
