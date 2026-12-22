# split2.py v K state a b : inside a<=L<=b, how much does a second split (one more linear form in the N_j, window of the given width around the optimum) lower z?
import sys,pickle,time,numpy as np; from l19 import Drv; from branch import Br; from brsolve import brows; import sdp2
v,K,a,b=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]),int(sys.argv[5]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]&D.spec; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]
brows(D,a,b); base=D.box; B=Br(D.M); P=sdp2.SDP(D.ns,D.blocks(D.x0)); c0=np.array([0,0,1,3,6,10.])
def solve(R=None):
    D.box=np.vstack([base,R]) if R is not None else base; t=time.time(); Z=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=300,stop_neg=-1e-4); return Z,B.N@(np.maximum(Z["x"],0)*D.M.col),time.time()-t
Z,N,t=solve(); print(f"v={v} [{a},{b}] z {Z['z']:.3e} bound {Z['bound']:.3e} N {N.round(1)} [{t:.0f}s]",flush=True)
for nm,u in (("deg2 = sum j N_j",np.arange(6.)),("N1",np.eye(6)[1]),("N2",np.eye(6)[2]),("N3",np.eye(6)[3]),("N4",np.eye(6)[4])):
    for w in (20,8):
        m=u@N; lo,hi=m-w/2,m+w/2; F=[(u,-lo),(-u,hi),(c0,-float(a)),(-c0,float(b))]+[(np.eye(6)[j],0.) for j in range(5)]; R=[]
        for i in (0,1):
            for u2,t2 in [(np.zeros(6),1.)]+F: R.append((np.einsum("i,j,ijn->n",F[i][0],u2,B.C)+F[i][1]*(u2@B.N)+t2*(F[i][0]@B.N)+F[i][1]*t2*B.one)*D.M.col)
        R=np.array(R); R/=np.abs(R).max(1)[:,None]; Z,n,t=solve(R); print(f"  {nm} within {w} of {m:.0f}: z {Z['z']:.3e} bound {Z['bound']:.3e} [{t:.0f}s]",flush=True)
