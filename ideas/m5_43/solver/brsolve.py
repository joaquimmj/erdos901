# brsolve.py v K state a b out [act|all]: dual of the SDP with the cuts of the state and the case a<=L<=b (branch.py), in the format of l20 (mk42 reads it)
import sys,time,pickle,numpy as np; from l19 import Drv; from branch import Br; import sdp2
def brows(D,a,b):
    """rows (t,j,scale) in the numbering of SPEC 3.8, put in D.box (they stay after the other cuts)"""
    tag=[]; R=[]
    for t,r in Br(D.M).rows([0,0,1,3,6,10],a,b):
        r=r*D.M.col; f=np.abs(r).max(); R.append(r/f); tag.append(((0,-1) if t[1]=="q" else (1 if t[1]=="lo" else 2,t[2] if len(t)>2 else -1))+(f,))
    D.box=np.array(R); return tag
def boxrows(D,lim):
    """rows of the case lo_j <= N_j <= hi_j (lim = [(lo,hi)] for j=0..4): every bound and every product of two bounds; added to D.box"""
    B=Br(D.M); F=[(g*np.eye(6)[j],float(-g*z)) for j,(lo,hi) in enumerate(lim) for g,z in((1,lo),(-1,hi))]; R=[]
    for i,(u,t) in enumerate(F):
        R.append(u@B.N+t*B.one)
        for u2,t2 in F[:i+1]: R.append(np.einsum("i,j,ijn->n",u,u2,B.C)+t*(u2@B.N)+t2*(u@B.N)+t*t2*B.one)
    R=np.array(R)*D.M.col; R*=float(__import__('os').environ.get('BXS','1'))/np.abs(R).max(1)[:,None]; D.box=np.vstack([D.box,R]) if len(D.box) else R
if __name__=="__main__":
    v,K,a,b=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]),int(sys.argv[5]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]; tag=brows(D,a,b)
    P=sdp2.SDP(D.ns,D.blocks(D.x0)); t=time.time(); R=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=400,stop_neg=-1e-3); print(f"v={v} K={K} [{a},{b}] z {R['z']:.3e} bound {R['bound']:.3e} it {R['it']} weight of the case rows {R['dual'][0][-len(tag):].sum():.2e} [{time.time()-t:.0f}s]",flush=True)
    pickle.dump(dict(v=v,K=K,w=1,Rmax=2,act=D.act.copy(),cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"],br=(a,b),brf=tag),open(sys.argv[6],"wb"))
