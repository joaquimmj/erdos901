# crit.py v K state a b : edge-criticality rows.  For every edge e and x in e some edge meets e exactly in x.
#   row (a,r), r a region inside e_0:  sum over ordered triples of type a of ( mean over x in region r of #{e_3 : e_3 n e_0 = {x}} - 1 ) >= 0
import sys,time,pickle,numpy as np
def rows(M):
    m4,i4=(np.asarray(z) for z in M.ot[4]); m3,i3=(np.asarray(z) for z in M.ot[3]); m3=m3[:,:8]; h=m4[:,8:]; a4=m4[:,:8]+h; odd=[1,3,5,7]; one=h[:,odd].sum(1)==1; key={tuple(a):[] for a in m3}
    for j in np.nonzero(one)[0]: key[tuple(a4[j])].append(j)
    out=[]
    for a,i in zip(m3,i3):
        for r in odd:
            if a[r]:
                c=np.zeros(M.N); c[i]-=1; J=np.array(key[tuple(a)],int)
                if len(J): np.add.at(c,i4[J],h[J,r]/a[r])
                out.append((("crit",tuple(int(z) for z in a),r),c))
    return out
if __name__=="__main__":
    from l19 import Drv; from brsolve import brows; import sdp2
    v,K,a,b=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]),int(sys.argv[5]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]&D.spec; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]; brows(D,a,b)
    P=sdp2.SDP(D.ns,D.blocks(D.x0)); R=rows(D.M); A=np.array([r for _,r in R])*D.M.col; s=np.abs(A).max(1); ok=s>1e-12; A=A[ok]/s[ok,None]; nm=[t for (t,_),k in zip(R,ok) if k]; x=np.maximum(q["x"],0); print("rows",len(A),"violated at the state",(A@x<-1e-9).sum(),(A@x).min(),flush=True); box=D.box
    act=np.zeros(len(A),bool)
    for it in range(6):
        D.box=np.vstack([A[act],box]); t=time.time(); Z=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=400,stop_neg=-1e-4); val=A@Z["x"]; bad=(val<-1e-9)&~act; print(f"v={v} [{a},{b}] crit rows {act.sum()}: z {Z['z']:.3e} bound {Z['bound']:.3e} it {Z['it']}; violated {bad.sum()} worst {val.min():.1e} {nm[val.argmin()]} [{time.time()-t:.0f}s]",flush=True)
        if not bad.any(): break
        act|=bad
