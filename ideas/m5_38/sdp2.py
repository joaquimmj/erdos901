"""sdp2.py: max z  s.t.  A x >= z,  M_b(x) >= z*sb*D_b (PSD),  E x = r.   Primal-dual Mehrotra method with Nesterov-Todd scaling in the null space of E.
Returned 'bound' is an upper bound of z* corrected by the dual residual (uses 0<=x<=1), so bound<0 means infeasible up to rounding."""
import numpy as np, scipy.linalg as sl, time
from scipy.sparse import csr_matrix
np.seterr(all="ignore")
class SDP:
    def __init__(s,ns,blocks,sb=20.):
        s.x0,s.Q=ns; s.d=s.Q.shape[1]; s.bl=[]; s.U=[]; s.gap=[]
        for n,A,B,co,i,d in blocks:
            iu=np.triu_indices(n); pos=np.zeros((n,n),int); pos[iu]=np.arange(len(iu[0])); pos=np.maximum(pos,pos.T); w=co/(d[A]*d[B]*sb)*np.where(A==B,1.,.5)
            F=csr_matrix((w,(pos[A,B],i)),shape=(len(iu[0]),len(s.x0))); f0=np.zeros((n,n)); f0[iu]=F@s.x0; f0=f0+np.triu(f0,1).T
            X=np.zeros((n,n,s.d+1)); q=np.asarray(F@s.Q); X[iu[0],iu[1],:-1]=q; X[iu[1],iu[0],:-1]=q; Gm=np.einsum("ika,jka->ij",X[:,:,:-1],X[:,:,:-1],optimize=True)+f0@f0; ev,U=np.linalg.eigh(Gm); U=U[:,ev>1e-11*ev[-1]]; m=U.shape[1]      # remove the structural kernel
            if m<n: f0=U.T@f0@U; X=np.einsum("ia,ijk,jb->abk",U,X,U,optimize=True)
            n=m; iu=np.triu_indices(n); X[:,:,-1]=-np.eye(n); s.U.append(U); s.gap.append((ev[-m]/ev[-1],(ev[-m-1]/ev[-1]) if m<len(ev) else 0)); s.bl.append((n,iu,f0,X,np.where(iu[0]==iu[1],1.,2**.5)))
    def solve(s,A,w=None,gap=3e-8,stop_neg=-1e-7,maxit=60,verbose=False,tmax=90,stop_pos=np.inf):
        t0=time.time(); L=np.c_[A@s.Q,-np.ones(len(A))]; h=A@s.x0; nu=len(h)+sum(b[0] for b in s.bl); c=np.zeros(s.d+1); c[-1]=1      # slack = h + L u,  max c.u ; dual: L^T y + sum <X,Y> = -c
        u=np.zeros(s.d+1); 
        if w is not None: u[:-1]=w
        ev=[np.linalg.eigvalsh(b[2]+b[3]@u)[0] for b in s.bl]; z0=min((h+L@u).min(),min(ev,default=0.)); u[-1]=z0-max(abs(z0),1e-4); sL=h+L@u; S=[b[2]+b[3]@u for b in s.bl]
        y=np.full(len(h),1.)/nu; y=np.minimum(1/sL,1e8); tr=y.sum(); Y=[np.linalg.inv(q) for q in S]; tr+=sum(np.trace(q) for q in Y); y=y/tr; Y=[q/tr for q in Y]; best=np.inf; res=None; it=0; al=ad=0
        while True:
            rx=L.T@y+c; 
            for b,q in zip(s.bl,Y): rx+=np.tensordot(q,b[3],((0,1),(0,1)))
            rz=h+L@u-sL; RZ=[b[2]+b[3]@u-q for b,q in zip(s.bl,S)]
            obj=y@h+sum((q*b[2]).sum() for b,q in zip(s.bl,Y)); bound=obj+np.abs(s.Q@rx[:-1]).sum()+abs(rx[-1])*1e-2; comp=y@sL+sum((p*q).sum() for p,q in zip(S,Y)); mu=comp/nu
            if bound<best: best=bound; res=(y.copy(),[q.copy() for q in Y])
            pz=min((h+L@u).min(),min((np.linalg.eigvalsh(b[2]+b[3]@u)[0] for b in s.bl),default=np.inf))+u[-1]
            if verbose and it%3==0: print(f"   it {it} z {pz:.3e} bound {bound:.3e} obj {obj:.3e} mu {mu:.1e} step {al:.2f}/{ad:.2f} |rx| {np.abs(rx).max():.1e} [{time.time()-t0:.0f}s]",flush=True)
            if best<stop_neg or pz>stop_pos or best-pz<gap or it>=maxit or time.time()-t0>tmax: break
            it+=1; dl=np.sqrt(y/sL); lam=np.sqrt(y*sL); G=[L*dl[:,None]]; sc=[]
            try:
                for (n,iu,f0,X,wt),p,q in zip(s.bl,S,Y):
                    L1=np.linalg.cholesky(p); L2=np.linalg.cholesky(q); U,l,Vt=np.linalg.svd(L2.T@L1); Ri=(U/np.sqrt(l)).T@L2.T; R=L1@(Vt.T/np.sqrt(l))
                    Z=(Ri@X.reshape(n,-1)).reshape(n,n,-1); Z=np.matmul(Ri,Z.transpose(0,1,2)) if False else np.einsum("jk,ikd->ijd",Ri,Z,optimize=True); G.append(Z[iu]*wt[:,None]); sc.append((R,Ri,l))
            except np.linalg.LinAlgError: break
            GG=np.vstack(G); H=GG.T@GG; H[np.diag_indices_from(H)]*=1+1e-14
            try: cf=sl.cho_factor(H)
            except Exception: H[np.diag_indices_from(H)]+=1e-13*np.diag(H).max(); cf=sl.cho_factor(H)
            def solve(qL,qS):       # G~ here = -(scaled B); unknown du, returns scaled ds, dy
                rt=[-rz*dl]+[(-(Ri@r@Ri.T))[b[1]]*b[4] for r,(R,Ri,l),b in zip(RZ,sc,s.bl)]; q=np.concatenate([qL]+[qq[b[1]]*b[4] for qq,b in zip(qS,s.bl)]); rt=np.concatenate(rt)
                rhs=rx+GG.T@(q+rt); du=sl.cho_solve(cf,rhs); e=rhs-GG.T@(GG@du); du+=sl.cho_solve(cf,e); ds=GG@du-rt; dy=q-ds; return du,ds,dy
            def split(v):
                k=len(h); o=[]; 
                for b in s.bl: m=len(b[1][0]); M=np.zeros((b[0],b[0])); M[b[1]]=v[k:k+m]/b[4]; o.append(M+np.triu(M,1).T); k+=m
                return v[:len(h)],o
            def amax(v):
                a,o=split(v); t=(-a/lam).max()
                for M,(R,Ri,l) in zip(o,sc): t=max(t,-np.linalg.eigvalsh(M/np.sqrt(np.outer(l,l)))[0])
                return min(1.,.98/t) if t>0 else 1.
            du,ds,dy=solve(-lam,[-np.diag(l) for _,_,l in sc]); a1,a2=amax(ds),amax(dy); v0=np.concatenate([lam]+[np.diag(l)[b[1]]*b[4] for (_,_,l),b in zip(sc,s.bl)])
            mua=(v0+a1*ds)@(v0+a2*dy)/nu; sig=max(min((mua/mu)**3,1),1e-6); (dsl,dsS),(dyl,dyS)=split(ds),split(dy)
            qS=[]
            for (R,Ri,l),p,q in zip(sc,dsS,dyS): r=sig*mu*np.eye(len(l))-np.diag(l*l)-(p@q+q@p)/2; qS.append(2*r/np.add.outer(l,l))
            du,ds,dy=solve((sig*mu-lam**2-dsl*dyl)/lam,qS); al,ad=amax(ds),amax(dy); (dsl,dsS),(dyl,dyS)=split(ds),split(dy)
            u=u+al*du; sL=sL+al*dsl/dl; y=y+ad*dyl*dl; S=[p+al*(R@q@R.T) for p,q,(R,Ri,l) in zip(S,dsS,sc)]; Y=[p+ad*(Ri.T@q@Ri) for p,q,(R,Ri,l) in zip(Y,dyS,sc)]; S=[(p+p.T)/2 for p in S]; Y=[(p+p.T)/2 for p in Y]
        return dict(z=pz,bound=best,w=u[:-1],x=s.x0+s.Q@u[:-1],dual=res,it=it,mu=mu,t=time.time()-t0)
if __name__=="__main__":
    rng=np.random.default_rng(1); import ipm; A=np.vstack([rng.normal(size=(200,30)),np.eye(30)]); E=rng.normal(size=(4,30)); r=rng.normal(size=4)*.1; ns=ipm.nullspace(E,r)
    P=SDP(ns,[]); R=P.solve(A,gap=1e-9,stop_neg=-9); z,_,_,_=ipm.solve(A,E,r); print("LP agreement",R["z"],R["bound"],z,R["it"]); assert abs(R["z"]-z)<1e-6
    n=6; I,J=np.meshgrid(range(n),range(n)); I,J=I.ravel(),J.ravel(); co=[];a=[];b=[];ii=[]
    for i in range(30): X=rng.normal(size=(n,n)); X=X+X.T; a+=list(I);b+=list(J);co+=list(X[I,J]);ii+=[i]*n*n
    bl=[(n,np.array(a),np.array(b),np.array(co),np.array(ii),np.ones(n))]; P=SDP(ns,bl,sb=1.); R=P.solve(A,gap=1e-9,stop_neg=-9); print("SDP",R["z"],R["bound"],R["it"],"expected -0.0643721848"); assert abs(R["z"]+0.0643721848)<1e-6
