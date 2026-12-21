"""sdpb.py: max z  s.t.  A x >= z,  M_b(x) >= z D_b (PSD),  E x = r.   Barrier path following in x-space (dimension about 1000).
Always strictly feasible for z very negative.  Dual bound from the Newton step: z* <= bound; bound < 0 proves infeasibility (up to rounding)."""
import numpy as np, scipy.linalg as sl, time
np.seterr(all="ignore")
class SDP:
    def __init__(s,ns,blocks):       # blocks: list of (n, A, B, coef, i, scale vector d) in the scaled variables x
        s.x0,s.Q=ns; s.d=s.Q.shape[1]; s.bl=[]
        for n,A,B,co,i,d in blocks:
            iu=np.triu_indices(n); pos=np.zeros((n,n),int); pos[iu]=np.arange(len(iu[0])); pos=np.maximum(pos,pos.T); w=co/(d[A]*d[B])*np.where(A==B,1.,.5); from scipy.sparse import csr_matrix
            F=csr_matrix((w,(pos[A,B],i)),shape=(len(iu[0]),len(s.x0))); s.bl.append((n,iu,F@s.x0,np.asarray(F@s.Q)))      # upper triangle of the symmetrised, scaled matrix
    def mat(s,b,w,z):
        n,iu,f0,F=b; S=np.zeros((n,n)); S[iu]=f0+F@w; S=S+np.triu(S,1).T; S[np.diag_indices(n)]-=z; return S
    def solve(s,A,w=None,mu=None,gap=2e-8,stop_neg=-1e-7,maxit=120,verbose=False,tmax=60):
        AQ=A@s.Q; b0=A@s.x0; m=len(b0); nu=m+sum(b[0] for b in s.bl); t0=time.time(); w=np.zeros(s.d) if w is None else w.copy()
        def zmax(w): return min((AQ@w+b0).min(),min((np.linalg.eigvalsh(s.mat(b,w,0))[0] for b in s.bl),default=np.inf))
        zm=zmax(w); mu=mu or 1e-2; z=zm-max(mu*nu*.5,1e-9); best=np.inf; res=None; e=np.zeros(s.d+1); e[-1]=1; it=0
        def chol(w,z):
            sl_=AQ@w+b0-z
            if sl_.min()<=0: return None
            Ls=[]
            for b in s.bl:
                try: Ls.append(np.linalg.cholesky(s.mat(b,w,z)))
                except np.linalg.LinAlgError: return None
            return sl_,Ls
        def phi(st,z,mu): return -z/mu-np.log(st[0]).sum()-sum(2*np.log(np.diag(L)).sum() for L in st[1])
        st=chol(w,z)
        while it<maxit and time.time()-t0<tmax:
            it+=1; si=1/st[0]; G=np.c_[AQ*si[:,None],-si]; g=G.sum(0); tr=[]; stk=[G]
            for (n,iu,f0,F),L in zip(s.bl,st[1]):
                Li=sl.solve_triangular(L,np.eye(n),lower=True); X=np.zeros((n,n,s.d)); X[iu]=F; X[iu[1],iu[0]]=F; X=np.tensordot(Li,X,(1,0)); X=np.tensordot(Li,X,(1,1))      # (n,n,d): Li M_i Li^T
                sc=np.where(iu[0]==iu[1],1.,2**.5); V=np.c_[X[iu]*sc[:,None],-(Li@Li.T)[iu]*sc]; stk.append(V); dg=np.where(iu[0]==iu[1],1.,0.); g+=dg@V; tr.append((Li,V,sc))
            S_=np.vstack(stk); H=S_.T@S_; H[np.diag_indices_from(H)]*=1+1e-13
            try: cf=sl.cho_factor(H)
            except Exception: H[np.diag_indices_from(H)]+=1e-9*np.diag(H).max(); cf=sl.cho_factor(H)
            u=sl.cho_solve(cf,g); q=sl.cho_solve(cf,e); 
            # Newton step for mu: dw = u + q/mu ; decrement^2 = dw H dw.  pick the smallest mu whose dual point is feasible (gives best bound)
            def dual(mu):
                dw=u+q/mu; r=G@dw; y=mu*si*(1-r); ok=r.max()<1; Ys=[]
                for (n,iu,f0,F),(Li,V,sc) in zip(s.bl,tr):
                    R=np.zeros((n,n)); R[iu]=(V@dw)/sc; R=R+np.triu(R,1).T; I=np.eye(n)-R; ok=ok and np.linalg.eigvalsh(I)[0]>0; Ys.append((Li,I))
                return ok,y,Ys
            dn=lambda mu: np.sqrt(max((u+q/mu)@H@(u+q/mu),0))
            for mt in (mu*.05,mu*.1,mu*.2,mu*.4,mu*.7,mu):
                ok,y,Ys=dual(mt)
                if ok:
                    bd=y@b0; Y=[]
                    for (n,iu,f0,F),(Li,I) in zip(s.bl,Ys): Yb=mt*Li.T@I@Li; Y.append(Yb); bd+=(Yb[iu]*f0*np.where(iu[0]==iu[1],1,2)).sum()
                    if bd<best: best=bd; res=(y,Y)
                    break
            if best<stop_neg or best-zmax(w)<gap: break
            if dn(mu)<.7: mu*=.12
            dw=u+q/mu; al=1.; f0_=phi(st,z,mu); sl0=-(dw@(g+e/mu))
            while al>1e-9:
                n2=chol(w+al*dw[:-1],z+al*dw[-1])
                if n2 is not None and phi(n2,z+al*dw[-1],mu)<=f0_+.05*al*sl0+1e-9*abs(f0_): break
                al*=.6
            w=w+al*dw[:-1]; z=z+al*dw[-1]; st=n2
            if verbose and it%6==0: print(f"   it {it} mu {mu:.1e} z {z:.3e} bound {best:.3e} step {al:.2f} [{time.time()-t0:.0f}s]",flush=True)
        return dict(z=zmax(w),bound=best,w=w,x=s.x0+s.Q@w,dual=res,it=it,mu=mu,t=time.time()-t0)
if __name__=="__main__":
    rng=np.random.default_rng(1); import ipm; A=np.vstack([rng.normal(size=(200,30)),np.eye(30)]); E=rng.normal(size=(4,30)); r=rng.normal(size=4)*.1; ns=ipm.nullspace(E,r)
    P=SDP(ns,[]); R=P.solve(A,gap=1e-9,stop_neg=-9); z,_,_,_=ipm.solve(A,E,r); print("LP agreement",R["z"],R["bound"],z,R["it"]); assert abs(R["z"]-z)<1e-7
    n=6; I,J=np.meshgrid(range(n),range(n)); I,J=I.ravel(),J.ravel(); co=[];a=[];b=[];ii=[]
    for i in range(30): X=rng.normal(size=(n,n)); X=X+X.T; a+=list(I);b+=list(J);co+=list(X[I,J]);ii+=[i]*n*n
    bl=[(n,np.array(a),np.array(b),np.array(co),np.array(ii),np.ones(n))]; P=SDP(ns,bl); R=P.solve(A,gap=1e-9,stop_neg=-9); cuts=[]
    for k in range(200):
        z,x,_,_=ipm.solve(np.vstack([A]+cuts) if cuts else A,E,r); M=sum(x[i]*np.array(co[i*36:(i+1)*36]).reshape(n,n) for i in range(30)); w,U=np.linalg.eigh(M)
        if w[0]>z-1e-8: break
        for q in range(n):
            if w[q]<z: cuts.append(np.array([[U[:,q]@np.array(co[i*36:(i+1)*36]).reshape(n,n)@U[:,q] for i in range(30)]]))
    print("SDP agreement",R["z"],R["bound"],"cutting planes",z,"rounds",k); assert abs(R["z"]-z)<1e-6
