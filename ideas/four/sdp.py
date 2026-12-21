"""Primal-dual interior point (HKM direction, predictor-corrector) for
      max t :  y >= 0, sum y = 1,  R y >= t (rows scaled to max |coef| = 1),  sum_k y_k M_k - t I psd (blocks scaled).
t* < 0  <=>  the system {R y >= 0, M(y) psd} has no solution (floating evidence; the multipliers give a certificate)."""
import numpy as np, scipy.linalg as sl, time
class Prob:
    def __init__(s,nt,lins,blocks):
        s.nt=nt; s.L=lins; s.B=blocks; s.sc=[]; s.V=[]; s.N=[]
        for b in blocks:
            d=np.abs(np.einsum('kii->ki',b.T)).max(0); d=1/np.sqrt(np.maximum(d,1e-12*max(d.max(),1e-300))); T=b.T*d[None,:,None]*d[None,None,:]; m=np.abs(T).max(); s.sc.append((d,m)); N=len(d); s.N.append(N)
            A=np.zeros((nt+1,N,N)); A[b.cols]=T/m; A[nt]=-np.eye(N); s.V.append(A)
        s.iu=[np.triu_indices(N) for N in s.N]; s.F=np.hstack([A[:,i,j]*np.where(i==j,1.,2.) for A,(i,j) in zip(s.V,s.iu)]) if blocks else np.zeros((nt+1,0))
        s.off=np.cumsum([0]+[len(i[0]) for i in s.iu])
    def solve(s,tol=1e-8,maxit=60,verb=False,stop=None):
        nt=s.nt; n=nt+1; y=np.full(nt,1./nt); S=[np.tensordot(y,A[:nt],1) for A in s.V]; Ly=[l.R@y[l.cols] for l in s.L]
        lo=min([np.linalg.eigvalsh(q)[0] for q in S]+[l.min() for l in Ly if len(l)]+[0]); t=lo-max(.02,abs(lo))
        m=nt+sum(len(l) for l in Ly)+sum(s.N); x=np.r_[y,t]; nu=0.; ey=np.r_[np.ones(nt),0.]; et=np.r_[np.zeros(nt),1.]
        z=[l-t for l in Ly]; S=[q-t*np.eye(len(q)) for q in S]; Si=[np.linalg.inv(q) for q in S]; mu=1/(sum((1/a).sum() for a in z)+sum(np.trace(q) for q in Si)); my=mu/y; lam=[mu/a for a in z]; Z=[mu*(q+q.T)/2 for q in Si]; T0=time.time(); best=1e9
        for itn in range(maxit):
            y,t=x[:nt],x[nt]; mu=(my@y+sum(a@b for a,b in zip(lam,z))+sum(np.sum(a*b) for a,b in zip(Z,S)))/m
            # rigorous (up to rounding) upper bound from the current multipliers
            g=np.zeros(nt); tr=0.
            for l,a in zip(s.L,lam): g[l.cols]+=a@l.R; tr+=a.sum()
            if s.B: q=np.concatenate([a[i] for a,i in zip(Z,s.iu)]); g+=s.F[:nt]@q; tr+=sum(np.trace(a) for a in Z)
            ub=g.max()/tr; best=min(best,ub); rd=abs(tr-1)+np.abs(g+my-nu*tr).max()
            if verb: print(f'{itn:3d} t={t:.4e} ub={ub:.4e} mu*m={mu*m:.1e} rd={rd:.1e} {time.time()-T0:.0f}s',flush=True)
            if ub-t<tol+1e-4*abs(t) or stop and (t>stop or ub<-stop): break
            H=np.zeros((n,n)); H[np.arange(nt),np.arange(nt)]+=my/y; W=[a/b for a,b in zip(lam,z)]
            for l,w in zip(s.L,W):
                if len(w): G=l.R.T@(l.R*w[:,None]); H[np.ix_(l.cols,l.cols)]+=G; h=w@l.R; H[l.cols,nt]-=h; H[nt,l.cols]-=h; H[nt,nt]+=w.sum()
            Si=[]; Q=[]
            for A,a,b,i in zip(s.V,Z,S,s.iu):
                c=sl.cho_factor(b,lower=True); si=sl.cho_solve(c,np.eye(len(b))); Si.append(si); U=np.matmul(np.matmul(a,A),si); Q.append(((U+U.transpose(0,2,1))/2)[:,i[0],i[1]])
            if s.B: H+=s.F@np.hstack(Q).T
            H=(H+H.T)/2; dg=np.sqrt(np.diag(H)); Hs=H/dg[:,None]/dg[None,:]
            for rg in (1e-15,1e-13,1e-11,1e-9,1e-7):
                try: cf=sl.cho_factor(Hs+rg*np.eye(n)); break
                except sl.LinAlgError: pass
            def sol(r):
                r=r/dg; u=sl.cho_solve(cf,r); u+=sl.cho_solve(cf,r-Hs@u); return u/dg
            he=sol(ey)
            def step(sig,cor):
                r=et-nu*ey; r[:nt]+=sig*mu/y-(cor[0] if cor else 0)
                for k,(l,a) in enumerate(zip(s.L,z)): v=sig*mu/a-(cor[1][k] if cor else 0); r[l.cols]+=v@l.R; r[nt]-=v.sum()
                if s.B: r+=s.F@np.concatenate([(sig*mu*si-(cor[2][k] if cor else 0))[i] for k,(si,i) in enumerate(zip(Si,s.iu))])
                hr=sol(r); dnu=(ey@hr-(1-x[:nt].sum()))/(ey@he); dx=hr-dnu*he; dy,dt=dx[:nt],dx[nt]
                dmy=sig*mu/y-my-my*dy/y-(cor[0] if cor else 0); dz=[l.R@dy[l.cols]-dt for l in s.L]; dl=[sig*mu/a-b-b*c/a-(cor[1][k] if cor else 0) for k,(a,b,c) in enumerate(zip(z,lam,dz))]
                dS=[np.tensordot(dx,A,1) for A in s.V]; dZ=[]
                for k,(si,a,d) in enumerate(zip(Si,Z,dS)): u=a@d@si; dZ.append(sig*mu*si-a-(u+u.T)/2-(cor[2][k] if cor else 0))
                return dx,dnu,dmy,dz,dl,dS,dZ
            def al(v,d): 
                q=(-d/v).max() if len(v) else 0; return 1/q if q>1e-300 else 1e9
            LS=[sl.cholesky(b,lower=True) for b in S]; LZ=[]
            for a in Z:
                try: LZ.append(sl.cholesky(a,lower=True))
                except sl.LinAlgError: LZ.append(sl.cholesky(a+1e-14*np.trace(a)*np.eye(len(a)),lower=True))
            def am(L_,d):
                u=sl.solve_triangular(L_,d,lower=True,check_finite=False); u=sl.solve_triangular(L_,u.T,lower=True,check_finite=False); e=np.linalg.eigvalsh((u+u.T)/2)[0]; return 1/-e if e<-1e-300 else 1e9
            def lens(d):
                dx,dnu,dmy,dz,dl,dS,dZ=d; ap=min([al(x[:nt],dx[:nt])]+[al(a,b) for a,b in zip(z,dz)]+[am(a,b) for a,b in zip(LS,dS)]); ad=min([al(my,dmy)]+[al(a,b) for a,b in zip(lam,dl)]+[am(a,b) for a,b in zip(LZ,dZ)]); return ap,ad
            d=step(0.,None); ap,ad=(min(1,v) for v in lens(d)); dx,_,dmy,dz,dl,dS,dZ=d
            mu2=((y+ap*dx[:nt])@(my+ad*dmy)+sum((a+ap*b)@(c+ad*e) for a,b,c,e in zip(z,dz,lam,dl))+sum(np.sum((a+ap*b)*(c+ad*e)) for a,b,c,e in zip(S,dS,Z,dZ)))/m
            sig=min(1,max(1e-6,(mu2/mu)**2)); cor=(dmy*dx[:nt]/y,[a*b/c for a,b,c in zip(dl,dz,z)],[])
            for a,b,si in zip(dZ,dS,Si): u=a@b@si; cor[2].append((u+u.T)/2)
            d=step(sig,cor); ap,ad=(min(1,.95*v) for v in lens(d))
            if min(ap,ad)<1e-6: break
            dx,dnu,dmy,dz,dl,dS,dZ=d; x=x+ap*dx; my=my+ad*dmy; nu+=ad*dnu; z=[a+ap*b for a,b in zip(z,dz)]; lam=[a+ad*b for a,b in zip(lam,dl)]; S=[a+ap*b for a,b in zip(S,dS)]; Z=[a+ad*b for a,b in zip(Z,dZ)]
        s.y,s.t,s.ub,s.lam,s.Z,s.it=x[:nt],x[nt],best,lam,Z,itn+1
        return s.t,s.ub
