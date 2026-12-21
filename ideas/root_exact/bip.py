"""Block interior point: max t  s.t.  A_i w_i - tau_i t >= 0,  sum_i B_i w_i - beta t = b,  t <= tmax.   Primal slacks stay positive, so the start
(w,t) must satisfy the inequalities strictly; the equalities and the dual may start infeasible.  Dense blocks, Schur complement on (eta,t)."""
import numpy as np, scipy.linalg as sl
def solve(A,B,b,tau,beta,w,t,tmax=1.,tol=1e-8,maxit=100,verb=False,stop=None,mu0=None):
    nb=len(A); q=len(b); m=sum(len(a) for a in A)+1; w=[x.copy() for x in w]; eta=np.zeros(q)
    if mu0 is None: l=[np.full(len(a),1./m) for a in A]; l0=1./m
    else: l=[mu0/np.maximum(a@x-u*t,1e-12) for a,x,u in zip(A,w,tau)]; l0=mu0/(tmax-t)
    al=lambda x,d: min(1.,1./max(1e-300,(-d/x).max())); one=lambda x: np.array([x])
    best=None
    for it in range(maxit):
        z=[a@x-u*t for a,x,u in zip(A,w,tau)]; z0=tmax-t; mu=(sum(x@y for x,y in zip(l,z))+l0*z0)/m
        rd=[a.T@x+c.T@eta for a,x,c in zip(A,l,B)]; rt=1-sum(u@x for u,x in zip(tau,l))-l0-beta@eta; rp=b-sum(c@x for c,x in zip(B,w))+beta*t; dob=l0*tmax-eta@b; rdm=max(np.abs(x).max() for x in rd); res=max(rdm,abs(rt)); rpm=np.abs(rp).max()
        if verb: print(it,"t %.6e dual %.6e mu*m %.1e rd %.1e rt %.1e rp %.1e"%(t,dob,mu*m,rdm,abs(rt),rpm),flush=True)
        if not np.isfinite(t+dob+res): break
        cur=dict(t=t,dual=dob,mum=mu*m,res=res,rp=rpm,w=w,l=l,l0=l0,eta=eta,it=it+1)
        if best is None or (res<1e-7 and rpm<1e-8) or not(best['res']<1e-7 and best['rp']<1e-8): best=cur
        if it>30 and mu*m<1e-3*tol: break
        if res<1e-9 and rpm<1e-9 and mu*m<tol*max(1,10*abs(t)): break
        if stop and res<1e-9 and rpm<1e-10 and (t>stop or t+mu*m<-stop): break
        W=[x/y for x,y in zip(l,z)]; w0=l0/z0; cf=[];V=[]; D=np.zeros((q+1,q+1)); D[:q,q]=D[q,:q]=-beta; D[q,q]=w0+sum(x@(u*u) for x,u in zip(W,tau)); S=D.copy()
        for a,x,c,u in zip(A,W,B,tau):
            Hm=(a*x[:,None]).T@a; tr=np.trace(Hm)/len(Hm); dg=np.sqrt(np.diag(Hm)+1e-14*tr); Hm=Hm/dg/dg[:,None]; reg=1e-14
            while True:
                try: Hm[np.diag_indices(len(Hm))]+=reg; ch=sl.cholesky(Hm,lower=True,check_finite=False); break
                except sl.LinAlgError: reg*=30
            bo=np.c_[c.T,-(a.T@(x*u))]; Y=sl.solve_triangular(ch,bo/dg[:,None],lower=True,check_finite=False); cf.append((ch,dg)); V.append((Y,bo)); S-=Y.T@Y
        S[np.diag_indices(q)]-=1e-15*np.abs(np.diag(S)[:q]).max(); lu=sl.lu_factor(S,check_finite=False)
        hs=lambda i,r: sl.solve_triangular(cf[i][0],sl.solve_triangular(cf[i][0],r/cf[i][1],lower=True,check_finite=False),lower=True,trans=1,check_finite=False)/cf[i][1]
        def kkt(r,g):
            y=[hs(i,r[i]) for i in range(nb)]; e=sl.lu_solve(lu,g-sum(V[i][1].T@y[i] for i in range(nb)),check_finite=False); return [y[i]-hs(i,V[i][1]@e) for i in range(nb)],e
        def step(rc,rc0):
            r=[rd[i]+A[i].T@(rc[i]/z[i]) for i in range(nb)]; g=np.r_[rp,rt-sum(tau[i]@(rc[i]/z[i]) for i in range(nb))-rc0/z0]; dw,e=kkt(r,g)
            for _ in range(2):
                r2=[r[i]-A[i].T@(W[i]*(A[i]@dw[i]))-V[i][1]@e for i in range(nb)]; g2=g-sum(V[i][1].T@dw[i] for i in range(nb))-D@e; d2,e2=kkt(r2,g2); dw=[x+y for x,y in zip(dw,d2)]; e=e+e2
            dt=e[q]; dz=[A[i]@dw[i]-tau[i]*dt for i in range(nb)]; return dw,dt,-e[:q],dz,-dt,[(rc[i]-l[i]*dz[i])/z[i] for i in range(nb)],(rc0+l0*dt)/z0
        dw,dt,de,dz,dz0,dl,dl0=step([-x*y for x,y in zip(l,z)],-l0*z0)
        ap=min(min(al(x,d) for x,d in zip(z,dz)),al(one(z0),one(dz0))); ad=min(min(al(x,d) for x,d in zip(l,dl)),al(one(l0),one(dl0)))
        m2=(sum((x+ap*dx)@(y+ad*dy) for x,dx,y,dy in zip(z,dz,l,dl))+(z0+ap*dz0)*(l0+ad*dl0))/m; sg=min(1.,max((m2/mu)**3,1e-6 if res<1e-6 else 1e-2))
        dw,dt,de,dz,dz0,dl,dl0=step([sg*mu-x*y-dx*dy for x,y,dx,dy in zip(l,z,dl,dz)],sg*mu-l0*z0-dl0*dz0)
        ap=min(1,.995*min(min(al(x,d) for x,d in zip(z,dz)),al(one(z0),one(dz0)))); ad=min(1,.995*min(min(al(x,d) for x,d in zip(l,dl)),al(one(l0),one(dl0))))
        w=[x+ap*d for x,d in zip(w,dw)]; t+=ap*dt; l=[x+ad*d for x,d in zip(l,dl)]; l0+=ad*dl0; eta=eta+ad*de
    return best
