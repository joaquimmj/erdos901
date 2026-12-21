"""Dense interior point for  max t : R y + r0 >= t (rows scaled), E y + e0 = 0, t <= 1.   t* < 0  <=>  infeasible system."""
import numpy as np, scipy.linalg as sl, time
class Margin:
    def __init__(s,E,sv):
        """E: equalities [e0|coef] ; sv: scale of the unknowns.  Eliminates the equalities once."""
        A=E[:,1:]*sv; b=-E[:,0]; nr=np.linalg.norm(A,axis=1); A=A/nr[:,None]; b=b/nr
        U,S,Vt=np.linalg.svd(A,full_matrices=True); r=(S>1e-9*S[0]).sum(); s.y0=Vt[:r].T@((U[:,:r].T@b)/S[:r]); s.Z=Vt[r:].T; s.sv=sv; s.A=np.zeros((0,s.Z.shape[1]+1)); s.b=np.zeros(0); s.res=np.abs(A@s.y0-b).max()
        assert s.res<1e-7,s.res
    def add(s,R):
        a=R[:,1:]*s.sv; b=R[:,0]+a@s.y0; a=a@s.Z; om=np.maximum(np.abs(R[:,1:]*s.sv).max(1),np.abs(R[:,0])); sc=np.abs(a).max(1); z=sc<=1e-9*om     # rows that vanish on the equalities are constants
        assert (b[z]>=-1e-9*om[z]).all(),"constant row < 0 : infeasible by the equalities alone"
        s.keep=np.r_[getattr(s,"keep",np.zeros(0,int)),s.nadd+np.where(~z)[0]] if hasattr(s,"nadd") else np.where(~z)[0]; s.nadd=getattr(s,"nadd",0)+len(R); a,b,sc=a[~z],b[~z],sc[~z]; s.A=np.vstack([s.A,np.c_[a/sc[:,None],-np.ones(len(a))]]); s.b=np.r_[s.b,b/sc]; s.sc=np.r_[getattr(s,"sc",np.zeros(0)),sc]
    def solve(s,tol=1e-7,maxit=80,stop=None,verb=False):
        """returns t_primal, t_dual (upper bound), y, lam.  stop: early exit once sign of t* is known"""
        A=np.vstack([s.A,np.r_[np.zeros(s.Z.shape[1]),-1.][None]]); b=np.r_[s.b,1.]; m,n=A.shape; c=np.zeros(n); c[-1]=-1.     # min c x, Ax+b>=0
        x=np.zeros(n); x[-1]=min(b.min(),1)-1.; z=A@x+b; l=np.full(m,1./m)*1.; 
        for it in range(maxit):
            z=A@x+b; rd=A.T@l-c; mu=l@z/m; tp=x[-1]
            if verb: print(it,"t %.3e mu*m %.2e rd %.1e"%(tp,mu*m,np.abs(rd).max()),flush=True)
            if np.abs(rd).max()<1e-9 and mu*m<tol*max(1,abs(tp)*10): break
            if stop and np.abs(rd).max()<1e-9 and (tp>stop or tp+mu*m<-stop): break
            w=l/z; G=(A*w[:,None]).T@A; G[np.diag_indices(n)]+=1e-13*np.trace(G)/n
            try: cf=sl.cho_factor(G,check_finite=False)
            except sl.LinAlgError: G[np.diag_indices(n)]+=1e-9*np.trace(G)/n; cf=sl.cho_factor(G,check_finite=False)
            def step(rc):       # l*dz+z*dl=rc ; dz=A dx ; A^T dl=-rd
                q=rd+A.T@(rc/z); dx=sl.cho_solve(cf,q,check_finite=False); r=q-(A.T@(w*(A@dx))); dx+=sl.cho_solve(cf,r,check_finite=False); dz=A@dx; return dx,dz,(rc-l*dz)/z
            al=lambda v,d: min(1.,1./max(1e-300,(-d/v).max()))
            dx,dz,dl=step(-l*z); ap,ad=al(z,dz),al(l,dl); m2=(z+ap*dz)@(l+ad*dl)/m; sg=(m2/mu)**3
            dx,dz,dl=step(sg*mu-l*z-dz*dl); ap,ad=.995*al(z,dz),.995*al(l,dl); x=x+min(1,ap)*dx; l=l+min(1,ad)*dl
        s.it=it+1; y=(s.y0+s.Z@x[:-1])*s.sv
        return x[-1],x[-1]+mu*m,y,l[:-1]/s.sc
def scale(R):
    a=np.abs(R[:,1:]); mx=a.max(0); return 1/np.where(mx>0,mx,1)
