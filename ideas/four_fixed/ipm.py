"""min theta s.t. p in the simplex, A p >= -theta (rows scaled to max 1), M_b(p) >= -theta I.  Barrier method, dense Newton.
theta > 0 means that no distribution satisfies the rows: every hypergraph with these parameters is excluded (floating point)."""
import numpy as np, scipy.linalg as sl, time
from fam import tri
class IPM:
    def __init__(s,A,blocks,T):
        s.A=A; s.T=T; s.B=[]
        for M in blocks:
            m=int((np.sqrt(8*len(M)+1)-1)/2); a,b=tri(m); s.B.append((m,a,b,M,np.where(a==b,1.,np.sqrt(2))))
    def mats(s,p,th):
        out=[]
        for m,a,b,M,_ in s.B: Z=np.zeros((m,m)); z=M@p; Z[a,b]=z; Z[b,a]=z; Z[range(m),range(m)]+=th; out.append(Z)
        return out
    def f(s,p,th,mu):
        r=s.A@p+th
        if p.min()<=0 or r.min()<=0: return np.inf,None
        val=th-mu*(np.log(p).sum()+np.log(r).sum()); L=[]
        for Z in s.mats(p,th):
            try: C=np.linalg.cholesky(Z)
            except np.linalg.LinAlgError: return np.inf,None
            val-=2*mu*np.log(np.diag(C)).sum(); L.append(C)
        return val,L
    def solve(s,verb=True,tl=1e9,mu=None,stop=True,gap=1e-7,fac=0.15,pos=1e-9):
        t0=time.time(); T=s.T; p=np.full(T,1./T); th=1+max(0,-(s.A@p).min(),*[-np.linalg.eigvalsh(Z)[0] for Z in s.mats(p,0)]); nu=T+len(s.A)+sum(b[0] for b in s.B); mu=mu or th/nu; best=-np.inf; res=None
        it=0
        while time.time()-t0<tl:
            it+=1; val,L=s.f(p,th,mu); r=s.A@p+th; g=np.zeros(T+1); Hs=np.zeros((T+1,T+1)); g[:T]=-1/p; Hs[range(T),range(T)]=1/p**2; g[T]=0
            W=np.c_[s.A,np.ones(len(s.A))]/r[:,None]; g-=W.sum(0); Hs+=W.T@W
            for (m,a,b,M,w2),C in zip(s.B,L):
                Ci=sl.solve_triangular(C,np.eye(m),lower=True); F=np.empty((T+1,m,m)); X=M.T; F[:T][:,a,b]=X; F[:T][:,b,a]=X; F[T]=np.eye(m)
                G=np.matmul(np.matmul(Ci,F),Ci.T); V=G[:,a,b]*w2; g-=np.trace(G,axis1=1,axis2=2); Hs+=V@V.T
            g*=mu; g[T]+=1; Hs*=mu; Hs[range(T+1),range(T+1)]*=1+1e-13; e=np.r_[np.ones(T),0]
            try: c=sl.cho_factor(Hs)
            except Exception as ex: print("chol",ex); break
            x=sl.cho_solve(c,np.c_[-g,e]); nuq=(e@x[:,0])/(e@x[:,1]); d=x[:,0]-nuq*x[:,1]; dec=np.sqrt(max(0,d@(Hs@d))/mu)
            # corrected multipliers: lam = mu/r (1 - dr/r), X = mu Z^-1 (Z-dZ) Z^-1 ; score = -(A'lam + <X,M>)
            lam=mu/r*(1-(s.A@d[:T]+d[T])/r); ok=lam.min()>=0; sc=s.A.T@lam; tot=lam.sum(); Xs=[]
            for (m,a,b,M,w2),C in zip(s.B,L):
                z=M@d[:T]; D=np.zeros((m,m)); D[a,b]=z; D[b,a]=z; D+=d[T]*np.eye(m); Ci=sl.solve_triangular(C,np.eye(m),lower=True); G=np.eye(m)-Ci@D@Ci.T; ok&=np.linalg.eigvalsh(G)[0]>=0; X=mu*Ci.T@G@Ci; Xs.append(X); tot+=np.trace(X); sc+=M.T@(X[a,b]*np.where(a==b,1,2))
            lb=-sc.max()/tot
            if ok and lb>best: best=lb; res=(lam/tot,[X/tot for X in Xs],p.copy())
            if verb: print(f"  it {it} mu {mu:.1e} th {th:.3e} lb {lb:.3e} ok {ok} dec {dec:.2f} {time.time()-t0:.0f}s",flush=True)
            if stop and best>pos: return best,th,res
            if th<-1e-7 and stop: return best,th,res
            if th-best<gap: return best,th,res
            st=1.
            while True:
                nv,_=s.f(p+st*d[:T],th+st*d[T],mu)
                if nv<=val+1e-4*st*(g@d)+1e-15: break
                st*=0.6
                if st<1e-10: return best,th,(res or (lam/tot,Xs,p))
            p=p+st*d[:T]; p/=p.sum(); th+=st*d[T]
            if dec<0.7: mu*=fac
            elif dec<1.5: mu*=0.4
        return best,th,res
