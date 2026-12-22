# pp.py: blocks of the pair-pair moment matrix (SPEC 4.7 pp), split into the isotypic parts by numerical block diagonalisation (one copy of each)
import sys,subprocess,numpy as np; sys.path.insert(0,".")
def raw(M,k):
    """(keys, P, Q, coef, orbit): X[p,q] = sum coef*T[orbit], entries p<=q (off-diagonal ones once)"""
    m,i=M.ot[4]; z=np.c_[np.asarray(m),np.asarray(i)].astype(np.int32); o=subprocess.run(["./pp"],input=np.array([k,len(z)],np.int32).tobytes()+z.tobytes(),capture_output=True,check=True).stdout
    d=np.frombuffer(o,np.dtype([("p","i4"),("q","i4"),("i","i4"),("z","i4"),("c","f8")])); key=np.unique(np.r_[d["p"],d["q"]]); return key,np.searchsorted(key,d["p"]),np.searchsorted(key,d["q"]),d["c"].copy(),d["i"].copy()
def mat(r,T):
    key,P,Q,c,i=r; n=len(key); X=np.bincount(P*n+Q,c*T[i],n*n).reshape(n,n); return X+np.triu(X,1).T
def split(r,T0,M,seed=1,tol=1e-9):
    """list of (n_keys x d) matrices V: V^T X V for one copy of every isotypic part, normalised to the identity at T0"""
    n=len(r[0]); X0=mat(r,T0); d=np.sqrt(np.diag(X0)); l,U=np.linalg.eigh(X0/d/d[:,None]); g=l>tol; W=(U[:,g]/np.sqrt(l[g]))/d[:,None]; rng=np.random.default_rng(seed); import ipm; q0,Q0=ipm.nullspace(M.E,M.rhs)
    f=lambda w: W.T@mat(r,(Q0@w)*M.col)@W; R1,R2=[f(Q0.T@(T0/M.col*rng.uniform(-1,1,len(T0)))) for _ in (0,1)]; R1/=np.abs(R1).max(); R2/=np.abs(R2).max()
    e,Q=np.linalg.eigh(R1); cut=np.r_[0,np.nonzero(np.diff(e)>1e-8)[0]+1,len(e)]; E=[Q[:,a:b] for a,b in zip(cut[:-1],cut[1:])]; left=set(range(len(E))); out=[]
    while left:
        a=min(left); u=E[a]@rng.normal(size=E[a].shape[1]); u/=np.linalg.norm(u); B=[u]; mem=[a]
        for b in sorted(left-{a}):
            w=E[b]@(E[b].T@(R2@u)); s=np.linalg.norm(w)
            if s>1e-7: B.append(w/s); mem.append(b)
        left-=set(mem); assert len({E[b].shape[1] for b in mem})==1,"multiplicities differ"; out.append((E[a].shape[1],W@np.array(B).T))
    return out
def proj(r,V,N):
    """dense coefficients: (d(d+1)/2) x N matrix of V^T X_i V"""
    from scipy.sparse import coo_matrix
    key,P,Q,c,i=r; n=len(key); d=V.shape[1]; iu=np.triu_indices(d); off=P!=Q; S=coo_matrix((np.r_[c,c[off]],(np.r_[P,Q[off]]*N+np.r_[i,i[off]],np.r_[Q,P[off]])),shape=(n*N,n)).tocsr(); Y=(S@V).reshape(n,N,d)      # Y[p,i,b]
    Z=np.einsum("pa,pib->abi",V,Y,optimize=True); return iu,Z[iu]
def newblocks(M,T0,kmax):
    out=[]; VS=[]
    r=raw(M,kmax)
    for c,V in split(r,T0,M):
        VS.append(V); d=V.shape[1]; iu,Z=proj(r,V,M.N); X0=np.zeros((d,d)); X0[iu]=Z@T0; X0=X0+np.triu(X0,1).T; assert np.abs(X0-np.eye(d)).max()<1e-6
        p,i=np.nonzero(np.abs(Z)*T0[None]>1e-13); out.append((("pp",kmax,c,d),np.arange(d),iu[0][p],iu[1][p],Z[p,i]*np.where(iu[0][p]==iu[1][p],1.,2.),i))
    return out,r[0],VS
