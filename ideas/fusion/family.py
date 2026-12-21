"""Local all-blue-edge inequalities as cones, for the root at any position p (freeze and extension of ../local_ineq/blocks.py).

Greedy colouring along an order: red unless the vertex completes a red edge.  No edge is red, so if H is not 2-colourable some edge g is
all blue, and every vertex u of g is the last vertex of an edge whose other vertices are red, hence which avoids the rest of g.
Pivot i = position of the first vertex of g.  At the pivot: a = #edges last at i, b = #edges first at i, a+b <= degree <= D.
For g first at i with second vertex at q (third at r):  m = #edges last at q avoiding i,  p = #edges last at r avoiding i and q.
g all blue => a>=1, m>=1 (p>=1).  Polynomials phi_c (degree 2 in a,b,m,p; one per class c of (q,r)) and psi (degree 3 in a,b) with
     psi(a,b) + sum_{g first at i} phi_{c(g)}(a,b,m_g,p_g) >= 1[a>=1 and some g first at i has m_g>=1 (p_g>=1)]
at all integer points give, summed over i and averaged over the orders, a linear inequality >= 1 on the rooted triple counts.
Pointwise form with the auxiliary numbers mu,nu,mu0 (minima of phi over all / good / other states of g):
  a=0 : psi+b*mu>=0 ;  a>=1 : psi+b*mu0>=0 , psi+(b-1)*mu+nu>=1 , nu>=mu , mu0>=mu.
Block = (A, lo, C): z=(phi,psi,aux) is valid iff A z >= lo ; value of the inequality at (n_a,T_a) = z.C.(n_a,T_a)."""
import numpy as np
from itertools import product, combinations_with_replacement as cwr
from scipy.sparse import csr_matrix, coo_matrix
KIND={"a":"A","b":"B","m":"M","p":"P","l":"L"}
def monos(vs,deg): return [tuple(c) for k in range(deg+1) for c in cwr(vs,k)]
def classes(n,v,i,third,merge):
    """groups of (q,) or (q,r) sharing one polynomial"""
    if not third:
        Q=[(q,) for q in range(i+1,v-n+2)]; return [[x] for x in Q] if merge==0 else [Q[k:k+merge] for k in range(0,len(Q),merge)]
    d={}
    for q in range(i+1,v-n+2):
        for r in range(q+1,v-n+3): d.setdefault((q,min(r-q,merge) if merge else r-q),[]).append((q,r))
    return list(d.values())
def ustates(D,gv,full=True):
    if full or len(gv)==1: r=range(D)
    else: r=sorted({0,1,2,3,5,D-1}&set(range(D)))   # relaxation of the validity (weaker cone, checked afterwards)
    return [u for u in product(r,repeat=len(gv))]
def local_matrix(D,nc,gv,U):
    """A z >= lo ; columns: phi (ng*nc), psi (10), mu, nu, mu0 ; column scaling D^degree"""
    pm=monos("ab",3); gm=monos("ab"+gv,2); ng=len(gm); S=[(a,b) for a in range(D+1) for b in range(D+1-a)]; Sb=[s for s in S if s[1]]; Sa=[s for s in Sb if s[0]]
    o1=ng*nc; o2=o1+len(pm); mu={s:o2+k for k,s in enumerate(Sb)}; nu={s:o2+len(Sb)+k for k,s in enumerate(Sa)}; m0={s:o2+len(Sb)+len(Sa)+k for k,s in enumerate(Sa)}; nz=o2+len(Sb)+2*len(Sa)
    Ua=np.array(U,float); good=(Ua>=1).all(1); r=[];c=[];x=[];lo=[]; nr=0
    ev=lambda mono,d: np.prod([d[k]/D for k in mono],axis=0) if mono else 1.
    pt=np.array([(a,b)+u for a,b in Sb for u in U],float); d=dict(zip("ab"+gv,pt.T)); V=np.array([np.broadcast_to(ev(m,d),len(pt)) for m in gm]).T; tgt=np.array([mu[a,b] if a==0 else nu[a,b] if g else m0[a,b] for a,b in Sb for g in good]); m=len(pt)
    for k in range(nc):
        r.append(np.repeat(np.arange(m)+nr,ng)); c.append(np.tile(np.arange(ng)+k*ng,m)); x.append(V.ravel()); r.append(np.arange(m)+nr); c.append(tgt); x.append(-np.ones(m)); nr+=m; lo.append(np.zeros(m))
    def row(it,b):
        nonlocal nr
        r.append(np.full(len(it),nr)); c.append(np.array([j for j,_ in it])); x.append(np.array([float(y) for _,y in it])); lo.append(np.array([float(b)])); nr+=1
    for s in S:
        a,b=s; ps=[(o1+e,ev(mo,dict(a=a,b=b))) for e,mo in enumerate(pm)]
        if b==0: row(ps,0)
        elif a==0: row(ps+[(mu[s],b)],0)
        else: row(ps+[(m0[s],b)],0); row(ps+[(mu[s],b-1),(nu[s],1)],1); row([(nu[s],1),(mu[s],-1)],0); row([(m0[s],1),(mu[s],-1)],0)
    A=coo_matrix((np.concatenate(x),(np.concatenate(r),np.concatenate(c))),shape=(nr,nz)).tocsr(); A.eliminate_zeros(); return A,np.concatenate(lo)
def moments(P,v,gv,merge,pivots=None):
    """per pivot i: (number of classes, C with rows phi, psi) before the column scaling"""
    n=P.n; pm=monos("ab",3); gm=monos("ab"+gv,2); third="p" in gv; qs=[]; out=[]
    for i in (pivots if pivots is not None else range(1,v-n+1)):         # an edge last at i and an edge first at i
        if i<n-1: continue
        cl=classes(n,v,i,third,merge)
        for mo in pm[1:]:
            k=[KIND[x] for x in mo]; k=k*3 if len(k)==1 else [k[0],k[1],k[1]] if len(k)==2 else k; qs.append(((i,),tuple(k),("ggg","gee","all")[len(mo)-1]))
        for mo in gm:
            k=[KIND[x] for x in mo]; f=("ggg","gee","all")[len(mo)]; k=["G","G"] if not k else k*2 if len(k)==1 else k
            for cc in cl:
                for sp in cc: qs.append(((i,)+sp,tuple(["G"]+k),f))
        out.append((i,cl))
    R=P.run(qs); j=0; res=[]
    for i,cl in out:
        ng=len(gm); C=np.zeros((ng*len(cl)+len(pm),R.shape[1])); o=ng*len(cl); C[o,0]=1.
        for e in range(1,len(pm)): C[o+e]=R[j]; j+=1
        for e in range(ng):
            for c,cc in enumerate(cl): C[ng*c+e]=R[j:j+len(cc)].sum(0); j+=len(cc)
        res.append((i,len(cl),C))
    return res
_mat={}
def family(P,v,D,a0,gv="m",merge=0,full=True):
    """blocks (A, lo, C) for all pivots; root at position P.p with degree a0; a+b<=D (a+b<=a0 when the pivot is the root)"""
    U=ustates(D,gv,full); pm=monos("ab",3); gm=monos("ab"+gv,2); bl=[]
    for i,nc,C in moments(P,v,gv,merge):
        if i==P.p: DD=a0; UU=U
        else: DD=D; UU=U
        k=(DD,D,nc,gv,full)
        if k not in _mat: _mat[k]=local_matrix2(DD,D,nc,gv,UU)
        A,lo=_mat[k]; sc=np.r_[np.tile([float(D)**len(m) for m in gm],nc),[float(D)**len(m) for m in pm]]; Cs=np.zeros((A.shape[1],C.shape[1])); Cs[:len(C)]=C/sc[:,None]; bl.append((A,lo,Cs,i))
    return bl
def local_matrix2(DD,D,nc,gv,U):
    """states a+b<=DD but values of the statistics of g up to D-1, scaling by D"""
    if DD==D: return local_matrix(D,nc,gv,U)
    A,lo=local_matrix(D,nc,gv,U); S=[(a,b) for a in range(D+1) for b in range(D+1-a)]; Sb=[s for s in S if s[1]]; Sa=[s for s in Sb if s[0]]; m=len(Sb)*len(U)*nc
    keep=[a+b<=DD for a,b in Sb for _ in U]*nc
    for a,b in S: keep+=[a+b<=DD]*(1 if b==0 or a==0 else 4)
    keep=np.array(keep); assert len(keep)==len(lo); return A[keep],lo[keep]
