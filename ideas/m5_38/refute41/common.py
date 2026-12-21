# independent helpers: own T vector, real LP4 type list (private g4 directory), no authors' test code
import sys,os,itertools,random,numpy as np
R=".."; os.chdir(R+"/refute41/run"); sys.path.insert(0,R)
from lp4 import LP4
pc=np.bitwise_count
def model(v,K): return LP4(v,K,1,3)
def msk(E): return np.array([sum(1<<x for x in e) for e in E],np.int64)
def tvec(M,E):
    """T from all ordered 4-tuples: random 64-bit weight per region code, summed over the vertices"""
    v,K=M.v,len(E); A=np.array([[x in e for x in range(v)] for e in E],int); W=np.random.default_rng(7).integers(0,2**63,16).astype(np.uint64); W[0]=0
    c2=(A[:,None]+2*A[None]).reshape(K*K,v); X=np.stack([c2==i for i in range(4)],2).astype(np.uint64); Y=np.einsum("nxi,ij->nxj",X,W.reshape(4,4).T)
    u,c=np.unique(X.reshape(K*K,-1)@Y.transpose(0,1,2).reshape(K*K,-1).T if False else sum(X[:,x]@Y[:,x].T if False else (W.reshape(4,4).T[c2[:,x]][:,c2[:,x]]) for x in range(v)),return_counts=True)
    cnt=dict(zip(u.tolist(),c.tolist())); m,i=M.ot[4]; h=(m.astype(np.uint64)*W).sum(1); T=np.full(M.N,-1.); seen=0
    assert len(set(h.tolist()))==len(h)
    for a,b in zip(h.tolist(),i):
        z=cnt.get(a,0); seen+=z; assert T[b] in (-1,z); T[b]=z
    assert seen==K**4,(seen,K**4); return T
def rnd(v,K,seed,close=False):
    r=random.Random(seed); S=set()
    if close:   # B0 with many blockers at 0 and at 1, so that N_x>=2 and N_x N_y>=2 happen
        S.add((0,1,2,3,4)); q=list(itertools.combinations(range(5,v),4)); r.shuffle(q)
        for f in q[:4]: S.add((0,)+f)
        for f in q[2:5]: S.add((1,)+f)
    while len(S)<K: S.add(tuple(sorted(r.sample(range(v),5))))
    return sorted(S)
def toft():
    F=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]; E=[f+(7+i,12+i) for f in F for i in range(5)]
    return E+[tuple((7 if s>>i&1 else 12)+i for i in range(5)) for s in range(32) if bin(s).count("1")%2],17
