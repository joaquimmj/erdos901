"""Every row and every moment matrix evaluated on real hypergraphs.  test_real.py n [seed] [mode: cover|control] [set]
cover   : the 51-edge non-2-colourable 5-graph on 17 vertices, padded (n>=22: extra edges until all pairs are covered): all must be >= 0
control : a random 2-colourable 5-graph with 12 edges : some must be negative"""
import sys, os, random, itertools as it, numpy as np
import four as f, run
from collections import Counter
def hyper(n,seed,control):
    r=random.Random(seed); H=[frozenset(map(int,l.split())) for l in open(f.here+'/../../constructions/aht51.txt') if l.strip() and l[0].isdigit()]; assert len(set(H))==51
    if control:
        H=set()
        while len(H)<12:
            e=frozenset(r.sample(range(n),5))
            if 0<sum(x<n//2 for x in e)<5: H.add(e)
        return list(H)
    q=list(range(n)); r.shuffle(q)
    for _ in range(seed%4*3):
        e=frozenset(r.sample(range(n),5))
        if e not in H: H.append(e)
    if n>=22:
        left={p for p in it.combinations(range(n),2) if not any(set(p)<=e for e in H)}
        while left:
            b=max((frozenset(list(r.choice(sorted(left)))+r.sample(range(n),3)) for _ in range(300)),key=lambda e:(len(e)==5)*sum(p in left for p in it.combinations(sorted(e),2)))
            if len(b)==5 and b not in H: H.append(b); left-=set(it.combinations(sorted(b),2))
    return H
def dist(O,H):
    """y = distribution of the type of four random distinct edges"""
    A=np.zeros((len(H),O.n),dtype=np.int64)
    for i,e in enumerate(H): A[i,list(e)]=1
    base=np.array([6**(15-j) if j else 0 for j in range(16)],dtype=np.int64); idx={}; T=np.c_[np.zeros(O.nt,int),O.types]; code=T@base; m=len(H); y=np.zeros(O.nt); I=np.array(list(it.combinations(range(m),4)))
    for a in range(0,len(I),200000):
        q=I[a:a+200000]; M=A[q[:,0]]+2*A[q[:,1]]+4*A[q[:,2]]+8*A[q[:,3]]; G=np.stack([(M==j).sum(1) for j in range(16)],1); can=np.max([G[:,p]@base for p in f.PM],axis=0); o=np.argsort(code); y+=np.bincount(o[np.searchsorted(code[o],can)],minlength=O.nt)
    return y/y.sum()
if __name__=='__main__':
    n=int(sys.argv[1]); seed=int((sys.argv+['0'])[2]) if len(sys.argv)>2 else 0; control='control' in sys.argv; S=[a for a in sys.argv[2:] if a in run.SETS] or ['all']
    H=hyper(n,seed,control); K=float(len(H)); M=run.Model(n,run.SETS[S[0]]); M.build(K); y=dist(M.O,H); bad=Counter(); tot=Counter(); worst=0
    rnd=random.Random(1)
    for p in M.paths:      # shortest paths against the true distribution, and random keys
        b,ks=p.separate(y,1e9,40); tot['path']+=len(ks)
        for k in ks: v=p.row(k[2:6],k[6:]); q=v@y[p.cols]/np.abs(v).max(); bad['path']+=q<-1e-12; worst=min(worst,q)
    for l in M.L:
        r=l.R@y[l.cols]
        for k,x in zip(l.keyf,r): tot[k[0]]+=1; bad[k[0]]+=x<-1e-12
        worst=min(worst,r.min() if len(r) else 0)
    for b in M.B:
        e=np.linalg.eigvalsh(np.tensordot(y[b.cols],b.T/np.abs(b.T).max(),1)); g=b.tag[0]+('+' if b.tag[0] in('lr','gr') and sum(b.tag[3:])>0 else ''); tot[g]+=1; bad[g]+=e[0]<-1e-11; worst=min(worst,e[0])
    print(f'n={n} m={len(H)} {"control" if control else "cover"} seed={seed} worst={worst:.2e} tested={dict(tot)} negative={dict(+bad)}',flush=True)
