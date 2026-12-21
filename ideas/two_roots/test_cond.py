#!/usr/bin/env python3
"""Brute-force test of cond.cpp / cond.py.  Usage: test_cond.py n v seed edges(0 = random critical non-2-colourable) px [py]"""
import sys, random, itertools, numpy as np
from collections import Counter
from cond import *
n,v,seed,ne=map(int,sys.argv[1:5]); pos=[int(x) for x in sys.argv[5:]]; nr=len(pos); random.seed(seed); W=v-nr; roots=list(range(W,v)); allE=[frozenset(e) for e in itertools.combinations(range(v),n)]
def col(H): m=[sum(1<<i for i in e) for e in H]; return any(all(0<bin(s&x).count("1")<n for x in m) for s in range(1<<(v-1)))
if ne: H=random.sample(allE,ne)
else:
    H=allE[:]; random.shuffle(H); assert not col(H); i=0
    while i<len(H):
        G=H[:i]+H[i+1:]
        if col(G): i+=1
        else: H=G
K=len(H); deg=[sum(z in e for e in H) for z in range(v)]; D=max(deg); X=frozenset(roots); C=Counter()
if nr==2: from rlp2 import RLP2, can; M=RLP2(n,v,K,deg[W],deg[W+1],sum(X<=e for e in H),D,w=0,d0=0); sh=2
else: from rlp import RLP, can; M=RLP(n,v,K,deg[W],0,False); sh=1
mk=lambda e:sum((z in e)<<j for j,z in enumerate(roots)); T=np.zeros(M.N)
for a,b,c in itertools.product(H,repeat=3):
    A,B,G=a-X,b-X,c-X; i=len(A&B&G); C[((mk(a)<<2*sh)+(mk(b)<<sh)+mk(c),i,len(A&B)-i,len(A&G)-i,len(B&G)-i)]+=1
for t,k in C.items(): T[M.id[can(t)]]=k
Q=Cond(M,pos,D); t1=np.r_[1.,T]; cu=Q.cuts(t1,num=10**6,th=1e9); free=[p for p in range(v) if p not in pos]; at=[0]*v
for z,p in zip(roots,pos): at[z]=p
rnd=random.sample(cu,min(6,len(cu))); acc={}; bad=0; dbad=0; mnc=9.; pairs=[(i,q) for i in range(v) for q in range(i+1,v-n+2)]; phi={}
for V,e,(ps,m0,P) in rnd: assert abs(e@t1-V)<1e-9; b=np.zeros((len(pairs),4,M.N)); Q.init(); lib.cphi(Q.rp[1],m0,int(sum(1<<int(p) for p in P)),b.ctypes.data_as(dp)); phi[P]=b@T/M.cn[m0]; acc[P]=[0,np.zeros((v,5)),np.zeros((len(pairs),4))]
pid={x:j for j,x in enumerate(pairs)}
for pi in itertools.permutations(free):
    for z,p in enumerate(pi): at[z]=p
    S=[tuple(sorted(at[z] for z in e)) for e in H]; hit=[P for P in S if P in acc]
    if not hit: continue
    first={}; last={}; m=np.zeros((v,5)); f=np.zeros((len(pairs),4))
    for e in S: first.setdefault(e[0],[]).append(e); last.setdefault(e[-1],[]).append(e)
    for i in range(v): a,b=len(last.get(i,())),len(first.get(i,())); m[i]=a,b,a*b,a*a,b*b
    for g in S:
        i,q=g[:2]; a,b=len(last.get(i,())),len(first.get(i,())); f[pid[i,q]]+=[1,sum(i not in e for e in last.get(q,())),a,b]
    for P in hit:
        acc[P][0]+=1; acc[P][1]+=m; acc[P][2]+=f
        for i in range(v):
            D_,c=Q.kind(i,int(i in P),sum(p<i for p in P)); a,b=m[i,0],m[i,1]; dbad+=not(a+b<=D_ and (c!=1 or b>=1) and (c!=2 or a>=1))
err=0; e2=0
for V,e,(ps,m0,P) in rnd:
    k,mm,ff=acc[P]; G=[g for g in Q.G if g[0]==m0][0]; R=G[1]
    if not k: continue
    for i in range(v): err=max(err,np.abs(R[i,int(i in P),sum(p<i for p in P)]@T/M.cn[m0]-mm[i]/k).max())
    e2=max(e2,np.abs(phi[P]-ff/k).max())
print(f"n={n} v={v} K={K} roots {pos} D={D} colourable={col(H)} patterns {len(cu)} tested {len(rnd)} | moment error psi {err:.1e} phi {e2:.1e} domain violations {dbad} | least pattern value {cu[0][0]:.4f}")
assert err<1e-8 and e2<1e-8 and dbad==0 and (col(H) or cu[0][0]>1-1e-7)
