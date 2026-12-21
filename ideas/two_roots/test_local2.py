#!/usr/bin/env python3
"""Brute-force test of tab2.cpp / local2.py: roots at given positions, all orders of the other vertices.  Usage: test_local2.py n v seed edges(0 = random critical non-2-colourable) px [py]"""
import sys, random, itertools, numpy as np
from collections import Counter
import local2; from local2 import *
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
L=Local2(M,pos,D); t1=np.r_[1.,T]; sol={i:L.solve(i,t1) for i in L.piv}; tot=0; PHI={k:np.zeros(10) for k in L.T}; PSI=np.zeros((v,10)); cnt=0; bad=0; mn=9; free=[p for p in range(v) if p not in pos]
for i in L.piv: assert abs(L.row(i,sol[i][1],sol[i][2])@t1-sol[i][0])<1e-7
at=[0]*v; lost=0
for z,p in zip(roots,pos): at[z]=p
for pi in itertools.permutations(free):
    for z,p in enumerate(pi): at[z]=p
    S=[sorted(at[z] for z in e) for e in H]; tt=0; first={}; last={}
    for e in S: first.setdefault(e[0],[]).append(e); last.setdefault(e[-1],[]).append(e)
    for i in range(v): a,b=len(last.get(i,())),len(first.get(i,())); PSI[i]+=[a**p*b**q for p,q in MON]; lost+=(a*b>0 and i not in L.piv)
    for i in sorted(set(first)|set(L.piv)):
        a,b=len(last.get(i,())),len(first.get(i,())); val=0; blue=False; qs=[L.cl[j][1] for j in L.by.get(i,())]
        if i in L.piv: ph,ps=sol[i][1:]; val=ps@[a**p*b**q for p,q in MON]
        for g in first.get(i,()):
            q=g[1]; l=sum(i not in e for e in last.get(q,())); mo=np.array([a**x*b**y*l**z for x,y,z in PM],float); PHI[i,q]+=mo; blue|=a>0 and l>0
            if i in L.piv: val+=ph[qs.index(q)]@mo
        bad+=val<blue-1e-7; tt+=val
    cnt+=1; tot+=tt; mn=min(mn,tt)
e1=max(np.abs(PHI[k]/cnt-L.T[k]@t1).max() for k in PHI); e2=max(np.abs(PSI[i]/cnt-L.U[i+1]@t1).max() for i in range(v)); lp=sum(x[0] for x in sol.values())
print(f"n={n} v={v} K={K} roots at {pos} D={D} colourable={col(H)} orders={cnt} | table errors phi {e1:.1e} psi {e2:.1e} | LP value {lp:.6f} average {tot/cnt:.6f} min over orders {mn:.4f} | local violations {bad} lost pivots {lost}")
assert e1<1e-8 and e2<1e-8 and bad==0 and lost==0 and abs(lp-tot/cnt)<1e-6
