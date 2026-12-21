#!/usr/bin/env python3
"""Brute-force test of the two-root all-blue-edge tables (Blue3 of ../triples_lp/rlp2.py): x first, y last, all (v-2)! orders of the others.
1. every table row (moments of a, b, l at pivots i, q) equals the average over all orders ; 2. the local inequality holds on every local state ;
3. for a non-2-colourable H the total is >= 1.   Usage: test_blue3.py n v seed [edges]"""
import sys, os, random, itertools, numpy as np
from collections import Counter
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","triples_lp"))
import rlp2, blue2
from rcrit2 import MON
from rlp2 import RLP2, Blue3, can
n,v,seed=map(int,sys.argv[1:4]); random.seed(seed); W=v-2; x,y=W,W+1
allE=[frozenset(e) for e in itertools.combinations(range(v),n)]
def colourable(H): return any(all(0<bin(s&m).count("1")<n for m in H) for s in range(1<<(v-1)))
def nc():       # random non-2-colourable H: start from everything, delete greedily
    H=allE[:]; random.shuffle(H); ms={e:sum(1<<i for i in e) for e in H}; i=0
    if colourable([ms[e] for e in H]): return None
    while i<len(H):
        G=H[:i]+H[i+1:]
        if colourable([ms[e] for e in G]): i+=1
        else: H=G
    return H
H=nc() if len(sys.argv)<5 else random.sample(allE,int(sys.argv[4])); assert H,"every H is colourable at this v"
K=len(H); dx=sum(x in e for e in H); dy=sum(y in e for e in H); co=sum(x in e and y in e for e in H); D=max(sum(z in e for e in H) for z in range(v))
M=RLP2(n,v,K,dx,dy,co,D,w=0,d0=0); T=np.zeros(M.N); X=frozenset((x,y)); mk=lambda e:(x in e)+2*(y in e)
C=Counter()
for a,b,c in itertools.product(H,repeat=3):
    A,B,G=a-X,b-X,c-X; i=len(A&B&G); C[(16*mk(a)+4*mk(b)+mk(c),i,len(A&B)-i,len(A&G)-i,len(B&G)-i)]+=1
for t,k in C.items(): T[M.id[can(t)]]=k
G=Blue3(M); t1=np.r_[1.,T]; npv=len(G.piv)
P={k:np.zeros(10) for k in G.T}; U=np.zeros((W,10)); pos=[0]*v; cnt=0; 
G.tol=-1e9; _,tags=G.cuts(T); xs=[np.array([float(z) for z in s.split(",")]) for s in tags[0][2:].split("|")]; tot=0; mn=9e9; bad=0
for pi in itertools.permutations(range(W)):
    for i,z in enumerate(pi): pos[z]=i
    pos[x]=-1; pos[y]=W; S=[sorted(pos[z] for z in e) for e in H]; a=Counter(s[-1] for s in S); b=Counter(s[0] for s in S); tt=0
    for i in range(W): U[i]+=[a[i]**p*b[i]**q for p,q in MON]
    for i in range(npv):
        xx=xs[i]; qs=sorted(q for j,q in G.T if j==i); val=xx[-10:]@[a[i]**p*b[i]**q for p,q in MON]; blue=False
        for s in S:
            if s[0]!=i: continue
            q=s[1]; m=[a[i]**p*b[i]**r*a[q]**h for p,r,h in blue2.PM]; P[i,q]+=m; val+=xx[10*qs.index(q):10*qs.index(q)+10]@m; blue|=a[i]>0 and a[q]>0
        if val<(1 if blue else 0)-1e-7: bad+=1
        tt+=val
    cnt+=1; tot+=tt; mn=min(mn,tt)
e1=max(np.abs(P[k]/cnt-G.T[k]@t1).max() for k in P); e2=max(np.abs(U[i]/cnt-G.UU[i]@t1).max() for i in range(W))
print(f"n={n} v={v} K={K} dx,dy,c={dx},{dy},{co} D={D} colourable={colourable([sum(1<<i for i in e) for e in H])} orders={cnt} | table error phi {e1:.1e} psi {e2:.1e} | cut value LP {G.last:.6f} average {tot/cnt:.6f} min over orders {mn:.4f} | local violations {bad}")
assert e1<1e-8 and e2<1e-8 and bad==0
