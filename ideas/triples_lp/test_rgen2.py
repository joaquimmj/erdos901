#!/usr/bin/env python3
"""Rows and equalities of rgen2.cpp / rlp2.py against brute force (all relabellings of the vertices other than x, y).  Usage: test_rgen2.py n v seed limit"""
import random, sys
from itertools import permutations, combinations, product
from collections import Counter
from rlp2 import RLP2, can
import numpy as np
n,v,seed,lim=map(int,sys.argv[1:]); random.seed(seed); W=v-2; x,y=W,W+1; H=[frozenset(e) for e in random.sample(list(combinations(range(v),n)),random.randint(5,10))]
K=len(H); dx=sum(x in e for e in H); dy=sum(y in e for e in H); co=sum(x in e and y in e for e in H); d0=1; D=5; M=RLP2(n,v,K,dx,dy,co,D,w=v,d0=d0); T=np.zeros(M.N)
mk=lambda e:(x in e)+2*(y in e); C=Counter(); X=frozenset((x,y))
for a,b,c in product(H,repeat=3):
    A,B,G=a-X,b-X,c-X; i=len(A&B&G); C[(16*mk(a)+4*mk(b)+mk(c),i,len(A&B)-i,len(A&G)-i,len(B&G)-i)]+=1
for t,k in C.items(): assert C[can(t)]==k; T[M.id[can(t)]]=k
for tag,e in M.eq: assert abs(e[0]+e[1:]@T)<1e-9,tag
img=[[frozenset(s[q] if q<W else q for q in e) for e in H] for s in permutations(range(W))]; cnt=Counter(); fams={}
for j,t in enumerate(M.tags): fams.setdefault("".join(c for c in t.split(":")[0] if c.isalpha()),[]).append(j)
for f,js in fams.items():
    for j in random.sample(js,min(lim,len(js))):
        tag=M.tags[j]; got=M.R[j,0]+M.R[j,1:]@T
        if f=="U": cnt[f,bool(got>-1e-9)]+=1; continue
        k,rb,c=tag.split(":"); c=list(map(int,c.split(","))); rb=int(rb); cell=[q for q in range(8) for _ in range(c[q])]
        S=[frozenset(q for q in range(W) if cell[q]>>b&1)|frozenset(z for u,z in enumerate((x,y)) if rb>>(2*b)>>u&1) for b in (2,1,0)]
        def form(k,A,h):
            j=int(k[1:])
            if k[0]=="f": return sum(e<=A or not e&A for e in h)-j
            if k[0]=="x": return int(A in h)
            if k[0]=="y": return sum(A<=e for e in h)-j
            if k[0]=="h": return D-sum(A<=e for e in h)
            return sum(A<=e and (x if k[0]=="r" else y) in e for e in h)-1
        E=0
        for h in img:
            p=1
            for kk,A in zip(k.split(","),S): p*=form(kk,A,h)
            E+=p
        E/=len(img); ok=bool(abs(E-got)<1e-7*max(1,abs(E))); cnt[f,ok]+=1
        if not ok and cnt[f,False]<3: print("BAD",tag,got,E)
print(n,v,"K",K,"dx,dy,c",dx,dy,co,"families",len(fams),"ok",sum(z for (f,o),z in cnt.items() if o),"bad",{f:z for (f,o),z in cnt.items() if not o})
