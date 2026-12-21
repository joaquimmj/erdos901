#!/usr/bin/env python3
"""Rows and equalities of rgen.cpp / rlp.py against their definition: average over all relabellings of the vertices other than the root.
Usage: test_rgen.py n v seed limit"""
import random, sys
from itertools import permutations, combinations, product
from collections import Counter
from rlp import RLP, can
import numpy as np
n,v,seed,lim=map(int,sys.argv[1:]); random.seed(seed); V=range(v); x=v-1; H=[frozenset(e) for e in random.sample(list(combinations(V,n)),random.randint(5,9))]
K=len(H); d=sum(x in e for e in H); d0=2; M=RLP(n,v,K,d,v,True,"all",d0,True); T=np.zeros(M.N)
C=Counter()
for a,b,c in product(H,repeat=3):
    m=4*(x in a)+2*(x in b)+(x in c); A,B,G=a-{x},b-{x},c-{x}; i=len(A&B&G); C[(m,i,len(A&B)-i,len(A&G)-i,len(B&G)-i)]+=1
for t,k in C.items(): assert C[can(t)]==k; T[M.id[can(t)]]=k
for tag,e in M.eq: assert abs(e[0]+e[1:]@T)<1e-9,tag
img=[[frozenset(s[q] if q<x else x for q in e) for e in H] for s in permutations(range(x))]; full=frozenset(V); cnt=Counter(); fams={}
for j,t in enumerate(M.tags): fams.setdefault("".join(c for c in t.split(":")[0] if c.isalpha()),[]).append(j)
for f,js in fams.items():
    for j in random.sample(js,min(lim,len(js))):
        tag=M.tags[j]; got=M.R[j,0]+M.R[j,1:]@T
        if f=="U": cnt[f,got>-1e-9]+=1; continue
        k,rb,c=tag.split(":"); c=list(map(int,c.split(","))); rb=int(rb); cell=[q for q in range(8) for _ in range(c[q])]; S=[frozenset(q for q in range(x) if cell[q]>>b&1)|(frozenset([x]) if rb>>b&1 else frozenset()) for b in (2,1,0)]
        def form(k,A,h):
            j=int(k[1:])
            if k[0]=="f": return sum(e<=A or not e&A for e in h)-j
            if k[0]=="x": return int(A in h)
            if k[0]=="h": return d-sum(A<=e for e in h)
            if k[0]=="y": return sum(A<=e for e in h)-j
            return sum(A<=e and x in e for e in h)-1
        E=0
        for h in img:
            p=1
            for kk,A in zip(k.split(","),S): p*=form(kk,A,h)
            E+=p
        E/=len(img); ok=abs(E-got)<1e-7*max(1,abs(E)); cnt[f,ok]+=1
        if not ok and cnt[f,False]<3: print("BAD",tag,got,E)
print(n,v,"K",K,"d",d,dict(cnt))
