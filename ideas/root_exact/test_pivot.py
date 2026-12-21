#!/usr/bin/env python3
"""Brute force: the moments of pivot.Table against all orders of a small random hypergraph.  Usage: test_pivot.py n v"""
import sys, random, numpy as np
from itertools import permutations, combinations, product
from collections import Counter
from check_root import Case, can
from pivot import Table, PM, MON
n,v=map(int,sys.argv[1:3]); random.seed(4); H=[frozenset(e) for e in random.sample(list(combinations(range(v),n)),8)]; x=v-1; W=v-1
class M: pass
C=Case(n,v,len(H),sum(x in e for e in H)); M.n,M.v,M.W=n,v,W; M.ot=C.types; ty=sorted(set(can(t) for t in C.types)); M.N=len(ty); M.id={t:i for i,t in enumerate(ty)}
T=np.zeros(M.N+1); T[0]=1; cnt=Counter()
for e in product(H,repeat=3):
    m=4*(x in e[0])+2*(x in e[1])+(x in e[2]); a,b,c=(q-{x} for q in e); i=len(a&b&c); cnt[(m,i,len(a&b)-i,len(a&c)-i,len(b&c)-i)]+=1
for t in ty: T[1+M.id[t]]=cnt[t]
tab=Table(M); worst=0; nn=0
for i in range(v):
    acc={}; U=np.zeros(10); num=0
    for p in permutations(range(W)):
        pos={y:(k if k<i else k+1) for k,y in enumerate(p)}; pos[x]=i; num+=1; a=sum(x in e and max(pos[y] for y in e)==i for e in H); B=[e for e in H if x in e and min(pos[y] for y in e)==i]; b=len(B)
        U+=[a**r*b**s for r,s in MON]
        for g in B:
            q=sorted(pos[y] for y in g)[1]; l=sum(max(pos[y] for y in e)==q and [pos[y] for y in e&g]==[q] for e in H); acc[q]=acc.get(q,0)+np.array([a**r*b**s*l**k for r,s,k in PM],float)
    worst=max(worst,np.abs(U/num-tab.u[i]@T).max()); nn+=1
    for q in range(i+1,v-n+2):
        if (i,q) in tab.g: G=tab.g[i,q].copy(); G[0,0]*=C.d; worst=max(worst,np.abs(acc.get(q,np.zeros(10))/num-G@T).max()); nn+=1
print("n",n,"v",v,"deg",C.d,"moment tables compared",nn,"largest difference %.1e"%worst)
