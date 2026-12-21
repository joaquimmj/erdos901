#!/usr/bin/env python3
"""Moments of window.py against exact enumeration of all placements on small hypergraphs."""
import sys, itertools, random, numpy as np
from collections import Counter
from window import Window
from lp3 import LP, can
def triples(L,H):
    n=L.n; T=np.zeros(L.N); C=Counter()
    for a,b,c in itertools.product(H,repeat=3):
        i=len(a&b&c); C[i,len(a&b)-i,len(a&c)-i,len(b&c)-i]+=1
    for t,x in C.items(): T[L.id[can(t)]]=x
    return T
if __name__=="__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
    fano=[frozenset(x) for x in ((0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5))]
    for name,n,v,H in (("fano",3,7,fano),("K5^3",3,5,[frozenset(e) for e in itertools.combinations(range(5),3)]),("rand",3,6,[frozenset(e) for e in random.sample(list(itertools.combinations(range(6),3)),7)])):
        L=LP(n,v,-1); T=triples(L,H); t1=np.r_[1.,len(H),T]
        for s,k in ((1,v//2),(2,(v-2)//2),(2,1)):
            w=Window(L,s,k); C=Counter()
            for p in itertools.permutations(range(v)):
                if list(p[s:s+k])!=sorted(p[s:s+k]) or list(p[s+k:])!=sorted(p[s+k:]): continue
                R=set(p[s:s+k]); B=set(p[s+k:]); x=[0]*w.m
                for e in H:
                    Z=sum(1<<a for a in range(s) if p[a] in e); r=e-set(p[:s])
                    if not r: continue
                    if r<=R: x[w.idx[0,Z]]+=1
                    elif r<=B: x[w.idx[1,Z]]+=1
                C[tuple(x)]+=1
            X=np.array(list(C)); q=np.array(list(C.values()),float); q/=q.sum(); err=np.abs(q@w.feat(X)-w.C@t1).max()
            print(name,"s",s,"k",k,"max moment error %.1e"%err,"P(fail) %.4f"%q[w.fails(X)].sum()); assert err<1e-9
