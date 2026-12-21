#!/usr/bin/env python3
"""a_i, b_i, a_i b_i of rcrit.py against brute force over all orders.  Usage: test_rcrit.py n v seed npatterns"""
import random, sys, numpy as np
from itertools import permutations, combinations, product
from collections import Counter
from rlp import RLP, can
from rcrit import Crit
n,v,seed,lim=map(int,sys.argv[1:]); random.seed(seed); x=v-1; H=[frozenset(e) for e in random.sample(list(combinations(range(v),n)),random.randint(5,9))]
K=len(H); d=sum(x in e for e in H); M=RLP(n,v,K,d,0,False); T=np.zeros(M.N); C=Counter()
for a,b,c in product(H,repeat=3):
    m=4*(x in a)+2*(x in b)+(x in c); A,B,G=a-{x},b-{x},c-{x}; i=len(A&B&G); C[(m,i,len(A&B)-i,len(A&G)-i,len(B&G)-i)]+=1
for t,k in C.items(): T[M.id[can(t)]]=k
G=Crit(M,(0,v//2,v-1)); ok=bad=0; perms=list(permutations(range(v-1)))
for r,m0,i0,P,Ds in G.G:
    oth=[q for q in range(v) if q!=r]; img=[[frozenset(r if q==x else oth[s[q]] for q in e) for e in H] for s in perms]
    for j in random.sample(range(len(P)),min(lim,len(P))):
        e0=frozenset(P[j])|({r} if m0 else set()); E=np.zeros((3,v))
        for h in img:
            if e0 not in h: continue
            a=np.bincount([max(e) for e in h],minlength=v); b=np.bincount([min(e) for e in h],minlength=v); E+=np.array([a,b,a*b])
        c=G_=__import__("math").comb(v-1,n-m0)/len(perms); got=np.array([sum(T[i]*X[j] for i,X in D.items())+0 for D in Ds]); o=np.abs(got-E*c).max()<1e-9; ok+=o; bad+=not o
        if not o and bad<3: print(r,m0,P[j],"\n",got.round(3),"\n",(E*c).round(3))
print(n,v,"K",K,"d",d,"ok",ok,"bad",bad)
