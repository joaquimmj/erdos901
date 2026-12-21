#!/usr/bin/env python3
"""Rows of q4.cpp / qlp.py against brute force over all vertex permutations.  Usage: test_q4.py n v seed limit"""
import random, sys, re
from itertools import permutations, combinations, product
from collections import Counter
import numpy as np
from qlp import QLP
n,v,seed,lim=map(int,sys.argv[1:]); random.seed(seed); H=[frozenset(e) for e in random.sample(list(combinations(range(v),n)),random.randint(4,7))]; K=len(H)
M=QLP(n,v,v).setK(K); C=Counter()
for es in product(H,repeat=4):
    t=[0]*16
    for x in range(v): t[sum((x in e)<<i for i,e in enumerate(es))]+=1
    t[0]=0; C[tuple(t)]+=1
Q=np.zeros(M.N)
for t,i in M.L[4]:
    assert Q[i] in (0,C.get(t,0)); Q[i]=C.get(t,0)
assert sum(C.values())==K**4 and all(abs(e[0]+e[1:]@Q)<1e-9 for _,e in M.eq)
img=[[frozenset(s[q] for q in e) for e in H] for s in permutations(range(v))]; V=frozenset(range(v)); cnt=Counter(); fams={}
for j,t in enumerate(M.tags): fams.setdefault(re.sub(r"\d","",t.split(":")[0]),[]).append(j)
one=lambda f:f-1
two=lambda k:(lambda f:(f-k)*(f-k-1))
for f,js in fams.items():
    for j in random.sample(js,min(lim,len(js))):
        tag,_,c=M.tags[j].partition(":"); got=M.R[j,0]+M.R[j,1:]@Q
        if tag=="U": cnt[f,bool(got>-1e-9)]+=1; continue
        bl=[list(map(int,b.split(","))) for b in c.split(";") if b]; z=0; B=[];S=set();U=set()
        for q,b in enumerate(bl):
            B.append(set())
            for cc,k in enumerate(b):
                for _ in range(k):
                    B[-1].add(z); (S.add(z) if cc&2 else 0); (U.add(z) if cc&1 else 0); z+=1
        xs=[frozenset(x for q in range(len(bl)) if q>>i&1 for x in B[q]) for i in range({1:0,2:1,4:2}[len(bl)])]; S=frozenset(S);U=frozenset(U); d=list(map(int,re.sub(r"\D","",tag))); F=tag[0]
        def val(a,b):
            if F=="A" and tag[1]=="a": return one(a)*two(d[0])(a)
            if F=="A": return two(d[0])(a)*two(d[1])(a) if len(d)>1 else two(d[0])(a)
            if tag[:2]=="Bc": return one(a)*two(d[0])(a)*one(b)
            if tag[:2]=="Bd": return two(d[0])(a)*one(b)
            if F=="B": return two(d[0])(a)*two(d[1])(b)
            if tag[:2]=="Xc": return one(a)*two(d[0])(a)
            if F in "XY": return one(a) if tag=="Ya" else two(d[0])(a)
            return two(d[0])(a)*one(b)
        E=0
        for h in img:
            if all(x in h for x in xs): E+=val(sum(e<=S or not e&S for e in h),sum(e<=U or not e&U for e in h))
        ps=1.
        E/=len(img)
        # q4 normalises x-edges: probability of the blocks given the type is divided out
        from math import factorial as Fa
        den=Fa(v)
        for b in bl: den/=Fa(sum(b))
        E*=den; ok=abs(got-E)<1e-7*max(1,abs(E)); cnt[f,ok]+=1
        if not ok and cnt[f,False]<3: print("BAD",M.tags[j],got,E,got/E if E else 0)
print(n,v,"K",K,dict(cnt))
