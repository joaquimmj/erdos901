#!/usr/bin/env python3
"""Brute-force tests of the joint certificates (check_joint.py), exact arithmetic.
(1) For random hypergraphs H and random potentials nu with the zero-sum condition: sum over all vertices x of nu.T^(x) = 0.
(2) On known non-2-colourable, pair-covered hypergraphs every row accepted by Case.valid is >= 0 for every root.
Usage: test_joint.py"""
import random
from fractions import Fraction as Fr
from itertools import product, combinations
from collections import Counter
from check_root import Case, can
from check_joint import region_root
random.seed(3)
def triples(H,x):
    T=Counter()
    for e in product(H,repeat=3):
        m=4*(x in e[0])+2*(x in e[1])+(x in e[2]); a,b,c=(q-{x} for q in e); i=len(a&b&c); T[(m,i,len(a&b)-i,len(a&c)-i,len(b&c)-i)]+=1
    return T
ok=0
for n,v in [(3,7),(3,8),(4,9),(5,11),(2,5)]*3:
    H=[frozenset(e) for e in random.sample(list(combinations(range(v),n)),random.randint(4,8))]; ty=sorted(set(can(t) for t in Case(n,v,len(H),1).types)); cl={}
    for t in ty: u,g=region_root(n,v,t); cl.setdefault(u,[]).append((t,g))
    nu={}
    for u,q in cl.items():
        s=Fr(0)
        for t,g in q[1:]: nu[t]=Fr(random.randint(-9,9),random.randint(1,5)); s+=g*nu[t]
        nu[q[0][0]]=-s/q[0][1]
    val=[]
    for x in range(v): T=triples(H,x); val.append(sum(c*T[t] for t,c in nu.items()))
    assert sum(val)==0; ok+=any(val)
print("zero-sum identity on",ok,"random hypergraphs with nonzero terms")
fano=[frozenset(e) for e in ((0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5))]; k5=[frozenset(e) for e in combinations(range(5),3)]; k7=[frozenset(e) for e in combinations(range(7),4)]
cnt=0
for n,v,H in ((3,7,fano),(3,5,k5),(4,7,k7)):
    K=len(H); assert all(any(e<=S or not e&S for e in H) for k in range(v+1) for S in map(frozenset,combinations(range(v),k)))
    for x in range(v)[:2]:
        d=sum(x in e for e in H); mind=min(sum(y in e for e in H) for y in range(v)); maxd=max(sum(y in e for e in H) for y in range(v)); C=Case(n,v,K,d,mind,maxd); T=triples(H,x); W=v-1; got=0
        while got<150:
            k=[random.choice(["f1","f2","f3","x",f"y{mind}",f"y{mind+1}","p1","p2","r1","r2","h"]) for _ in range(3)]; rb=random.randrange(8); sz=[]
            for i,f in enumerate(k):
                if f[0] in"yrhp": rb&=~(1<<(2-i)); sz.append(2 if f[0]=="p" else 1)
                elif f[0]=="x": sz.append(n-(rb>>(2-i)&1))
                else: sz.append(random.randint(0,W))
            A=[set(random.sample(range(W),s)) for s in sz]
            if random.random()<.6: A[1]=set(A[0]) if sz[0]==sz[1] else A[1]
            c=[0]*8
            for q in range(W): c[sum((q in A[i])<<(2-i) for i in range(3))]+=1
            if not C.valid(k,rb,c): continue
            r,k0=C.row(k,rb,c); z=k0+sum(q*T[t] for t,q in r.items()); assert z>=0,(n,v,k,rb,c,z); got+=1; cnt+=1
print("valid rows >= 0 on real non-2-colourable hypergraphs:",cnt)
