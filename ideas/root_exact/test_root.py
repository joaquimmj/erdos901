#!/usr/bin/env python3
"""Brute-force test of check_root.py: every row equals the average of the product of its three forms over ALL permutations of the
non-root vertices of a random hypergraph; the equalities vanish and the U rows are >= 0.  Exact arithmetic.  Usage: test_root.py [rounds]"""
import random, sys
from itertools import combinations, permutations, product
from fractions import Fraction as Fr
from collections import Counter
from check_root import Case, can
random.seed(11); cnt=Counter(); rounds=int(sys.argv[1]) if len(sys.argv)>1 else 2
def forms_value(f,A,h,x,dmax):
    k,j=f[0],int(f[1:] or 0); A=frozenset(A)
    if k=="f": return sum(e<=A or not(e&A) for e in h)-j
    if k=="x": return int(A in h)
    if k=="y": return sum(A<=e for e in h)-j
    if k=="p": return sum(A<=e for e in h)-(j or 1)
    if k=="h": return dmax-sum(A<=e for e in h)
    if k=="r": return sum(A<=e and x in e for e in h)-(j or 1)
for n,v,rooted in [(3,7,True),(3,6,False),(4,7,True),(2,6,True),(3,6,True),(4,7,False)]*rounds:
    x=v-1 if rooted else None; W=v-1 if rooted else v; H=[frozenset(e) for e in random.sample(list(combinations(range(v),n)),random.randint(4,9))]; K=len(H)
    d=sum(x in e for e in H) if rooted else None; dmax=random.randint(3,9); C=Case(n,v,K,d,2,dmax); T=Counter()
    for e in product(H,repeat=3):
        m=4*(x in e[0])+2*(x in e[1])+(x in e[2]); a,b,c=(q-{x} for q in e); i=len(a&b&c); T[(m,i,len(a&b)-i,len(a&c)-i,len(b&c)-i)]+=1
    assert all(T[can(t)]==T[t] for t in list(T)) and all(t in C.types for t in T)
    ev=lambda r,k: Fr(k)+sum(z*T[t] for t,z in r.items())
    tags=[f"S,{m}" for m in C.M]+[f"T,{a},{b}" for a in C.M for b in C.M]+[f"Y,{a},{b},{i}" for a in C.M for b in C.M for i in C.rng(a,b)]+[f"L,{a},{b},{c},{i}" for a in C.M for b in C.M for c in C.M for i in C.rng(a,b)]
    for t in tags: assert ev(*C.equality(t))==0,t
    for t in C.types: assert ev(*C.urow(t))>=0,t
    cnt["equalities"]+=len(tags); cnt["U"]+=len(C.types); assert all(T[t]<=C.tmax(t) for t in C.types)
    img=[[frozenset(s[q] if q!=x else x for q in e) for e in H] for s in permutations(range(W))]; img=[(set(h)) for h in img]; done=0
    while done<25:
        kinds=[random.choice(["f1","f2","x","y1","y3","h","p","p2"]+(["r","r2","r3"] if rooted else [])) for _ in range(3)]; rb=random.randrange(8) if rooted else 0
        sz=[]
        for i,k in enumerate(kinds):
            b=rb>>(2-i)&1
            if k[0] in"yhr": sz.append(1); rb&=~(1<<(2-i))
            elif k[0]=="p": sz.append(2); rb&=~(1<<(2-i))
            elif k[0]=="x": sz.append(n-b)
            else: sz.append(random.randint(0,W))
        A=[set(random.sample(range(W),s)) for s in sz]
        if random.random()<.25: A[1]=set(A[0]) if sz[0]==sz[1] else A[1]
        lab=sorted(range(W),key=lambda q:sum((q in A[i])<<(2-i) for i in range(3))); c=[0]*8
        for q in lab: c[sum((q in A[i])<<(2-i) for i in range(3))]+=1
        S=[frozenset(A[i]|({x} if rb>>(2-i)&1 else set())) for i in range(3)]; tot=0
        for h in img:
            z=1
            for k,a in zip(kinds,S):
                z*=forms_value(k,a,h,x,dmax)
                if not z: break
            tot+=z
        val=ev(*C.row(kinds,rb,c)); assert val==Fr(tot,len(img)),(n,v,rooted,kinds,rb,c,val,Fr(tot,len(img))); cnt["rows"]+=1; done+=1
        for k in kinds: cnt[k[0]]+=1
print("all identities exact:",dict(cnt))
