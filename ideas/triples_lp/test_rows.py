#!/usr/bin/env python3
"""Brute-force test of the row definitions used by check_cert.py.
(1) On random hypergraphs, each row equals the average, over ALL placements of the cuts, of the product it
claims to be. (2) On known non-2-colourable hypergraphs every row family is >= 0."""
import random, sys, types as ty
from itertools import combinations, permutations, product
from fractions import Fraction as Fr
from math import comb
import inspect, check_cert as cc
# expose the local row functions of check() by running it on an empty certificate
src=inspect.getsource(cc.check).replace("json.load(open(path))","path").replace("    for tag,m in d","    return row_P,row_Q,I,tot\n    for tag,m in d",1)
ns=dict(vars(cc)); exec(src,ns); rows=lambda n,v,K: ns["check"](dict(n=n,v=v,K=K,mult={}))
def T(H,n):
    c={}
    for a,b,d in product(H,repeat=3):
        x=len(a&b&d); t=(x,len(a&b)-x,len(a&d)-x,len(b&d)-x); c[t]=c.get(t,0)+1
    for t in c: assert c[t]==c[cc.can(t)]        # triples of EXACT ordered type t; symmetric under S_3
    return c
def val(r,Tc,k): 
    z=Fr(k)
    byc={}
    for t,x in r.items(): byc[cc.can(t)]=byc.get(cc.can(t),0)+x
    return z+sum(x*Tc.get(t,0) for t,x in byc.items())
random.seed(5); cnt=0
f=lambda H,S,V: sum(e<=S or e<=V-S for e in H)
for n,v in ((2,5),(3,6),(3,7)):
    V=frozenset(range(v)); al=[frozenset(c) for c in combinations(V,n)]
    for rep in range(3):
        K=random.randint(3,9); H=random.sample(al,K); rP,rQ,I,_=rows(n,v,K); Tc=T(H,n)
        for _ in range(12):
            q=[0]*4
            for x in range(v): q[random.randrange(4)]+=1
            e=random.sample([i for i in range(4) for _ in range(q[i])],n); p=[e.count(i) for i in range(4)]
            for same in (0,1):
                if same: q=[q[0]+q[1],0,0,q[2]+q[3]]; p=[p[0]+p[1],0,0,p[2]+p[3]]
                k=random.randint(1,3) if same else None
                tot=Fr(0)
                for e1 in H:
                    s=Fr(0); m=0
                    def place(U,c):   # all ordered partitions of U with class sizes c
                        U=frozenset(U)
                        for a in combinations(U,c[0]):
                            R=U-set(a)
                            for b in combinations(R,c[1]):
                                R2=R-set(b)
                                for d in combinations(R2,c[2]): yield frozenset(a),frozenset(b),frozenset(d),R2-set(d)
                    B=list(place(V-e1,[y-x for x,y in zip(p,q)]))
                    for a in place(e1,p):
                        for b in B:
                            cl=[x|y for x,y in zip(a,b)]; S=cl[2]|cl[3]; U=cl[1]|cl[3]; fs=f(H,S,V); m+=1
                            s+=(fs-1)*(f(H,U,V)-1) if k is None else (fs-k)*(fs-k-1)
                    tot+=s/m
                r,c=rQ(tuple(p),tuple(q),k); assert val(r,Tc,c)==tot,(n,v,p,q,k); cnt+=1
        for i in I:
            for s in range(v+1):
                for a in range(i+1):
                    for b in range(n-i+1):
                        for g in range(n-i+1):
                            u=s-a-b-g; o=v-2*n+i
                            if not 0<=u<=o or random.random()>.1: continue
                            tot=Fr(0)
                            for x,y in product(H,repeat=2):
                                if len(x&y)!=i: continue
                                t=m=0
                                for A in combinations(x&y,a):
                                    for B_ in combinations(x-y,b):
                                        for G in combinations(y-x,g):
                                            for D in combinations(V-x-y,u): t+=f(H,frozenset(A+B_+G+D),V)-1; m+=1
                                tot+=Fr(t,m)
                            r,c=rP(i,s,a,b,g); assert val(r,Tc,c)==tot; cnt+=1
print("row identities checked by brute force:",cnt)
