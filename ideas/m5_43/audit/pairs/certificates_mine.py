# Own derivation of the cover-row coefficients from SPEC42 3.6 (walks over placements, not over monomials). Does not import check42.
import json
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import comb, perm
from collections import defaultdict

def types(v,r):
    """ordered r-types by filling regions directly (not edge by edge)"""
    R=1<<r; out=[]
    def rec(u,left,m):
        if u==0:
            if all(x==0 for x in left):
                m0=v-sum(m)
                if m0>=0: out.append((m0,)+tuple(reversed(m)))
            return
        top=min(left[i] for i in range(r) if u>>i&1)
        for x in range(top+1):
            rec(u-1,[l-x if u>>i&1 else l for i,l in enumerate(left)],m+[x])
    rec(R-1,[5]*r,[])
    return out

def lift4(m):
    r=len(m).bit_length()-1
    f={}
    for u,x in enumerate(m):
        if x:
            b=u>>(r-1)&1
            w=u
            for i in range(r,4): w|=b<<i
            f[w]=f.get(w,0)+x
    return tuple(f.get(w,0) for w in range(16))

def canon(m):
    best=None
    for pi in permutations(range(4)):
        t=[0]*16
        for u,x in enumerate(m):
            if x: t[sum(1<<pi[i] for i in range(4) if u>>i&1)]=x
        t=tuple(t)
        if best is None or t>best: best=t
    return best

def law(m,h,s):
    """{(class of e_0,...,class of e_{r-1}): integer}, over (v)_h C(v-h,s), all e_i relevant.  Walk: regions of free vertices, then a colour for every edge"""
    r=len(m).bit_length()-1; H=1<<h; out=defaultdict(int)
    sup=[u for u in range(1<<r) if m[u]]
    for word in product(sup,repeat=h):
        rest=list(m); w=1
        for u in word: w*=rest[u]; rest[u]-=1
        if w<=0: continue
        masks=[sum(1<<t for t in range(h) if word[t]>>i&1) for i in range(r)]
        live=[u for u in range(1,1<<r) if rest[u]]
        for col in range(1<<r):          # bit i: edge i's outside part is blue
            red=0
            for u in live:
                a=u&col
                if a==0: red+=rest[u]
                elif a!=u: red=None; break
            if red is None or red>s: continue
            c=comb(rest[0],s-red)
            if c: out[tuple(masks[i]+(H if col>>i&1 else 0) for i in range(r))]+=w*c
    return out

def pdict(p):
    d=defaultdict(F)
    for k,x in p: d[tuple(k)]+=F(x)
    return d

def folded(v,K,h,s,ps,keep=None):
    """list (one per p) of {canonical orbit: coefficient}"""
    ds=[pdict(p) for p in ps]; den=perm(v,h)*comb(v-h,s)
    acc=[defaultdict(F) for _ in ds]
    one=canon(lift4(tuple([v-5,5])))
    for d,a in zip(ds,acc): a[one]+=F(d.get((),0),K)
    for r in (1,2,3,4):
        for m in types(v,r):
            o=canon(lift4(m) if r<4 else m)
            if keep is not None and o not in keep: continue
            L=law(m,h,s)
            for d,a in zip(ds,acc):
                t=sum(d[k]*x for k,x in L.items() if k in d)
                if t: a[o]+=F(t)/den
    return acc
