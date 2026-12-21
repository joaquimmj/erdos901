#!/usr/bin/env python3
"""Brute-force check: every row/equation of wlp2.py on every witness cut of small critical hypergraphs."""
import itertools, sys, numpy as np, random
from wlp2 import W2
fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
def load(f):
    E=[]
    for l in open(f):
        l=l.split("#")[0].replace(","," ").split()
        if l and all(x.lstrip("-").isdigit() for x in l): E.append(tuple(map(int,l)))
    return E
def test(name,E,n,lim=40):
    vs=sorted({x for e in E for x in e}); E=[frozenset(vs.index(x) for x in e) for e in E]; v=len(vs); K=len(E); W=[]
    for S in range(1<<v):
        R=frozenset(i for i in range(v) if S>>i&1); m=[e for e in E if e<=R or not e&R]
        if len(m)==1 and m[0]<=R: W.append((R,m[0]))
    assert len({e for _,e in W})==K,"not critical"
    al=set(R for R,_ in W); worst=0; eqw=0; cnt=0; random.seed(0); cache={}
    d0=min(sum(x in e for e in E) for x in range(v)); cov=all(any({a,b}<=e for e in E) for a,b in itertools.combinations(range(v),2))
    for R,e in random.sample(W,min(lim,len(W))):
        B=frozenset(range(v))-R; mI=not any(R|{z} in al for z in B); mII=not any(R-{z} in al for z in R-e)
        for mode in ["N"]+["I"]*mI+["II"]*mII:
            key=(len(R),mode)
            if key not in cache:
                M=W2(n,v,K,len(R),mode); M.pairs(np.random.default_rng(1),200); cache[key]=(M,np.array(M.rows))
            M,A=cache[key]; x=np.zeros(M.N+1); x[0]=1
            for f in E: x[1+M.nj[len(f&R)]]+=1
            for f in E:
                for g in E:
                    if f!=g:
                        t=(len(f&R),len(g&R),len(f&g&R),len(f&g&B)); i=M.pi[t]; x[1+i]+=1
            for i,(j,k,_,_) in enumerate(M.pt):        # j<k was counted in both orders
                if j<k: x[1+len(M.J)+i]/=2
            val=A@x; worst=min(worst,val.min()); eqw=max(eqw,np.abs(np.array(M.eq)@x).max()); cnt+=1
            if val.min()<-1e-9: i=val.argmin(); print("  VIOLATED",name,mode,len(R),M.tags[i],val[i])
    print(name,"v",v,"K",K,"mindeg",d0,"covered",cov,"witness cuts",len(W),"tests",cnt,"worst row %.1e"%worst,"worst eq %.1e"%eqw)
if __name__=="__main__":
    test("fano",fano,3); test("K53",list(itertools.combinations(range(5),3)),3); test("K74",list(itertools.combinations(range(7),4)),4,15)
    test("seymour_toft",load("../../constructions/seymour_toft.txt"),4,12)
