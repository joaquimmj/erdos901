#!/usr/bin/env python3
"""Brute force: rooted lock rows on true rooted triple counts of small critical hypergraphs (every root)."""
import sys, os, itertools, numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../triples_lp"))
from rlp import RLP, can
from rlock import rows
fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
def run(name,E,n,roots=None):
    E=[frozenset(e) for e in E]; v=len(set().union(*E)); K=len(E); worst=0; cache={}
    for x in (roots or range(v)):
        d=sum(x in e for e in E)
        if d not in cache: M=RLP(n,v,K,d,0,False); cache[d]=(M,)+rows(M)
        M,R,tg=cache[d]; y=np.zeros(M.N); orb=np.zeros(M.N)
        for t in M.ot: orb[M.id[can(t)]]+=1
        for a in E:
            for b in E:
                for c in E:
                    m=4*(x in a)+2*(x in b)+(x in c); A,B,C=a-{x},b-{x},c-{x}
                    t=(m,len(A&B&C),len(A&B-C),len(A&C-B),len(B&C-A)); y[M.id[can(t)]]+=1
        y/=orb; val=R@np.r_[1.,y]; eqv=max(abs(e@np.r_[1.,y]) for _,e in M.eq); worst=min(worst,val.min())
        if val.min()<-1e-9 or eqv>1e-6: print("  BAD",name,x,tg[val.argmin()],val.min(),eqv)
    print(name,"v",v,"K",K,"worst lock row %.2e"%worst)
run("fano",fano,3); run("K53",list(itertools.combinations(range(5),3)),3); run("K74",list(itertools.combinations(range(7),4)),4,[0])
st=[tuple(map(int,l.split())) for l in open("../../constructions/seymour_toft.txt") if l.strip() and l[0]!="#"]; run("seymour_toft",st,4)
# negative control: edges with an unlocked vertex (a_e(u)=0) must violate a row for some root
run("control(not critical)",[(0,1,2),(0,1,3),(0,2,3),(1,2,3),(0,4,5),(1,4,6)],3)
