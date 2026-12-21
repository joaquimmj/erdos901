#!/usr/bin/env python3
"""Brute force: lock rows of lock3.py evaluated on the true triple counts of small critical hypergraphs must be >= 0,
and the identities (row = direct definition) must hold."""
import sys, os, itertools, numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../triples_lp"))
from lp3 import LP, can
from lock3 import lockrows
fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
def tcount(M,E):
    E=[frozenset(e) for e in E]; y=np.zeros(M.N)
    for a in E:
        for b in E:
            for c in E:
                t=(len(a&b&c),len(a&b-c),len(a&c-b),len(b&c-a)); y[M.id[can(t)]]+=1
    orb=np.zeros(M.N)
    for t in M.ot: orb[M.id[can(t)]]+=1       # unknown = count of ONE ordered type of the class
    return y/orb
def direct(E,n):
    E=[frozenset(e) for e in E]; a={(e,u):sum(1 for g in E if g&e=={u}) for e in E for u in e}
    A=sum(a[e,u]-1 for e in E for u in e); B=sum((a[e,u]-1)*(a[e,w]-1) for e in E for u in e for w in e if u!=w); return A,B,min(a.values())
def run(name,E,n,w=0):
    v=len({x for e in E for x in e}); M=LP(n,v,w); R,tg=lockrows(M); y=tcount(M,E); val=R@np.r_[1.,len(E),y]
    print(name,"v",v,"K",len(E)," ".join("%s=%g"%(t,x) for t,x in zip(tg,val)),"direct A,B,min a:",direct(E,n),"OK" if val.min()>=-1e-9 else "VIOLATED")
run("fano",fano,3); run("K53",list(itertools.combinations(range(5),3)),3); run("K74",list(itertools.combinations(range(7),4)),4)
st=[tuple(map(int,l.split())) for l in open("../../constructions/seymour_toft.txt") if l.strip() and l[0]!="#"]; run("seymour_toft",st,4)
run("triangle",[(0,1),(1,2),(0,2)],2)
# non-critical control: Fano plus one extra edge must be able to violate a row (a_e(u)=0 allowed)
run("fano+{0,1,3}",fano+[(0,1,3)],3)
