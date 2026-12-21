#!/usr/bin/env python3
"""Exact checker (standard library) of a certificate using all roots together: no non-2-colourable n-uniform hypergraph with exactly K
edges on v vertices in which every pair of vertices is covered.
nu is a function on the rooted types (check_root.py) such that sum over the vertices x of nu.T^(x) = 0 for EVERY hypergraph: a triple of
edges with Venn regions of sizes g[0..7] is seen from g[m] vertices x with memberships m, as the rooted type (m ; g with g[m]-1), hence
the condition: for every unrooted type, sum over m of g[m] * nu(rooted type) = 0.   So some vertex x has nu.T^(x) >= 0.
For each possible degree d of x the file gives a nonnegative combination of valid rows, of nu.T^(x) >= 0 and of the equalities whose
maximum is < 0.  Degrees: pairs covered => (n-1)d >= v-1 ; d <= K-1 because {x} against the rest is not a proper colouring.
Usage: check_joint.py cert.json ..."""
import sys, json
from fractions import Fraction as Fr
from check_root import Case, can
def region_root(n,v,t):
    """(unrooted type up to the order of the edges, size of the region that contains the root)"""
    m,a,b,c,e=t; s=[n-(m>>2&1),n-(m>>1&1),n-(m&1)]; g=[0,s[2]-a-c-e,s[1]-a-b-e,e,s[0]-a-b-c,c,b,a]; g[0]=v-1-sum(g); g[m]+=1
    return (g[7],)+tuple(sorted((g[6],g[5],g[3]))),g[m]
def check(path,verb=True):
    d=json.load(open(path)); n,v,K=d["n"],d["v"],d["K"]; low=-(-(v-1)//(n-1)); assert d["dmin"]==low
    nu={tuple(t):Fr(x) for t,x in d["nu"]}; S={}; types=set(can(t) for t in Case(n,v,K,low).types)
    for t,x in nu.items():
        assert t in types; u,g=region_root(n,v,t); S[u]=S.get(u,0)+g*x
    assert all(x==0 for x in S.values()),"nu does not sum to zero"
    done=set(); worst_all=None
    for q in d["cases"]:
        C=Case(n,v,K,q["d"],low); tot={}; const=Fr(0)
        def add(m,r,k):
            nonlocal const
            const+=m*k
            for t,x in r.items(): tot[t]=tot.get(t,0)+m*x
        for forms,rb,c,m in q["rows"]:
            m=Fr(m); assert m>=0 and C.valid(forms,rb,c),(forms,rb,c); add(m,*C.row(forms,rb,c))
        for t,m in q["U"]: m=Fr(m); assert m>=0; add(m,*C.urow(tuple(t)))
        for tag,m in q["eq"].items(): add(Fr(m),*C.equality(tag))
        m=Fr(q["nu"]); assert m>=0; add(m,nu,0)
        worst=const+sum(x*C.tmax(t) for t,x in tot.items() if x>0)
        if verb: print(f"  degree {q['d']}: constant {float(const):.3e}, worst {float(worst):.3e}, {len(q['rows'])} rows, nu {'used' if m else 'not used'}",flush=True)
        if worst<0: done.add(q["d"]); worst_all=worst if worst_all is None else max(worst,worst_all)
    miss=sorted(set(range(low,K))-done); ok=not miss
    print(f"{path}: "+(f"VERIFIED: no non-2-colourable {n}-uniform hypergraph with {K} edges and all pairs covered on {v} vertices; largest worst case {float(worst_all):.3e}" if ok else f"INCOMPLETE: degrees missing {miss}"),flush=True)
    return ok
if __name__=="__main__": sys.exit(not all([check(p) for p in sys.argv[1:]]))
