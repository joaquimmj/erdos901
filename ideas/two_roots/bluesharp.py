#!/usr/bin/env python3
"""Sharper all-blue-edge cut.  g all blue, u in g : the edge e_u that turned u blue has all its other vertices red, hence e_u & g = {u}.
So at the second vertex q of g only the edges last at q that AVOID the first vertex i count (blue2.py counted them all).
Tables for one root (x first) and two roots (x first, y last); classes Blue2s, Blue3s have the interface of Blue2, Blue3."""
import os, pickle, sys, numpy as np
from math import comb
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","triples_lp"))
import blue2, rlp2, rlp
from blue2 import PM, KIND, ZON
from rcrit2 import Crit2
CACHE=os.environ.get("TWO_ROOT_CACHE","/tmp/two_root_cache"); os.makedirs(CACHE,exist_ok=True)
def ways(ks,t,i,q,W,n,mb=None):
    """placements (as position sets) of a labelled triple of exact type t with e_j of kind ks[j]; i, q pivot positions among the W others"""
    m,a,b,c,d=t; one=mb is None; mb=mb or (m>>2&1,m>>1&1,m&1); reg={7:a,6:b,5:c,3:d}
    for j in range(3): reg[4>>j]=n-mb[j]-a-(b+c if j==0 else b+d if j==1 else c+d)
    for j in range(3):
        if one and mb[j] and ks[j] in 'GB': return 0        # one root: x is first
    must_i=sum(4>>j for j in range(3) if ks[j] in 'GAB'); may_i=0; must_q=sum(4>>j for j in range(3) if ks[j] in 'GL'); may_q=sum(4>>j for j in range(3) if ks[j]=='B')
    al={r:set.intersection(*[ZON[ks[j]] for j in range(3) if r>>(2-j)&1]) for r in reg}; Z=(i,q-i-1,W-1-q); tot=0
    subs=lambda x:[s for s in range(8) if s&~x==0]
    for x in subs(may_i):
        for y in subs(may_q):
            R=dict(reg); R[must_i|x]-=1; R[must_q|y]-=1
            if min(R.values())<0: continue
            st={Z:1}
            for r,k in R.items():
                if not k: continue
                ns={}; z=sorted(al[r])
                if not z: st={}; break
                for f,w in st.items():
                    for u in (range(k+1) if len(z)==2 else (k,)):
                        g=list(f); ww=w*comb(g[z[0]],u); g[z[0]]-=u
                        if len(z)==2: ww*=comb(g[z[1]],k-u); g[z[1]]-=k-u
                        if ww: g=tuple(g); ns[g]=ns.get(g,0)+ww
                st=ns
            tot+=sum(st.values())
    return tot
def cached(name,f):
    p=os.path.join(CACHE,name+".pkl")
    if os.path.exists(p): return pickle.load(open(p,"rb"))
    r=f(); pickle.dump(r,open(p+".%d"%os.getpid(),"wb")); os.replace(p+".%d"%os.getpid(),p); return r
def _patched(mod,f):
    old=blue2.ways; oldp=mod.pickle, mod.os
    class NoFile:           # the original functions cache in /tmp under a name that does not know about the sharper rule
        path=type("P",(),{"exists":staticmethod(lambda p:False)}); environ=os.environ
    class NoPickle:
        dump=staticmethod(lambda *a:None); load=staticmethod(lambda *a:None)
    import builtins; op=builtins.open
    mod.os=NoFile; mod.pickle=NoPickle; mod.open=lambda *a:None; blue2.ways=ways
    try: return f()
    finally: mod.pickle,mod.os=oldp; blue2.ways=old; del mod.open
class Blue2s(blue2.Blue2):
    def __init__(s,M,D=None):
        T=cached("b2s_%d_%d"%(M.n,M.v),lambda:_patched(blue2,lambda:blue2.table(M))); old=blue2.table; blue2.table=lambda M_:T
        try: super().__init__(M,D)
        finally: blue2.table=old
class Blue3s(rlp2.Blue3):
    def __init__(s,M,D=None):
        T=cached("b3s_%d_%d"%(M.n,M.v),lambda:_patched(rlp2,lambda:rlp2.pre(M))); old=rlp2.pre; rlp2.pre=lambda M_:T
        try: super().__init__(M,D)
        finally: rlp2.pre=old
