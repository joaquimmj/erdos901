#!/usr/bin/env python3
"""All-blue-edge inequality with the first two vertices i<q of the blue edge g, one or two roots at ANY fixed positions, the others in random order.
Colour greedily (red unless this completes a red edge).  Some edge g is all blue ; u in g was turned blue by an edge e_u whose other vertices are red,
so e_u & g = {u}.  a=#edges last at i, b=#edges first at i, l=#edges last at q that avoid i.  For any phi_q (degree 2 in a,b,l) and psi (degree 3 in a,b) with
   psi(a,b) + sum_{g first at i} phi_{q(g)}(a,b,l_g) >= 1[a>=1 and some l_g>=1]     (a+b<=D, 0<=l<=D-1)
the expectations, linear in the triple counts, sum over i to at least 1.  Tables: tab2.cpp ; tested by test_local2.py."""
import os, sys, subprocess, tempfile, hashlib, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","triples_lp"))
import blue2
from blue2 import PM
from rcrit2 import MON
CACHE=os.environ.get("TWO_ROOT_CACHE","/tmp/two_root_cache"); os.makedirs(CACHE,exist_ok=True)
def ntypes(M):
    two=len(M.cn)==4; sp=(lambda m:(m>>4&3,m>>2&3,m&3)) if two else (lambda m:(m>>2&1,m>>1&1,m&1))
    if two: from rlp2 import can
    else: from rlp import can
    return [(M.id[can(t)],)+sp(t[0])+tuple(t[1:]) for t in M.ot], 2 if two else 1
def tables(M,pos):
    ty,nr=ntypes(M); assert len(pos)==nr; txt="%d\n"%M.N+"\n".join(" ".join(map(str,t)) for t in ty)+"\n"; p=os.path.join(CACHE,"t2_%d_%d_%s_%s.npz"%(M.n,M.v,"_".join(map(str,pos)),hashlib.md5(txt.encode()).hexdigest()[:8]))
    if not os.path.exists(p):
        with tempfile.TemporaryDirectory() as D:
            open(D+"/t","w").write(txt); subprocess.run([HERE+"/tab2",D+"/t",D+"/o",str(M.n),str(M.v),str(nr)]+[str(x) for x in pos],check=True)
            np.savez(p+".%d.npz"%os.getpid(),a=np.fromfile(D+"/o.phi").reshape(-1,10,M.N),b=np.fromfile(D+"/o.psi").reshape(M.v,10,M.N)); os.replace(p+".%d.npz"%os.getpid(),p)
    z=np.load(p); cl=[(i,q) for i in range(M.v) for q in range(i+1,M.v-M.n+2)]; assert len(cl)==len(z["a"]); return cl,z["a"],z["b"]
class Local2(blue2.Blue2):
    nphi=10
    def __init__(s,M,pos,D):
        s.M,s.pos,s.D=M,pos,D; s.cl,a,b=tables(M,pos); s.T={}; s.by={}
        for j,(i,q) in enumerate(s.cl):
            if a[j,0].any(): s.T[i,q]=np.c_[np.zeros(10),a[j]]; s.by.setdefault(i,[]).append(j)
        s.piv=sorted(s.by); s.U=[None]+[np.c_[np.eye(10)[0],b[i]] for i in range(M.v)]; s.ab=[(a_,b_) for a_ in range(D+1) for b_ in range(D+1-a_)]; s.con={}
        s.piv=[i for i in s.piv if s.U[i+1][3].any()]       # E[ab]=0 identically : the pivot contributes 0
    def solve(s,i,t1): r,x=s.pivot(i,t1); return r@t1,x[:-10].reshape(-1,10),x[-10:]
    def row(s,i,ph,ps):
        e=ps@s.U[i+1]
        for x,j in zip(ph,s.by[i]):
            if x.any(): e=e+x@s.T[s.cl[j]]
        return e
