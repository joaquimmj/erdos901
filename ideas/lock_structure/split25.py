#!/usr/bin/env python3
"""v = 25, K edges, pair-covering H.  L = vertices of degree 6 (every pair through them is covered exactly once), U = the h others.
Colouring: uniform split of U into a / h-a, L uniform, then 0, 1 or 2 random vertices of L re-chosen optimally (see NOTES.md, thm 4).
LP over (number of edges with j vertices in U ; number of w in L whose 6 edges have U-traces pi) of the bound on E[#mono].
value < 1  =>  no non-2-colourable H with exactly h vertices of degree > 6.   Usage: split25.py [K]"""
import sys, numpy as np
from math import comb as _c
comb=lambda n,k: _c(n,k) if 0<=k<=n else 0
from scipy.optimize import linprog
K=int(sys.argv[1]) if len(sys.argv)>1 else 37; V=25
def parts(h,k=6,m=4):
    if k==0:
        if h==0: yield ()
        return
    for j in range(min(h,m),-1,-1):
        if j*k<h: break
        for r in parts(h-j,k-1,j): yield (j,)+r
def pm(h,a,j,l):
    """P(edge part with j given vertices of U and l uniform vertices of L is monochromatic)"""
    if j==0: return 2.*.5**l if l else 1.
    if j>h: return 0.
    return (comb(h-j,a-j)+comb(h-j,a))/comb(h,a)*.5**l
def gain(h,a,pi):
    """E|D|/2, D = #blue-live - #red-live edges at w; exact since the six links are disjoint"""
    st={(0,0):1.}
    for j in pi:
        q=.5**(4-j); ns={}
        for (u,D),p in st.items():
            for i in range(j+1):
                w=p*comb(j,i); pb=q*(i==j); pr=q*(i==0)
                opts=[(1,pb),(-1,pr),(0,1-pb-pr)]
                for s,x in opts:
                    if x: ns[u+i,D+s]=ns.get((u+i,D+s),0)+w*x
        st=ns
    return .5*sum(abs(D)*p for (u,D),p in st.items() if u==a)/comb(h,a)
def value(h):
    nL=V-h; S=5*K-6*nL; ex=5*K*4//2-V*(V-1)//2; P=[p for p in parts(h)]; best=(9,)
    for a in range(max(0,h//2-2),h//2+1):
        c=[pm(h,a,j,5-j) for j in range(6)]; g=[gain(h,a,p) for p in P]; m=6+len(P)
        Aeq=[[1]*6+[0]*len(P),list(range(6))+[0]*len(P),[comb(j,2) for j in range(6)]+[0]*len(P),[0]*6+[1]*len(P)]; b=[K,S,comb(h,2)+ex,nL]
        for j in range(5): Aeq.append([-(5-j)*(i==j) for i in range(6)]+[p.count(j) for p in P]); b.append(0)
        for k in (0,1,2):
            if nL<k: continue
            o=np.array(c+[-k*x/nL for x in g])
            if k==2:
                for j in range(4): o[j]+=comb(5-j,2)*.5*pm(h,a,j,3-j)/comb(nL,2)
            r=linprog(-o,A_eq=Aeq,b_eq=b,bounds=[(0,None if j<=h else 0) for j in range(6)]+[(0,None)]*len(P),method="highs")
            v=-np.inf if r.status==2 else -r.fun
            if v<best[0]: best=(v,a,k,None if r.status==2 else [round(x,1) for x in r.x[:6]])
    return best
if __name__=="__main__":
    for h in range(2,24):
        r=value(h); print("h=%d n6=%d"%(h,V-h),"infeasible" if r[3] is None else "value %.4f split a=%d re-chosen k=%d edges by |e&U| %s"%r,flush=True)
