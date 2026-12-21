#!/usr/bin/env python3
"""Level-1 LP rooted at a witness cut (R,B): e is the only monochromatic edge, e inside R.
Unknowns n_{i,j,k}: number of edges with i vertices in e, j in R-e, k in B.  Prints the least number of edges.
mode N: any witness; I: |R| maximal for e; II: |B| maximal for e.  Usage: wlp1.py n v"""
import sys, numpy as np
from math import comb
from scipy.optimize import linprog
def types(n,r,b): return [(i,j,n-i-j) for i in range(n) for j in range(n+1-i) if j<=r-n and n-i-j<=b and 0<i+j<n]
def solve(n,v,r,mode,cover=True):
    b=v-r; ty=types(n,r,b); s=r-n; C=[]; rhs=[]
    def row(f,c): C.append([-f(*t) for t in ty]); rhs.append(-c)
    for a in range(n+1):
        for x in range(s+1):
            for c in range(b+1):        # flip a in e, x in R-e, c in B, uniformly
                den=comb(n,a)*comb(s,x)*comb(b,c)
                red=lambda i,j,k:comb(n-i,a)*comb(s-j,x)*(comb(b-k,c-k) if c>=k else 0)/den
                blu=lambda i,j,k:(comb(n-i,a-i) if a>=i else 0)*(comb(s-j,x-j) if x>=j else 0)*comb(b-k,c)/den
                row(lambda i,j,k:red(i,j,k)+blu(i,j,k),1-(a in(0,n)))
    row(lambda i,j,k:(i==1 and j==0),n)
    if mode=="II": row(lambda i,j,k:(i==0 and j==1),s)
    if mode=="I": row(lambda i,j,k:k==1,b)
    if cover:
        d0=-(-(v-1)//(n-1))
        row(lambda i,j,k:i,n*(d0-1)); row(lambda i,j,k:j,s*d0); row(lambda i,j,k:k,b*d0)
        for f,c in ((lambda i,j,k:i*j,n*s),(lambda i,j,k:i*k,n*b),(lambda i,j,k:j*k,s*b),(lambda i,j,k:j*(j-1)/2,comb(s,2)),(lambda i,j,k:k*(k-1)/2,comb(b,2))): row(f,c)
    z=linprog(np.ones(len(ty)),A_ub=np.array(C,float),b_ub=np.array(rhs,float),method="highs")
    return (1+z.fun if z.status==0 else float("inf")),({t:round(x,2) for t,x in zip(ty,z.x) if x>1e-6} if z.status==0 else None)
if __name__=="__main__":
    n,v=int(sys.argv[1]),int(sys.argv[2])
    for mode in ("N","I","II"): print(v,mode," ".join("%d:%.1f"%(r,solve(n,v,r,mode)[0]) for r in range(n,v)),flush=True)
